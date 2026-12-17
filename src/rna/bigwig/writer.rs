//! Minimal bigWig writer that follows UCSC `bedGraphToBigWig`: a chromosome
//! B+ tree, zlib-compressed bedGraph sections with an R-tree index, and zoom
//! levels (chosen and summarised the same way) with a total summary.

use crate::fs::File;
use std::io::{BufWriter, Seek, SeekFrom, Write};
use std::path::Path;

use anyhow::{Context, Result};
use flate2::write::ZlibEncoder;
use flate2::Compression;

const BIGWIG_MAGIC: u32 = 0x888F_FC26;
const BPT_MAGIC: u32 = 0x78CA_8C91;
const CIRTREE_MAGIC: u32 = 0x2468_ACE0;
const BLOCK_SIZE: usize = 256;
const ITEMS_PER_SLOT: usize = 1024;
const MAX_ZOOM_LEVELS: usize = 10;
const ZOOM_INCREMENT: u64 = 4;
/// UCSC keeps zoom sizes within a C `int`.
const MAX_SCALE: u64 = i32::MAX as u64;
/// Fixed header, zoom headers and total summary.
const PREAMBLE_SIZE: usize = 64 + MAX_ZOOM_LEVELS * 24 + 40;

/// One bedGraph interval: index into the chromosome list, start, end, value.
pub type Interval = (usize, u32, u32, f32);

/// File region of one compressed block, and the genome span it covers.
#[derive(Debug, Clone, Copy)]
struct Block {
    start_chrom: u32,
    start: u32,
    end_chrom: u32,
    end: u32,
    offset: u64,
    size: u64,
}

/// A zoom record. The fields are `f32` like UCSC's `bbiSummary`, so sums
/// round the same way as `bedGraphToBigWig`'s.
#[derive(Debug, Clone, Copy)]
struct Summary {
    chrom: u32,
    start: u32,
    end: u32,
    bases: u32,
    min: f32,
    max: f32,
    sum: f32,
    sum_sq: f32,
}

impl Summary {
    fn new(chrom: u32, start: u32, end: u32) -> Self {
        Self {
            chrom,
            start,
            end,
            bases: 0,
            min: f32::INFINITY,
            max: f32::NEG_INFINITY,
            sum: 0.0,
            sum_sq: 0.0,
        }
    }

    fn add(&mut self, value: f32, bases: u32) {
        let b = bases as f32;
        self.bases += bases;
        self.min = self.min.min(value);
        self.max = self.max.max(value);
        self.sum += value * b;
        self.sum_sq += value * value * b;
    }

    fn merge(&mut self, other: &Summary) {
        self.end = other.end;
        self.bases += other.bases;
        self.min = self.min.min(other.min);
        self.max = self.max.max(other.max);
        self.sum += other.sum;
        self.sum_sq += other.sum_sq;
    }
}

/// First zoom level: each summary starts at the first base it covers and
/// spans `reduction` bases; an interval that crosses its end is split.
/// Items are (chromosome id, start, end, value, chromosome size).
fn first_zoom(
    intervals: impl Iterator<Item = (u32, u32, u32, f32, u32)>,
    reduction: u32,
) -> Vec<Summary> {
    let mut done = Vec::new();
    let mut current: Option<Summary> = None;
    for (chrom, mut start, end, value, size) in intervals {
        if let Some(sum) = current.filter(|c| c.chrom != chrom || c.end <= start) {
            done.push(sum);
            current = None;
        }
        let sum = current.get_or_insert_with(|| {
            Summary::new(chrom, start, start.saturating_add(reduction).min(size))
        });
        while end > sum.end {
            sum.add(value, sum.end - start);
            done.push(*sum);
            start = sum.end;
            *sum = Summary::new(chrom, start, start.saturating_add(reduction).min(size));
        }
        sum.add(value, end - start);
    }
    done.extend(current);
    done
}

/// Next zoom level: merge consecutive summaries while they end within
/// `reduction` bases of the first one's start (UCSC's `bbiSummarySimpleReduce`).
fn reduce(level: &[Summary], reduction: u64) -> Vec<Summary> {
    let mut out: Vec<Summary> = Vec::new();
    for sum in level {
        match out.last_mut() {
            Some(last)
                if last.chrom == sum.chrom
                    && u64::from(sum.end) <= u64::from(last.start) + reduction =>
            {
                last.merge(sum)
            }
            _ => out.push(*sum),
        }
    }
    out
}

/// Output file that tracks its position and the largest uncompressed block.
struct Out {
    w: BufWriter<File>,
    pos: u64,
    max_raw: usize,
}

impl Out {
    fn put(&mut self, bytes: &[u8]) -> Result<()> {
        self.w.write_all(bytes)?;
        self.pos += bytes.len() as u64;
        Ok(())
    }

    /// Compress and write `raw`, returning its offset and compressed size.
    fn block(&mut self, raw: &[u8]) -> Result<(u64, u64)> {
        let mut enc = ZlibEncoder::new(Vec::new(), Compression::default());
        enc.write_all(raw)?;
        let packed = enc.finish()?;
        self.max_raw = self.max_raw.max(raw.len());
        let offset = self.pos;
        self.put(&packed)?;
        Ok((offset, packed.len() as u64))
    }
}

fn push_u16(buf: &mut Vec<u8>, v: u16) {
    buf.extend_from_slice(&v.to_le_bytes());
}
fn push_u32(buf: &mut Vec<u8>, v: u32) {
    buf.extend_from_slice(&v.to_le_bytes());
}
fn push_u64(buf: &mut Vec<u8>, v: u64) {
    buf.extend_from_slice(&v.to_le_bytes());
}
fn push_f32(buf: &mut Vec<u8>, v: f32) {
    buf.extend_from_slice(&v.to_le_bytes());
}
fn push_f64(buf: &mut Vec<u8>, v: f64) {
    buf.extend_from_slice(&v.to_le_bytes());
}

/// Write the nodes of a bulk-loaded B+ tree or R-tree over `n` items, root
/// first, each node padded to `block` slots like UCSC writes them.
///
/// `slot(buf, first, last, child)` appends the slot that covers items
/// `first..=last`; `child` is the child node offset, or `None` in a leaf.
fn write_tree_nodes(
    out: &mut Out,
    n: usize,
    block: usize,
    slot_size: [usize; 2],
    mut slot: impl FnMut(&mut Vec<u8>, usize, usize, Option<u64>),
) -> Result<()> {
    let mut levels = vec![n.div_ceil(block)];
    while levels[levels.len() - 1] > 1 {
        levels.push(levels[levels.len() - 1].div_ceil(block));
    }
    let node_size = |level: usize| 4 + block * slot_size[usize::from(level > 0)];
    let mut level_offset = vec![0u64; levels.len()];
    let mut offset = out.pos;
    for level in (0..levels.len()).rev() {
        level_offset[level] = offset;
        offset += (levels[level] * node_size(level)) as u64;
    }
    let mut buf = Vec::new();
    for level in (0..levels.len()).rev() {
        let entries = if level == 0 { n } else { levels[level - 1] };
        let per_entry = block.saturating_pow(level as u32);
        for node in 0..levels[level] {
            let range = node * block..((node + 1) * block).min(entries);
            buf.clear();
            buf.push(u8::from(level == 0));
            buf.push(0);
            push_u16(&mut buf, range.len() as u16);
            for k in range {
                let first = k * per_entry;
                let last = ((k + 1).saturating_mul(per_entry)).min(n) - 1;
                let child = (level > 0)
                    .then(|| level_offset[level - 1] + (k * node_size(level - 1)) as u64);
                slot(&mut buf, first, last, child);
            }
            buf.resize(node_size(level), 0);
            out.put(&buf)?;
        }
    }
    Ok(())
}

/// Chromosome B+ tree over the chromosomes with data, keyed by name.
fn write_chrom_tree(out: &mut Out, chroms: &[(&str, u32, u32)]) -> Result<()> {
    let mut sorted = chroms.to_vec();
    sorted.sort_unstable_by(|a, b| a.0.as_bytes().cmp(b.0.as_bytes()));
    let key_size = sorted.iter().map(|c| c.0.len()).max().unwrap_or(0);
    let block = BLOCK_SIZE.min(sorted.len());
    let mut header = Vec::with_capacity(32);
    push_u32(&mut header, BPT_MAGIC);
    push_u32(&mut header, block as u32);
    push_u32(&mut header, key_size as u32);
    push_u32(&mut header, 8);
    push_u64(&mut header, sorted.len() as u64);
    push_u64(&mut header, 0);
    out.put(&header)?;
    let slot_size = key_size + 8;
    write_tree_nodes(
        out,
        sorted.len(),
        block,
        [slot_size; 2],
        |buf, first, _, child| {
            let (name, id, size) = sorted[first];
            let key_start = buf.len();
            buf.extend_from_slice(name.as_bytes());
            buf.resize(key_start + key_size, 0);
            match child {
                Some(offset) => push_u64(buf, offset),
                None => {
                    push_u32(buf, id);
                    push_u32(buf, size);
                }
            }
        },
    )
}

/// R-tree index over `blocks`, which must be in genome order.
/// `items_per_slot` is only recorded in the header.
fn write_rtree(out: &mut Out, blocks: &[Block], items_per_slot: u32) -> Result<()> {
    let (first, last) = (blocks[0], blocks[blocks.len() - 1]);
    let mut header = Vec::with_capacity(48);
    push_u32(&mut header, CIRTREE_MAGIC);
    push_u32(&mut header, BLOCK_SIZE as u32);
    push_u64(&mut header, blocks.len() as u64);
    for v in [first.start_chrom, first.start, last.end_chrom, last.end] {
        push_u32(&mut header, v);
    }
    push_u64(&mut header, out.pos);
    push_u32(&mut header, items_per_slot);
    push_u32(&mut header, 0);
    out.put(&header)?;
    write_tree_nodes(
        out,
        blocks.len(),
        BLOCK_SIZE,
        [32, 24],
        |buf, a, b, child| {
            let (a, b) = (blocks[a], blocks[b]);
            for v in [a.start_chrom, a.start, b.end_chrom, b.end] {
                push_u32(buf, v);
            }
            match child {
                Some(offset) => push_u64(buf, offset),
                None => {
                    push_u64(buf, a.offset);
                    push_u64(buf, a.size);
                }
            }
        },
    )
}

fn write_section(out: &mut Out, chrom: u32, items: &[(u32, u32, f32)]) -> Result<Block> {
    let (start, end) = (items[0].0, items[items.len() - 1].1);
    let mut raw = Vec::with_capacity(24 + items.len() * 12);
    for v in [chrom, start, end, 0, 0] {
        push_u32(&mut raw, v);
    }
    raw.extend_from_slice(&[1, 0]); // type 1 = bedGraph
    push_u16(&mut raw, items.len() as u16);
    for &(s, e, v) in items {
        push_u32(&mut raw, s);
        push_u32(&mut raw, e);
        push_f32(&mut raw, v);
    }
    let (offset, size) = out.block(&raw)?;
    Ok(Block {
        start_chrom: chrom,
        start,
        end_chrom: chrom,
        end,
        offset,
        size,
    })
}

/// Write one zoom level: its record count, blocks of `ITEMS_PER_SLOT`
/// records, then their R-tree. Returns the data and index offsets.
fn write_zoom_level(out: &mut Out, records: &[Summary]) -> Result<(u64, u64)> {
    let data_offset = out.pos;
    out.put(&(records.len() as u32).to_le_bytes())?;
    let mut blocks = Vec::with_capacity(records.len().div_ceil(ITEMS_PER_SLOT));
    for chunk in records.chunks(ITEMS_PER_SLOT) {
        let mut raw = Vec::with_capacity(chunk.len() * 32);
        for r in chunk {
            for v in [r.chrom, r.start, r.end, r.bases] {
                push_u32(&mut raw, v);
            }
            for v in [r.min, r.max, r.sum, r.sum_sq] {
                push_f32(&mut raw, v);
            }
        }
        let (offset, size) = out.block(&raw)?;
        let (first, last) = (chunk[0], chunk[chunk.len() - 1]);
        blocks.push(Block {
            start_chrom: first.chrom,
            start: first.start,
            end_chrom: last.chrom,
            end: last.end,
            offset,
            size,
        });
    }
    let index_offset = out.pos;
    write_rtree(out, &blocks, ITEMS_PER_SLOT as u32)?;
    Ok((data_offset, index_offset))
}

/// Write `intervals` as a bigWig, as `bedGraphToBigWig` would.
///
/// `intervals` must be sorted, non-overlapping and clipped to the chromosome
/// sizes in `chroms`; it is iterated three times. Returns `false`, without
/// creating the file, when there are no intervals: a bigWig cannot be empty.
pub fn write_bigwig<I>(path: &Path, chroms: &[(String, u64)], intervals: I) -> Result<bool>
where
    I: Iterator<Item = Interval> + Clone,
{
    let mut used: Vec<usize> = Vec::new();
    let (mut count, mut bases) = (0u64, 0u64);
    for (c, s, e, _) in intervals.clone() {
        if used.last() != Some(&c) {
            used.push(c);
        }
        count += 1;
        bases += u64::from(e - s);
    }
    if count == 0 {
        return Ok(false);
    }

    let chrom_size = |c: usize| chroms[c].1.min(u64::from(u32::MAX)) as u32;
    let mut bw_id = vec![0u32; chroms.len()];
    let mut tree_chroms = Vec::with_capacity(used.len());
    for (id, &c) in used.iter().enumerate() {
        bw_id[c] = id as u32;
        tree_chroms.push((chroms[c].0.as_str(), id as u32, chrom_size(c)));
    }

    let file =
        File::create(path).with_context(|| format!("Failed to create {}", path.display()))?;
    let mut out = Out {
        w: BufWriter::new(file),
        pos: 0,
        max_raw: 0,
    };
    out.put(&[0; PREAMBLE_SIZE])?;
    let chrom_tree_offset = out.pos;
    write_chrom_tree(&mut out, &tree_chroms)?;

    // Candidate first-zoom sizes, from the average interval size up in steps
    // of 4, and how many records each would need (UCSC's resScales/resSizes).
    let scales: Vec<u64> =
        std::iter::successors(Some((bases / count).clamp(10, MAX_SCALE)), |&r| {
            (r <= MAX_SCALE / ZOOM_INCREMENT).then_some(r * ZOOM_INCREMENT)
        })
        .take(MAX_ZOOM_LEVELS)
        .collect();
    let mut res_sizes = vec![0u64; scales.len()];
    let mut res_ends = vec![0u64; scales.len()];

    let data_offset = out.pos;
    out.put(&0u64.to_le_bytes())?;
    let mut total_bases = 0u64;
    let (mut total_min, mut total_max) = (f64::INFINITY, f64::NEG_INFINITY);
    let (mut total_sum, mut total_sum_sq) = (0f64, 0f64);
    let mut sections = Vec::new();
    let mut items: Vec<(u32, u32, f32)> = Vec::with_capacity(ITEMS_PER_SLOT);
    let mut chrom = 0;
    for (c, s, e, v) in intervals.clone() {
        let id = bw_id[c];
        if !items.is_empty() && (id != chrom || items.len() == ITEMS_PER_SLOT) {
            sections.push(write_section(&mut out, chrom, &items)?);
            items.clear();
        }
        if id != chrom {
            res_ends.fill(0);
        }
        chrom = id;
        items.push((s, e, v));

        // UCSC multiplies in f32 and sums in f64.
        let size = e - s;
        total_bases += u64::from(size);
        total_min = total_min.min(f64::from(v));
        total_max = total_max.max(f64::from(v));
        total_sum += f64::from(v * size as f32);
        total_sum_sq += f64::from(v * v * size as f32);

        let (s, e) = (u64::from(s), u64::from(e));
        for ((&scale, end), n) in scales.iter().zip(&mut res_ends).zip(&mut res_sizes) {
            if s >= *end {
                *n += 1;
                *end = s + scale;
            }
            if e > *end {
                let steps = (e - *end).div_ceil(scale);
                *n += steps;
                *end += steps * scale;
            }
        }
    }
    sections.push(write_section(&mut out, chrom, &items)?);
    let index_offset = out.pos;
    write_rtree(&mut out, &sections, 1)?;

    // As UCSC's `bbiWriteZoomLevels`: the first zoom level is the finest whose
    // estimated compressed size is at most half the data, and each further
    // level is 4x coarser, until one no longer has fewer records.
    let data_size = index_offset - data_offset;
    let first = (0..scales.len())
        .find(|&i| res_sizes[i] * 32 / 2 <= data_size / 2)
        .unwrap_or(0);
    let mut reduction = scales[first];
    let mut level = first_zoom(
        intervals.map(|(c, s, e, v)| (bw_id[c], s, e, v, chrom_size(c))),
        reduction as u32,
    );
    let mut zoom_headers = vec![(reduction, write_zoom_level(&mut out, &level)?)];
    let mut zoom_count = res_sizes[first];
    while zoom_headers.len() < MAX_ZOOM_LEVELS {
        reduction *= ZOOM_INCREMENT;
        if reduction > u64::from(u32::MAX) {
            break;
        }
        level = reduce(&level, reduction);
        if level.len() as u64 >= zoom_count {
            break;
        }
        zoom_count = level.len() as u64;
        zoom_headers.push((reduction, write_zoom_level(&mut out, &level)?));
    }
    out.put(&BIGWIG_MAGIC.to_le_bytes())?;

    let mut pre = Vec::with_capacity(PREAMBLE_SIZE);
    push_u32(&mut pre, BIGWIG_MAGIC);
    push_u16(&mut pre, 4);
    push_u16(&mut pre, zoom_headers.len() as u16);
    push_u64(&mut pre, chrom_tree_offset);
    push_u64(&mut pre, data_offset);
    push_u64(&mut pre, index_offset);
    push_u16(&mut pre, 0); // fieldCount
    push_u16(&mut pre, 0); // definedFieldCount
    push_u64(&mut pre, 0); // autoSqlOffset
    push_u64(&mut pre, (PREAMBLE_SIZE - 40) as u64);
    push_u32(&mut pre, out.max_raw.max(ITEMS_PER_SLOT * 32) as u32);
    push_u64(&mut pre, 0); // extensionOffset
    for &(reduction, (data, index)) in &zoom_headers {
        push_u32(&mut pre, reduction as u32);
        push_u32(&mut pre, 0);
        push_u64(&mut pre, data);
        push_u64(&mut pre, index);
    }
    pre.resize(PREAMBLE_SIZE - 40, 0);
    push_u64(&mut pre, total_bases);
    for v in [total_min, total_max, total_sum, total_sum_sq] {
        push_f64(&mut pre, v);
    }

    let mut w = out.w;
    w.seek(SeekFrom::Start(0))?;
    w.write_all(&pre)?;
    w.seek(SeekFrom::Start(data_offset))?;
    w.write_all(&(sections.len() as u64).to_le_bytes())?;
    w.flush()
        .with_context(|| format!("Failed to write {}", path.display()))?;
    Ok(true)
}
