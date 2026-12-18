//! GTF annotation file parser.
//!
//! Parses GTF/GFF2 format files to extract gene, transcript, and exon
//! information. Computes effective gene lengths as the total number of
//! non-overlapping exon bases (matching featureCounts behavior).
//! Also extracts transcript-level structure (exon blocks, CDS ranges) for
//! use by RSeQC-equivalent tools.

use anyhow::{Context, Result};
use indexmap::IndexMap;
use std::collections::{BTreeSet, HashMap};
use std::io::BufRead;

/// Represents a single exon interval.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Exon {
    /// Chromosome/contig name
    pub chrom: String,
    /// Start position (1-based, inclusive, as in GTF)
    pub start: u64,
    /// End position (1-based, inclusive, as in GTF)
    pub end: u64,
    /// Strand: '+', '-', or '.'
    pub strand: char,
}

/// Represents a single transcript with its exon blocks and optional CDS range.
///
/// Transcript-level structure is needed by RSeQC-equivalent tools that require
/// per-transcript exon/intron/CDS information (e.g. read_distribution,
/// junction_annotation, inner_distance).
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Transcript {
    /// Transcript identifier (from transcript_id attribute)
    pub transcript_id: String,
    /// Whether the GTF gave a `transcript_id`. Features without one are grouped
    /// per gene under a synthetic `{gene_id}__no_tx` identifier.
    pub has_transcript_id: bool,
    /// Chromosome/contig name
    pub chrom: String,
    /// Transcript start (minimum of all exon starts, 1-based inclusive)
    pub start: u64,
    /// Transcript end (maximum of all exon ends, 1-based inclusive)
    pub end: u64,
    /// Strand: '+', '-', or '.'
    pub strand: char,
    /// Sorted exon blocks as (start, end) pairs (1-based inclusive)
    pub exons: Vec<(u64, u64)>,
    /// Start of the transcript's first `exon` line in file order (1-based).
    ///
    /// nf-core's `gtf2bed` sorts its BED rows by this value (not by the
    /// lowest exon start), so tools that follow the BED's row order need it.
    pub first_exon_start: u64,
    /// CDS start (minimum of all CDS feature starts, 1-based inclusive).
    /// `None` for non-coding transcripts.
    pub cds_start: Option<u64>,
    /// CDS end (maximum of all CDS feature ends, 1-based inclusive).
    /// `None` for non-coding transcripts.
    pub cds_end: Option<u64>,
}

/// Represents a gene with all its exons and transcripts.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub struct Gene {
    /// Gene identifier (from gene_id attribute)
    pub gene_id: String,
    /// Chromosome/contig name (populated from GTF, used by downstream tools)
    pub chrom: String,
    /// Gene start (minimum of all exon starts, 1-based)
    pub start: u64,
    /// Gene end (maximum of all exon ends, 1-based)
    pub end: u64,
    /// Strand: '+', '-', or '.' (populated from GTF, used by downstream tools)
    pub strand: char,
    /// All exons belonging to this gene (flattened across transcripts, duplicates kept).
    ///
    /// [`parse_gtf`] stores them in the order Subread featureCounts lists them in
    /// the `Chr`/`Start`/`End`/`Strand` columns of its counts file.
    pub exons: Vec<Exon>,
    /// Effective length: total non-overlapping exon bases
    pub effective_length: u64,
    /// Additional extracted attributes (e.g. gene_biotype, gene_name).
    ///
    /// Keys are attribute names, values are the attribute values from the GTF.
    /// Only attributes requested via `extra_attributes` in [`parse_gtf`] are stored.
    pub attributes: HashMap<String, String>,
    /// Per-transcript exon/CDS structure, built from transcript_id grouping.
    ///
    /// This is populated during GTF parsing and provides the transcript-level
    /// detail needed by RSeQC-equivalent tools. May be empty if the GTF lacks
    /// transcript_id attributes.
    pub transcripts: Vec<Transcript>,
}

/// Parse a GTF attribute string to extract a specific attribute value.
///
/// GTF attributes are semicolon-separated key-value pairs like:
/// `gene_id "ENSG00000223972"; gene_name "DDX11L1";`
///
/// The value is returned borrowed from `attributes` so callers only allocate
/// when they need to keep it.
fn get_attribute<'a>(attributes: &'a str, key: &str) -> Option<&'a str> {
    for attr in attributes.split(';') {
        let attr = attr.trim();
        if attr.is_empty() {
            continue;
        }
        // Split on first whitespace
        if let Some(pos) = attr.find(|c: char| c.is_whitespace()) {
            let (k, v) = attr.split_at(pos);
            if k.trim() == key {
                // Remove surrounding quotes and whitespace
                return Some(v.trim().trim_matches('"'));
            }
        }
    }
    None
}

/// Extract two attribute values in a single pass over the attribute string.
///
/// `parse_gtf` needs `gene_id` and `transcript_id` for every feature line it
/// keeps. Ensembl/GENCODE lines carry a dozen attributes, so scanning once for
/// both is materially cheaper than calling [`get_attribute`] twice.
fn get_two_attributes<'a>(
    attributes: &'a str,
    key1: &str,
    key2: &str,
) -> (Option<&'a str>, Option<&'a str>) {
    let mut val1 = None;
    let mut val2 = None;

    for attr in attributes.split(';') {
        let attr = attr.trim();
        if attr.is_empty() {
            continue;
        }
        let Some(pos) = attr.find(|c: char| c.is_whitespace()) else {
            continue;
        };
        let (k, v) = attr.split_at(pos);
        let k = k.trim();
        // First occurrence wins, matching get_attribute's behaviour.
        if val1.is_none() && k == key1 {
            val1 = Some(v.trim().trim_matches('"'));
        } else if val2.is_none() && k == key2 {
            val2 = Some(v.trim().trim_matches('"'));
        }
        if val1.is_some() && val2.is_some() {
            break;
        }
    }

    (val1, val2)
}

/// Split a GTF line into its 9 tab-separated fields without allocating.
///
/// Returns `None` if the line has fewer than 9 fields, which is the same
/// "skip this line" condition the previous `split('\t').collect()` produced.
/// Field 9 runs to the next tab or to end of line, also matching `split`.
#[inline]
fn split_gtf_fields(line: &str) -> Option<[&str; 9]> {
    let mut fields: [&str; 9] = [""; 9];
    let mut start = 0usize;
    let mut n = 0usize;

    for pos in memchr::memchr_iter(b'\t', line.as_bytes()) {
        // Tab is ASCII, so these indices are always UTF-8 boundaries.
        fields[n] = &line[start..pos];
        n += 1;
        start = pos + 1;
        if n == 8 {
            break;
        }
    }
    if n < 8 {
        return None;
    }

    let rest = &line[start..];
    fields[8] = match memchr::memchr(b'\t', rest.as_bytes()) {
        Some(p) => &rest[..p],
        None => rest,
    };
    Some(fields)
}

/// Borrowed lookup key for the `(gene_id, transcript_id)` transcript map.
///
/// Lets the parser probe `tx_builders` with `&str` slices from the line buffer
/// and allocate the owned `String` key only when a new transcript is inserted.
struct TxKeyRef<'a>(&'a str, &'a str);

impl std::hash::Hash for TxKeyRef<'_> {
    fn hash<H: std::hash::Hasher>(&self, state: &mut H) {
        // Must match `(String, String)`'s derived tuple hash: String hashes as str.
        self.0.hash(state);
        self.1.hash(state);
    }
}

impl indexmap::Equivalent<(String, String)> for TxKeyRef<'_> {
    fn equivalent(&self, key: &(String, String)) -> bool {
        self.0 == key.0 && self.1 == key.1
    }
}

/// Strip a trailing `\n` and optional `\r` from a raw line buffer.
#[inline]
fn trim_line_end(buf: &[u8]) -> &[u8] {
    let mut end = buf.len();
    if end > 0 && buf[end - 1] == b'\n' {
        end -= 1;
        if end > 0 && buf[end - 1] == b'\r' {
            end -= 1;
        }
    }
    &buf[..end]
}

/// Compute the total number of non-overlapping bases across a set of intervals.
///
/// This matches featureCounts behavior for computing effective gene length:
/// merge overlapping exons and sum their lengths.
fn compute_non_overlapping_length(exons: &[Exon]) -> u64 {
    if exons.is_empty() {
        return 0;
    }

    // Collect all intervals as (start, end) and sort by start
    let mut intervals: Vec<(u64, u64)> = exons.iter().map(|e| (e.start, e.end)).collect();
    intervals.sort_unstable();

    // Merge overlapping intervals
    let mut total_bases: u64 = 0;
    let mut current_start = intervals[0].0;
    let mut current_end = intervals[0].1;

    for &(start, end) in &intervals[1..] {
        if start <= current_end + 1 {
            // Overlapping or adjacent, extend
            current_end = current_end.max(end);
        } else {
            // Non-overlapping, count previous interval
            total_bases += current_end - current_start + 1;
            current_start = start;
            current_end = end;
        }
    }
    // Count the last interval
    total_bases += current_end - current_start + 1;

    total_bases
}

/// Reference to one exon line of the GTF in a per-chromosome feature table.
#[derive(Debug, Clone, Copy)]
struct FeatureRef {
    /// Exon start (1-based), the only sort key featureCounts uses
    start: u64,
    /// Index of the owning gene in the gene map
    gene_idx: usize,
    /// Index of the exon within the gene's `exons` vector (GTF order)
    exon_idx: usize,
}

/// Sort features by start exactly as Subread's `merge_sort` + `feature_merge` do.
///
/// featureCounts (`sort_feature_info` in `readSummary.c`, `merge_sort_run` in
/// `core.c`) sorts each chromosome's exon table by start only, using a top-down
/// merge sort that falls back to selection sort for runs of 11 or fewer items and
/// that takes the *right-hand* item on ties when merging. Neither step is stable,
/// so exons that share a start come out in an order that depends on the whole
/// chromosome's table. Reproducing the algorithm is the only way to match it.
fn subread_merge_sort(items: &mut [FeatureRef]) {
    let n = items.len();
    if n > 11 {
        let half = n / 2;
        subread_merge_sort(&mut items[..half]);
        subread_merge_sort(&mut items[half..]);
        let (left, right) = items.split_at(half);
        let mut merged = Vec::with_capacity(n);
        let (mut i, mut j) = (0, 0);
        while merged.len() < n {
            // `ret_start[read_1] >= ret_start[read_2]` picks the right item on ties
            if i >= left.len() || (j < right.len() && left[i].start >= right[j].start) {
                merged.push(right[j]);
                j += 1;
            } else {
                merged.push(left[i]);
                i += 1;
            }
        }
        items.copy_from_slice(&merged);
    } else {
        // basic_sort_run: selection sort that swaps the first strict minimum into place
        for i in 0..n.saturating_sub(1) {
            let mut min_j = i;
            for j in (i + 1)..n {
                if items[min_j].start > items[j].start {
                    min_j = j;
                }
            }
            if min_j != i {
                items.swap(i, min_j);
            }
        }
    }
}

/// Map a GTF strand character to the strand class featureCounts groups by.
///
/// featureCounts stores `-` as 1, `+` as 0 and anything else as -1 (printed `.`).
fn featurecounts_strand_class(strand: char) -> i8 {
    match strand {
        '-' => 1,
        '+' => 0,
        _ => -1,
    }
}

/// Compute, for each gene, the order in which featureCounts lists its exons.
///
/// featureCounts (`fc_write_final_gene_results`) walks its sorted exon table:
/// chromosomes in order of first appearance in the GTF, and within each
/// chromosome the exons sorted by [`subread_merge_sort`]. It collects each gene's
/// exons in that order, then prints them grouped by (chromosome, strand) in the
/// order each group first appears. Exons are neither merged nor deduplicated.
///
/// # Arguments
/// * `chrom_tables` - Per-chromosome exon tables in GTF line order, with
///   chromosomes in order of first appearance
/// * `genes` - The parsed genes, whose `exons` are still in GTF line order
///
/// # Returns
/// One permutation per gene (indices into that gene's `exons`).
fn featurecounts_exon_order(
    chrom_tables: IndexMap<String, Vec<FeatureRef>>,
    genes: &IndexMap<String, Gene>,
) -> Vec<Vec<usize>> {
    let mut sorted_per_gene: Vec<Vec<usize>> = genes
        .values()
        .map(|g| Vec::with_capacity(g.exons.len()))
        .collect();
    for (_, mut table) in chrom_tables {
        subread_merge_sort(&mut table);
        for f in table {
            sorted_per_gene[f.gene_idx].push(f.exon_idx);
        }
    }

    sorted_per_gene
        .into_iter()
        .zip(genes.values())
        .map(|(sorted, gene)| {
            let mut order = Vec::with_capacity(sorted.len());
            let mut taken = vec![false; sorted.len()];
            for i in 0..sorted.len() {
                if taken[i] {
                    continue;
                }
                let first = &gene.exons[sorted[i]];
                let class = featurecounts_strand_class(first.strand);
                for j in i..sorted.len() {
                    let e = &gene.exons[sorted[j]];
                    if !taken[j]
                        && e.chrom == first.chrom
                        && featurecounts_strand_class(e.strand) == class
                    {
                        taken[j] = true;
                        order.push(sorted[j]);
                    }
                }
            }
            order
        })
        .collect()
}

/// Intermediate accumulator for building a transcript from parsed GTF features.
struct TranscriptBuilder {
    /// Transcript identifier
    transcript_id: String,
    /// Whether the identifier came from a `transcript_id` attribute
    has_transcript_id: bool,
    /// Chromosome (from first exon)
    chrom: String,
    /// Strand (from first exon)
    strand: char,
    /// Exon intervals: (start, end), 1-based inclusive
    exons: Vec<(u64, u64)>,
    /// CDS intervals: (start, end), 1-based inclusive
    cds: Vec<(u64, u64)>,
    /// start_codon intervals: (start, end), 1-based inclusive
    start_codons: Vec<(u64, u64)>,
    /// stop_codon intervals: (start, end), 1-based inclusive
    stop_codons: Vec<(u64, u64)>,
}

/// Counters collected while scanning a GTF, used to explain an empty parse.
#[derive(Debug, Default)]
struct GtfParseDiagnostics {
    /// Non-comment, non-empty lines seen.
    data_lines: u64,
    /// Lines with fewer than the 9 mandatory tab-separated columns.
    short_lines: u64,
    /// Well-formed `exon` lines seen (before the gene_id check).
    exon_lines: u64,
    /// Feature lines of a type we consume that carried no `gene_id` attribute.
    missing_gene_id: u64,
    /// Distinct values seen in column 3 (the feature-type column).
    feature_types: BTreeSet<String>,
}

/// Build the fatal error raised when a GTF yields no genes.
///
/// The message names the most likely root cause based on what the scan saw,
/// so the failure is actionable instead of surfacing later as an unrelated
/// "chromosome name mismatch".
fn empty_gtf_error(path: &str, diag: &GtfParseDiagnostics) -> anyhow::Error {
    let cause = if diag.data_lines == 0 {
        "the file contains no annotation lines (it is empty, or every line is a comment)"
            .to_string()
    } else if diag.short_lines == diag.data_lines {
        format!(
            "all {} annotation lines have fewer than the 9 mandatory tab-separated GTF columns \
             (truncated file, or space- instead of tab-separated)",
            diag.data_lines
        )
    } else if diag.exon_lines == 0 {
        let types: Vec<&str> = diag
            .feature_types
            .iter()
            .take(8)
            .map(|s| s.as_str())
            .collect();
        format!(
            "no 'exon' features were found; feature types present: {}{}. \
             GFF3 files (which use 'ID='/'Parent=' attributes) are not supported — convert to GTF",
            if types.is_empty() {
                "none".to_string()
            } else {
                types.join(", ")
            },
            if diag.feature_types.len() > 8 {
                ", ..."
            } else {
                ""
            }
        )
    } else if diag.missing_gene_id > 0 {
        format!(
            "{} feature lines were found but none carried a 'gene_id' attribute \
             (GFF3 files use 'ID='/'Parent=' instead — convert to GTF)",
            diag.missing_gene_id
        )
    } else {
        "the file has exon features with gene_id attributes, but none could be assembled into a \
         gene"
            .to_string()
    };

    anyhow::anyhow!(
        "No genes could be extracted from GTF file '{}': {}.\n\
         \n\
         The selected tools need a gene annotation, so processing cannot continue.\n\
         Check that the file is uncorrupted, tab-separated GTF (not GFF3) with 'exon' features \
         carrying 'gene_id' attributes, or use --tools to run only tools that need no annotation.",
        path,
        cause
    )
}

/// Largest coordinate a BAM file can address (positions are signed 32-bit).
const MAX_GTF_COORDINATE: u64 = i32::MAX as u64;

/// Parse a GTF file and return a map of gene_id -> Gene.
///
/// Extracts all exon and CDS features, groups them by gene_id, and builds
/// transcript-level structures by grouping exons/CDS by transcript_id.
/// Computes effective gene length from non-overlapping exon bases.
/// Returns genes in the order they are first encountered in the GTF.
///
/// # Arguments
/// * `path` - Path to the GTF annotation file
/// * `extra_attributes` - Additional GTF attribute names to extract (e.g. `["gene_biotype", "gene_name"]`)
///
/// # Returns
/// An IndexMap preserving insertion order of gene_id -> Gene
pub fn parse_gtf(path: &str, extra_attributes: &[String]) -> Result<IndexMap<String, Gene>> {
    let mut reader = crate::io::open_reader(path)
        .with_context(|| format!("Failed to open GTF file: {}", path))?;

    let mut genes: IndexMap<String, Gene> = IndexMap::new();

    // Accumulate transcript-level data: (gene_id, transcript_id) -> TranscriptBuilder
    // Use IndexMap to preserve insertion order within each gene
    let mut tx_builders: IndexMap<(String, String), TranscriptBuilder> = IndexMap::new();

    // Per-chromosome exon tables, mirroring featureCounts' feature table
    let mut chrom_tables: IndexMap<String, Vec<FeatureRef>> = IndexMap::new();

    // Diagnostics, used to explain *why* nothing was extracted if the file
    // turns out to yield no genes (see `empty_gtf_error`).
    let mut diag = GtfParseDiagnostics::default();

    // Reused for every line so the parser does not allocate a String per line.
    // Annotation files run to millions of lines, so that adds up.
    let mut buf: Vec<u8> = Vec::with_capacity(4096);
    let mut line_number: u64 = 0;

    loop {
        buf.clear();
        let n = reader
            .read_until(b'\n', &mut buf)
            .with_context(|| format!("Failed to read line {} of GTF file", line_number + 1))?;
        if n == 0 {
            break;
        }
        line_number += 1;
        // Validate every line, comments included, with the error `lines()` gave.
        let line = std::str::from_utf8(trim_line_end(&buf))
            .map_err(|_| {
                std::io::Error::new(
                    std::io::ErrorKind::InvalidData,
                    "stream did not contain valid UTF-8",
                )
            })
            .with_context(|| format!("Failed to read line {line_number} of GTF file"))?;

        // Skip comments and empty lines
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        diag.data_lines += 1;

        let Some(fields) = split_gtf_fields(line) else {
            diag.short_lines += 1;
            continue;
        };

        let feature_type = fields[2];
        if feature_type == "exon" {
            diag.exon_lines += 1;
        }
        if !diag.feature_types.contains(feature_type) {
            diag.feature_types.insert(feature_type.to_string());
        }

        // We care about exon, CDS, start_codon, and stop_codon features
        if feature_type != "exon"
            && feature_type != "CDS"
            && feature_type != "start_codon"
            && feature_type != "stop_codon"
        {
            continue;
        }

        let chrom = fields[0];
        let start: u64 = fields[3].parse().with_context(|| {
            format!(
                "Malformed GTF at line {line_number}: invalid start position '{}'",
                fields[3]
            )
        })?;
        let end: u64 = fields[4].parse().with_context(|| {
            format!(
                "Malformed GTF at line {line_number}: invalid end position '{}'",
                fields[4]
            )
        })?;
        anyhow::ensure!(
            start <= end,
            "Malformed GTF at line {line_number}: start ({start}) > end ({end}) for \
             {feature_type} on {chrom}"
        );
        // GTF is 1-based, and BAM positions are signed 32-bit, so anything
        // outside 1..=i32::MAX cannot match a read (and start 0 would underflow).
        anyhow::ensure!(
            start >= 1 && end <= MAX_GTF_COORDINATE,
            "Malformed GTF at line {line_number}: {feature_type} on {chrom} spans \
             {start}-{end}, but coordinates must be between 1 and {MAX_GTF_COORDINATE}"
        );
        let strand = fields[6].chars().next().unwrap_or('.');

        let attr_str = fields[8];
        // Both ids are needed for every line that gets this far, so scan once.
        let (gene_id, transcript_id) = get_two_attributes(attr_str, "gene_id", "transcript_id");
        let Some(gene_id) = gene_id else {
            // Skip features without gene_id (GFF3 uses ID=/Parent= instead)
            diag.missing_gene_id += 1;
            continue;
        };

        // For exon features, update the gene-level data (unchanged from original)
        if feature_type == "exon" {
            // Look up first so the common case (gene already seen) allocates
            // only the per-exon chromosome string.
            let (gene_idx, exon_idx) =
                if let Some((gene_idx, _, gene)) = genes.get_full_mut(gene_id) {
                    gene.start = gene.start.min(start);
                    gene.end = gene.end.max(end);
                    gene.exons.push(Exon {
                        chrom: chrom.to_string(),
                        start,
                        end,
                        strand,
                    });
                    (gene_idx, gene.exons.len() - 1)
                } else {
                    // Extract extra attributes from the first exon encountered for this gene
                    let mut attrs = HashMap::new();
                    for attr_name in extra_attributes {
                        if let Some(val) = get_attribute(attr_str, attr_name) {
                            attrs.insert(attr_name.clone(), val.to_string());
                        }
                    }
                    let (gene_idx, _) = genes.insert_full(
                        gene_id.to_string(),
                        Gene {
                            gene_id: gene_id.to_string(),
                            chrom: chrom.to_string(),
                            start,
                            end,
                            strand,
                            exons: vec![Exon {
                                chrom: chrom.to_string(),
                                start,
                                end,
                                strand,
                            }],
                            effective_length: 0, // computed later
                            attributes: attrs,
                            transcripts: Vec::new(), // populated later
                        },
                    );
                    (gene_idx, 0)
                };

            // Record the exon in its chromosome's feature table (GTF line order)
            // so the featureCounts listing order can be reproduced after parsing.
            let feature = FeatureRef {
                start,
                gene_idx,
                exon_idx,
            };
            match chrom_tables.get_mut(chrom) {
                Some(table) => table.push(feature),
                None => {
                    chrom_tables.insert(chrom.to_string(), vec![feature]);
                }
            }
        }

        // Accumulate transcript-level data for both exon and CDS features.
        // Features without transcript_id are grouped under a synthetic key.
        let has_transcript_id = transcript_id.is_some();
        let synthetic_tx_id;
        let transcript_id = match transcript_id {
            Some(id) => id,
            None => {
                synthetic_tx_id = format!("{}__no_tx", gene_id);
                &synthetic_tx_id
            }
        };

        // Probe with borrowed slices; only allocate the owned key on insert.
        let builder = match tx_builders.get_mut(&TxKeyRef(gene_id, transcript_id)) {
            Some(builder) => builder,
            None => {
                let key = (gene_id.to_string(), transcript_id.to_string());
                tx_builders.entry(key).or_insert_with(|| TranscriptBuilder {
                    transcript_id: transcript_id.to_string(),
                    has_transcript_id,
                    chrom: chrom.to_string(),
                    strand,
                    exons: Vec::new(),
                    cds: Vec::new(),
                    start_codons: Vec::new(),
                    stop_codons: Vec::new(),
                })
            }
        };

        match feature_type {
            "exon" => builder.exons.push((start, end)),
            "CDS" => builder.cds.push((start, end)),
            "start_codon" => builder.start_codons.push((start, end)),
            "stop_codon" => builder.stop_codons.push((start, end)),
            _ => unreachable!(),
        }
    }

    // A GTF that yields no genes is unusable for every downstream analysis.
    // Fail here, where the root cause is still known, rather than letting the
    // empty annotation surface later as a bogus chromosome-name mismatch.
    if genes.is_empty() {
        return Err(empty_gtf_error(path, &diag));
    }

    // Build Transcript structs from accumulated data and attach to genes
    for ((gene_id, _), mut builder) in tx_builders {
        // Skip transcript builders that have no exons (CDS-only entries are useless)
        if builder.exons.is_empty() {
            continue;
        }

        // Remember the first exon line before sorting (gtf2bed's sort key).
        let first_exon_start = builder.exons[0].0;

        // Sort exon blocks by start position
        builder.exons.sort_unstable();

        let tx_start = builder.exons.first().map(|e| e.0).unwrap_or(0);
        let tx_end = builder.exons.last().map(|e| e.1).unwrap_or(0);

        // Compute CDS range (thickStart/thickEnd) using start_codon/stop_codon
        // positions with strand-aware logic matching the Perl gtf2bed script
        // used by upstream nf-core/rnaseq.
        //
        // The Perl script stores the start of the last start_codon line and the
        // end of the last stop_codon line (overwriting on each occurrence).
        // For split codons spanning exon boundaries, multiple GTF lines exist
        // for the same codon; the Perl script keeps the last line's values.
        //
        // For + strand: thick_start = last_sc_start, thick_end = last_stc_end
        // For - strand: the Perl script swaps and adjusts:
        //   thick_start = last_stc_end - 2, thick_end = last_sc_start + 2
        //   (this reconstructs the codon span from a single position,
        //    correct for non-split codons and matching upstream behavior)
        // Missing codons fall back to transcript boundaries (tx_start/tx_end).
        // Transcripts with CDS features but no codon features get tx_start/tx_end.
        let (cds_start, cds_end) = if builder.cds.is_empty() {
            (None, None)
        } else {
            let has_start_codon = !builder.start_codons.is_empty();
            let has_stop_codon = !builder.stop_codons.is_empty();

            let thick_start;
            let thick_end;

            if has_start_codon || has_stop_codon {
                // Use the last codon line seen (matching Perl overwrite semantics).
                // For split codons across exon boundaries, multiple GTF lines exist;
                // the Perl script simply overwrites with each line, keeping the last.
                let last_start_codon_start = builder.start_codons.last().map(|c| c.0);
                let last_stop_codon_end = builder.stop_codons.last().map(|c| c.1);

                match builder.strand {
                    '+' => {
                        // + strand: thick_start = last start_codon start
                        //           thick_end   = last stop_codon end
                        thick_start = last_start_codon_start.unwrap_or(tx_start);
                        thick_end = last_stop_codon_end.unwrap_or(tx_end);
                    }
                    '-' => {
                        // - strand: Perl swaps then adjusts:
                        //   thick_start = last_stop_codon_end - 2
                        //   thick_end   = last_start_codon_start + 2
                        thick_start = last_stop_codon_end
                            .map(|e| e.saturating_sub(2))
                            .unwrap_or(tx_start);
                        thick_end = last_start_codon_start.map(|s| s + 2).unwrap_or(tx_end);
                    }
                    _ => {
                        // Unknown strand: fall back to transcript boundaries
                        thick_start = tx_start;
                        thick_end = tx_end;
                    }
                }
            } else {
                // CDS features but no codon features: use transcript boundaries
                thick_start = tx_start;
                thick_end = tx_end;
            }

            (Some(thick_start), Some(thick_end))
        };

        let transcript = Transcript {
            transcript_id: builder.transcript_id,
            has_transcript_id: builder.has_transcript_id,
            chrom: builder.chrom,
            start: tx_start,
            end: tx_end,
            strand: builder.strand,
            exons: builder.exons,
            first_exon_start,
            cds_start,
            cds_end,
        };

        // Attach to the parent gene (which must exist since we only created
        // transcript builders for features that also had exon lines)
        if let Some(gene) = genes.get_mut(&gene_id) {
            gene.transcripts.push(transcript);
        }
    }

    // Put each gene's exons in featureCounts listing order
    let orders = featurecounts_exon_order(chrom_tables, &genes);
    for (gene, order) in genes.values_mut().zip(orders) {
        let gtf_order = std::mem::take(&mut gene.exons);
        gene.exons = order.into_iter().map(|i| gtf_order[i].clone()).collect();
    }

    // Compute effective lengths for all genes
    for gene in genes.values_mut() {
        gene.effective_length = compute_non_overlapping_length(&gene.exons);
    }

    Ok(genes)
}

/// Check whether a given attribute name exists in a GTF file.
///
/// Scans up to `max_lines` data lines (non-comment, non-empty) and returns
/// `true` if the attribute is found in at least one exon feature.
pub fn attribute_exists_in_gtf(path: &str, attribute_name: &str, max_lines: usize) -> bool {
    let reader = match crate::io::open_reader(path) {
        Ok(r) => r,
        Err(_) => return false,
    };
    let mut checked = 0;
    for line in reader.lines() {
        let line = match line {
            Ok(l) => l,
            Err(_) => break,
        };
        if line.starts_with('#') || line.is_empty() {
            continue;
        }
        let Some(fields) = split_gtf_fields(&line) else {
            continue;
        };
        if fields[2] != "exon" {
            continue;
        }
        if get_attribute(fields[8], attribute_name).is_some() {
            return true;
        }
        checked += 1;
        if checked >= max_lines {
            break;
        }
    }
    false
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_get_attribute() {
        let attrs =
            r#"gene_id "ENSG00000223972"; transcript_id "ENST00000456328"; gene_name "DDX11L1";"#;
        assert_eq!(get_attribute(attrs, "gene_id"), Some("ENSG00000223972"));
        assert_eq!(get_attribute(attrs, "gene_name"), Some("DDX11L1"));
        assert_eq!(get_attribute(attrs, "missing"), None);
    }

    #[test]
    fn test_get_two_attributes_single_pass() {
        let attrs =
            r#"gene_id "ENSG1"; transcript_id "ENST1"; gene_name "NAME"; transcript_id "ENST2";"#;
        // Both found, first occurrence wins (same as get_attribute).
        assert_eq!(
            get_two_attributes(attrs, "gene_id", "transcript_id"),
            (Some("ENSG1"), Some("ENST1"))
        );
        // Order of the requested keys does not matter.
        assert_eq!(
            get_two_attributes(attrs, "transcript_id", "gene_id"),
            (Some("ENST1"), Some("ENSG1"))
        );
        // Missing keys come back as None.
        assert_eq!(
            get_two_attributes(attrs, "gene_id", "missing"),
            (Some("ENSG1"), None)
        );
    }

    #[test]
    fn test_split_gtf_fields() {
        let line = "chr1\tensembl\texon\t100\t200\t.\t+\t.\tgene_id \"G1\";";
        let fields = split_gtf_fields(line).expect("9 fields");
        assert_eq!(fields[0], "chr1");
        assert_eq!(fields[2], "exon");
        assert_eq!(fields[3], "100");
        assert_eq!(fields[4], "200");
        assert_eq!(fields[6], "+");
        assert_eq!(fields[8], "gene_id \"G1\";");

        // Fewer than 9 fields is skipped, matching the previous behaviour.
        assert!(split_gtf_fields("chr1\tensembl\texon").is_none());

        // A 10th field is truncated at the tab, like split('\t').nth(8).
        let extra = "a\tb\tc\td\te\tf\tg\th\tattrs\ttrailing";
        assert_eq!(split_gtf_fields(extra).unwrap()[8], "attrs");
    }

    #[test]
    fn test_trim_line_end() {
        assert_eq!(trim_line_end(b"abc\n"), b"abc");
        assert_eq!(trim_line_end(b"abc\r\n"), b"abc");
        assert_eq!(trim_line_end(b"abc"), b"abc");
        assert_eq!(trim_line_end(b"\n"), b"");
        assert_eq!(trim_line_end(b""), b"");
    }

    #[test]
    fn test_non_overlapping_length() {
        // Single exon: 100-200 = 101 bases
        let exons = vec![Exon {
            chrom: "chr1".to_string(),
            start: 100,
            end: 200,
            strand: '+',
        }];
        assert_eq!(compute_non_overlapping_length(&exons), 101);

        // Two non-overlapping exons
        let exons = vec![
            Exon {
                chrom: "chr1".to_string(),
                start: 100,
                end: 200,
                strand: '+',
            },
            Exon {
                chrom: "chr1".to_string(),
                start: 300,
                end: 400,
                strand: '+',
            },
        ];
        assert_eq!(compute_non_overlapping_length(&exons), 202);

        // Two overlapping exons: 100-200, 150-250 -> merged 100-250 = 151
        let exons = vec![
            Exon {
                chrom: "chr1".to_string(),
                start: 100,
                end: 200,
                strand: '+',
            },
            Exon {
                chrom: "chr1".to_string(),
                start: 150,
                end: 250,
                strand: '+',
            },
        ];
        assert_eq!(compute_non_overlapping_length(&exons), 151);

        // Empty
        let exons: Vec<Exon> = vec![];
        assert_eq!(compute_non_overlapping_length(&exons), 0);
    }

    /// Helper to create a temporary GTF file for testing.
    fn write_temp_gtf(content: &str) -> (std::path::PathBuf, std::fs::File) {
        use std::io::Write;
        use std::sync::atomic::{AtomicU64, Ordering};
        static COUNTER: AtomicU64 = AtomicU64::new(0);
        let dir = std::env::temp_dir();
        let id = COUNTER.fetch_add(1, Ordering::Relaxed);
        let path = dir.join(format!(
            "rustqc_test_{:?}_{}.gtf",
            std::thread::current().id(),
            id
        ));
        let mut f = std::fs::File::create(&path).unwrap();
        f.write_all(content.as_bytes()).unwrap();
        f.flush().unwrap();
        (path, f)
    }

    #[test]
    fn test_parse_gtf_exons_in_featurecounts_order() {
        // 15 exons on chr1 (so the merge step of Subread's sort runs, not only the
        // selection sort), tied starts, interleaved genes, a gene on two
        // chromosomes and a gene with exons on both strands. The expected order
        // is the Chr/Start/End/Strand listing of Subread featureCounts 2.1.1 run
        // on exactly this GTF.
        let rows = [
            ("chr1", 500, 600, '-', "G1", "T1"),
            ("chr1", 300, 400, '-', "G1", "T1"),
            ("chr1", 100, 200, '-', "G1", "T1"),
            ("chr1", 150, 160, '+', "G2", "T3"),
            ("chr1", 500, 650, '-', "G1", "T2"),
            ("chr1", 300, 400, '-', "G1", "T2"),
            ("chr1", 100, 250, '-', "G1", "T2"),
            ("chr2", 50, 80, '-', "G1", "T4"),
            ("chr1", 150, 170, '+', "G2", "T3"),
            ("chr1", 700, 800, '+', "G1", "T5"),
            ("chr1", 900, 950, '-', "G1", "T6"),
            ("chr1", 150, 180, '+', "G2", "T4b"),
            ("chr2", 10, 20, '-', "G1", "T4"),
            ("chr1", 150, 190, '+', "G2", "T5b"),
            ("chr1", 100, 120, '+', "G2", "T6b"),
        ];
        let content: String = rows
            .iter()
            .map(|(c, s, e, st, g, t)| {
                format!(
                    "{c}\ttest\texon\t{s}\t{e}\t.\t{st}\t.\tgene_id \"{g}\"; transcript_id \"{t}\";\n"
                )
            })
            .collect();
        let (path, _f) = write_temp_gtf(&content);
        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let _ = std::fs::remove_file(&path);

        let listing = |id: &str| -> Vec<(String, u64, u64, char)> {
            genes[id]
                .exons
                .iter()
                .map(|e| (e.chrom.clone(), e.start, e.end, e.strand))
                .collect()
        };
        let expect = |v: &[(&str, u64, u64, char)]| -> Vec<(String, u64, u64, char)> {
            v.iter()
                .map(|&(c, s, e, st)| (c.to_string(), s, e, st))
                .collect()
        };

        assert_eq!(
            listing("G1"),
            expect(&[
                ("chr1", 100, 250, '-'),
                ("chr1", 100, 200, '-'),
                ("chr1", 300, 400, '-'),
                ("chr1", 300, 400, '-'),
                ("chr1", 500, 650, '-'),
                ("chr1", 500, 600, '-'),
                ("chr1", 900, 950, '-'),
                ("chr1", 700, 800, '+'),
                ("chr2", 10, 20, '-'),
                ("chr2", 50, 80, '-'),
            ]),
            "G1 exons should follow featureCounts' (chr, strand)-grouped sorted order"
        );
        assert_eq!(
            listing("G2"),
            expect(&[
                ("chr1", 100, 120, '+'),
                ("chr1", 150, 180, '+'),
                ("chr1", 150, 190, '+'),
                ("chr1", 150, 170, '+'),
                ("chr1", 150, 160, '+'),
            ]),
            "G2 tied starts should follow Subread's unstable merge sort"
        );
        // Reordering must not change the effective length (featureCounts: 597, 62)
        assert_eq!(genes["G1"].effective_length, 597);
        assert_eq!(genes["G2"].effective_length, 62);
    }

    #[test]
    fn test_parse_gtf_transcripts_basic() {
        // T1 has CDS + start_codon + stop_codon → precise CDS range
        // T2 has no CDS features → non-coding
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t300\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t100\t250\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T2\";\n\
chr1\ttest\tCDS\t120\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t300\t380\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstart_codon\t120\t122\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstop_codon\t381\t383\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        assert_eq!(genes.len(), 1);
        let gene = &genes["G1"];

        // Gene-level: 3 exons total, spanning 100-400
        assert_eq!(gene.exons.len(), 3);
        assert_eq!(gene.start, 100);
        assert_eq!(gene.end, 400);
        assert_eq!(gene.strand, '+');

        // Should have 2 transcripts
        assert_eq!(gene.transcripts.len(), 2);

        let t1 = gene
            .transcripts
            .iter()
            .find(|t| t.transcript_id == "T1")
            .unwrap();
        assert_eq!(t1.exons, vec![(100, 200), (300, 400)]);
        assert_eq!(t1.start, 100);
        assert_eq!(t1.end, 400);
        // + strand with start_codon and stop_codon:
        // thick_start = start_codon start = 120
        // thick_end = stop_codon end = 383
        assert_eq!(t1.cds_start, Some(120));
        assert_eq!(t1.cds_end, Some(383));

        let t2 = gene
            .transcripts
            .iter()
            .find(|t| t.transcript_id == "T2")
            .unwrap();
        assert_eq!(t2.exons, vec![(100, 250)]);
        assert_eq!(t2.start, 100);
        assert_eq!(t2.end, 250);
        assert_eq!(t2.cds_start, None); // non-coding
        assert_eq!(t2.cds_end, None);
    }

    #[test]
    fn test_parse_gtf_first_exon_start() {
        // Minus-strand transcripts list exons 5' to 3', so the first exon
        // line is the highest one; gtf2bed sorts by it.
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t900\t1000\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t100\t200\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let tx = &genes["G1"].transcripts[0];
        assert_eq!(tx.exons, vec![(100, 200), (900, 1000)]);
        assert_eq!(tx.start, 100);
        assert_eq!(tx.first_exon_start, 900);
    }

    #[test]
    fn test_parse_gtf_no_transcript_id() {
        // Exons without transcript_id should be grouped under a synthetic key
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id \"G1\";\n\
chr1\ttest\texon\t300\t400\t.\t+\t.\tgene_id \"G1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let gene = &genes["G1"];
        // Should have exactly 1 transcript with synthetic ID
        assert_eq!(gene.transcripts.len(), 1);
        assert_eq!(gene.transcripts[0].transcript_id, "G1__no_tx");
        assert_eq!(gene.transcripts[0].exons, vec![(100, 200), (300, 400)]);
    }

    #[test]
    fn test_parse_gtf_cds_only_no_exon() {
        // CDS features without corresponding exons should not create transcripts
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t500\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T_orphan\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let gene = &genes["G1"];
        // T_orphan should be skipped because it has no exons
        assert_eq!(gene.transcripts.len(), 1);
        assert_eq!(gene.transcripts[0].transcript_id, "T1");
    }

    #[test]
    fn test_parse_gtf_truncated_file_reports_column_count() {
        // A GTF truncated to the first 5 of the 9 mandatory columns: the parser
        // must name the truncation rather than let the empty annotation surface
        // downstream as a bogus chromosome-name mismatch.
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\n\
chr1\ttest\texon\t300\t400\n",
        );

        let err = parse_gtf(path.to_str().unwrap(), &[]).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("No genes could be extracted"),
            "unexpected error: {msg}"
        );
        assert!(
            msg.contains("9 mandatory tab-separated GTF columns"),
            "error should name the truncation as the cause: {msg}"
        );
        assert!(
            msg.contains("--tools"),
            "error should mention --tools: {msg}"
        );
    }

    #[test]
    fn test_parse_gtf_coordinate_errors_name_the_line() {
        let ok = "chr1\ttest\texon\t1\t2\t.\t+\t.\tgene_id \"g1\";\n";
        for (bad, expected) in [
            (
                "chr1\ttest\texon\tx\t2",
                "Malformed GTF at line 3: invalid start position 'x'",
            ),
            (
                "chr1\ttest\texon\t1\t-2",
                "Malformed GTF at line 3: invalid end position '-2'",
            ),
            (
                "chr1\ttest\texon\t5\t2",
                "Malformed GTF at line 3: start (5) > end (2) for exon on chr1",
            ),
        ] {
            let (path, _f) =
                write_temp_gtf(&format!("#header\n{ok}{bad}\t.\t+\t.\tgene_id \"g2\";\n"));
            let msg = parse_gtf(path.to_str().unwrap(), &[])
                .unwrap_err()
                .to_string();
            assert_eq!(msg, expected);
        }
    }

    #[test]
    fn test_parse_gtf_rejects_coordinates_bam_cannot_address() {
        let header = "#!genome-build test\n";
        let ok =
            "chr1\ttest\texon\t1\t2147483647\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n";
        let (path, _f) = write_temp_gtf(&format!("{header}{ok}"));
        assert!(parse_gtf(path.to_str().unwrap(), &[]).is_ok());

        for (bad, span) in [
            ("chr1\ttest\texon\t0\t200", "0-200"),
            ("chr1\ttest\tCDS\t1\t2147483648", "1-2147483648"),
            ("chr1\ttest\texon\t5\t1000000000000", "5-1000000000000"),
        ] {
            let content =
                format!("{header}{ok}{bad}\t.\t+\t.\tgene_id \"g1\"; transcript_id \"t1\";\n");
            let (path, _f) = write_temp_gtf(&content);
            let msg = parse_gtf(path.to_str().unwrap(), &[])
                .unwrap_err()
                .to_string();
            assert!(
                msg.contains("line 3") && msg.contains(span),
                "unexpected error: {msg}"
            );
        }
    }

    #[test]
    fn test_parse_gtf_gff3_reports_missing_exon_features() {
        // GFF3 uses ID=/Parent= and 'gene'/'mRNA' feature types.
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\tgene\t100\t400\t.\t+\t.\tID=gene:G1\n\
chr1\ttest\tmRNA\t100\t400\t.\t+\t.\tID=transcript:T1;Parent=gene:G1\n",
        );

        let err = parse_gtf(path.to_str().unwrap(), &[]).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("no 'exon' features were found"),
            "error should name the missing exon features: {msg}"
        );
        assert!(
            msg.contains("gene") && msg.contains("mRNA"),
            "error should list the feature types present: {msg}"
        );
    }

    #[test]
    fn test_parse_gtf_exons_without_gene_id() {
        // Exon features present, but no gene_id attribute to group them by.
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\t.\t+\t.\tID=exon:E1;Parent=transcript:T1\n",
        );

        let err = parse_gtf(path.to_str().unwrap(), &[]).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("'gene_id' attribute"),
            "error should name the missing gene_id attribute: {msg}"
        );
    }

    #[test]
    fn test_parse_gtf_empty_file() {
        let (path, _f) = write_temp_gtf("# only a comment\n");

        let err = parse_gtf(path.to_str().unwrap(), &[]).unwrap_err();
        let msg = err.to_string();
        assert!(
            msg.contains("no annotation lines"),
            "error should report an empty annotation: {msg}"
        );
    }

    #[test]
    fn test_parse_gtf_line_handling() {
        // Comments, CRLF, a 10th column, repeated keys, missing transcript_id and
        // ';' without a following space must parse as `lines()` + `split('\t')` did.
        let (path, _f) = write_temp_gtf(
            "\
#!genome-build test\n\
\n\
chr1\tsrc\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\"; gene_biotype \"pc\";\r\n\
chr1\tsrc\texon\t300\t400\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\tignored\n\
chr1\tsrc\texon\t150\t160\t-\t-\t.\tgene_id \"G2\"; gene_id \"G3\"; transcript_id \"T2\"; transcript_id \"T3\";\n\
chr1\tsrc\texon\t170\t180\t.\t-\t.\tgene_id \"G2\";gene_biotype \"lnc\";\n\
chr1\tsrc\texon\t1\t2\t.\t+\t.\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &["gene_biotype".to_string()]).unwrap();
        let ids: Vec<&str> = genes.keys().map(|k| k.as_str()).collect();
        assert_eq!(ids, ["G1", "G2"]);

        let g1 = &genes["G1"];
        assert_eq!(
            g1.attributes["gene_biotype"], "pc",
            "CR must not leak into values"
        );
        assert_eq!(g1.transcripts[0].transcript_id, "T1");
        assert_eq!(g1.transcripts[0].exons, vec![(100, 200), (300, 400)]);

        let g2 = &genes["G2"];
        assert!(
            g2.attributes.is_empty(),
            "attributes come from the first exon"
        );
        let tx: Vec<(&str, bool)> = g2
            .transcripts
            .iter()
            .map(|t| (t.transcript_id.as_str(), t.has_transcript_id))
            .collect();
        assert_eq!(tx, [("T2", true), ("G2__no_tx", false)]);
    }

    #[test]
    fn test_parse_gtf_invalid_utf8_in_comment() {
        // `lines()` rejected invalid UTF-8 on any line, comments included.
        let (path, _f) = write_temp_gtf("");
        std::fs::write(
            &path,
            b"# bad \xff byte\nchr1\tsrc\texon\t1\t2\t.\t+\t.\tgene_id \"G1\";\n",
        )
        .unwrap();

        let err = parse_gtf(path.to_str().unwrap(), &[]).unwrap_err();
        assert_eq!(
            format!("{err:#}"),
            "Failed to read line 1 of GTF file: stream did not contain valid UTF-8"
        );
    }

    #[test]
    fn test_parse_gtf_multi_gene_transcripts() {
        // G1/T1: CDS but no codon features → falls back to tx_start/tx_end
        // G2/T2: non-coding (no CDS)
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t120\t180\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr2\ttest\texon\t500\t600\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\";\n\
chr2\ttest\texon\t700\t800\t.\t-\t.\tgene_id \"G2\"; transcript_id \"T2\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        assert_eq!(genes.len(), 2);

        let g1 = &genes["G1"];
        assert_eq!(g1.transcripts.len(), 1);
        // CDS features but no codon features → tx_start=100, tx_end=200
        assert_eq!(g1.transcripts[0].cds_start, Some(100));
        assert_eq!(g1.transcripts[0].cds_end, Some(200));

        let g2 = &genes["G2"];
        assert_eq!(g2.transcripts.len(), 1);
        assert_eq!(g2.transcripts[0].exons, vec![(500, 600), (700, 800)]);
        assert_eq!(g2.transcripts[0].strand, '-');
        assert_eq!(g2.transcripts[0].cds_start, None);
    }

    #[test]
    fn test_stop_codon_extends_cds_range_forward_strand() {
        // On + strand with start_codon and stop_codon:
        // thick_start = start_codon start, thick_end = stop_codon end
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t1000\t2000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t3000\t4000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t1200\t2000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t3000\t3500\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstart_codon\t1200\t1202\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstop_codon\t3501\t3503\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let t1 = &genes["G1"].transcripts[0];
        // + strand: thick_start = start_codon start = 1200
        //           thick_end = stop_codon end = 3503
        assert_eq!(t1.cds_start, Some(1200));
        assert_eq!(t1.cds_end, Some(3503));
    }

    #[test]
    fn test_stop_codon_extends_cds_range_reverse_strand() {
        // On - strand with start_codon and stop_codon (non-split):
        // Perl gtf2bed: swap then adjust → thick_start = stc_end - 2, thick_end = sc_start + 2
        // For a contiguous 3-base stop_codon [1497,1499]: 1499 - 2 = 1497
        // For a contiguous 3-base start_codon [3798,3800]: 3798 + 2 = 3800
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t1000\t2000\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t3000\t4000\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t1500\t2000\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t3000\t3800\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstart_codon\t3798\t3800\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstop_codon\t1497\t1499\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let t1 = &genes["G1"].transcripts[0];
        // - strand: thick_start = last_stc_end - 2 = 1499 - 2 = 1497
        //           thick_end   = last_sc_start + 2 = 3798 + 2 = 3800
        assert_eq!(t1.cds_start, Some(1497));
        assert_eq!(t1.cds_end, Some(3800));
    }

    #[test]
    fn test_split_stop_codon_reverse_strand() {
        // On - strand with a stop codon split across two exons:
        //   stop_codon line 1: [524, 524] (1 base, exon 2)
        //   stop_codon line 2: [101, 102] (2 bases, exon 3)
        //
        // The Perl gtf2bed script overwrites $sc{id}[1] with each stop_codon
        // line, keeping the last end seen (102). Then for - strand:
        //   thick_start = 102 - 2 = 100 (1-based)
        //
        // Using min/max would incorrectly give thick_start = min(524,101) - 1
        // which is wrong. We must match the Perl overwrite behavior.
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t400\t600\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t800\t1000\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t110\t200\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t400\t600\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t800\t900\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstart_codon\t898\t900\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstop_codon\t524\t524\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstop_codon\t101\t102\t.\t-\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let t1 = &genes["G1"].transcripts[0];
        // - strand: last stop_codon end = 102, last start_codon start = 898
        // thick_start = 102 - 2 = 100 (Perl: stc_end - 2)
        // thick_end = 898 + 2 = 900 (Perl: sc_start + 2)
        assert_eq!(t1.cds_start, Some(100));
        assert_eq!(t1.cds_end, Some(900));
    }

    #[test]
    fn test_split_start_codon_forward_strand() {
        // On + strand with a start codon split across two exons:
        //   start_codon line 1: [198, 199] (2 bases, exon 1)
        //   start_codon line 2: [401, 401] (1 base, exon 2)
        //
        // Perl keeps the last start_codon start seen (401).
        // For + strand: thick_start = last_sc_start = 401
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t100\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\texon\t400\t600\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t198\t200\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tCDS\t400\t550\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstart_codon\t198\t199\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstart_codon\t401\t401\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstop_codon\t551\t553\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let t1 = &genes["G1"].transcripts[0];
        // + strand: thick_start = last start_codon start = 401
        //           thick_end   = last stop_codon end = 553
        assert_eq!(t1.cds_start, Some(401));
        assert_eq!(t1.cds_end, Some(553));
    }

    #[test]
    fn test_stop_codon_without_cds_does_not_create_coding() {
        // stop_codon without CDS features should not make a non-coding transcript coding
        let (path, _f) = write_temp_gtf(
            "\
chr1\ttest\texon\t1000\t2000\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n\
chr1\ttest\tstop_codon\t1500\t1502\t.\t+\t.\tgene_id \"G1\"; transcript_id \"T1\";\n",
        );

        let genes = parse_gtf(path.to_str().unwrap(), &[]).unwrap();
        let t1 = &genes["G1"].transcripts[0];
        assert_eq!(t1.cds_start, None);
        assert_eq!(t1.cds_end, None);
    }
}
