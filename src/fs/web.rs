//! In-browser stand-in for the parts of `std::fs` RustQC uses.
//!
//! A JS `File` cannot be shared between Web Workers, but its `blob:` URL can,
//! so every thread reads inputs with synchronous ranged requests on that URL.

use std::collections::{BTreeMap, HashMap};
use std::io::{self, Read, Seek, SeekFrom, Write};
use std::path::{Component, Path, PathBuf};
use std::sync::{Arc, LazyLock, Mutex};

use web_sys::{XmlHttpRequest, XmlHttpRequestResponseType};

/// Bytes fetched per request; BGZF and line readers issue many small reads.
const READ_AHEAD: u64 = 4 << 20;

struct Input {
    url: String,
    size: u64,
}

static INPUTS: LazyLock<Mutex<HashMap<PathBuf, Arc<Input>>>> = LazyLock::new(Default::default);

// ponytail: outputs live in wasm memory, so they count against the 16 GiB cap;
// stream them to OPFS if split_bam BAMs or huge bigWigs make that matter.
static OUTPUTS: LazyLock<Mutex<BTreeMap<PathBuf, Arc<Vec<u8>>>>> = LazyLock::new(Default::default);

fn key(path: &Path) -> PathBuf {
    let mut out = PathBuf::new();
    for c in path.components() {
        match c {
            Component::CurDir => {}
            Component::ParentDir => {
                out.pop();
            }
            other => out.push(other),
        }
    }
    out
}

fn not_found(path: &Path) -> io::Error {
    io::Error::new(
        io::ErrorKind::NotFound,
        format!("{}: no such file", path.display()),
    )
}

/// Make the user's file at `url` (a `blob:` URL) readable as `path`.
pub fn register_input(path: &str, url: String, size: u64) {
    let mut inputs = INPUTS.lock().unwrap_or_else(|e| e.into_inner());
    inputs.insert(key(Path::new(path)), Arc::new(Input { url, size }));
}

/// Remove and return every file written so far, sorted by path.
pub fn take_outputs() -> Vec<(PathBuf, Arc<Vec<u8>>)> {
    std::mem::take(&mut *OUTPUTS.lock().unwrap_or_else(|e| e.into_inner()))
        .into_iter()
        .collect()
}

fn fetch_range(url: &str, start: u64, len: u64) -> io::Result<Vec<u8>> {
    let js = |e: wasm_bindgen::JsValue| io::Error::other(format!("{e:?}"));
    let xhr = XmlHttpRequest::new().map_err(js)?;
    xhr.open_with_async("GET", url, false).map_err(js)?;
    xhr.set_request_header("Range", &format!("bytes={}-{}", start, start + len - 1))
        .map_err(js)?;
    xhr.set_response_type(XmlHttpRequestResponseType::Arraybuffer);
    xhr.send().map_err(js)?;
    let body = js_sys::Uint8Array::new(&xhr.response().map_err(js)?).to_vec();
    if body.len() as u64 != len {
        return Err(io::Error::other(format!(
            "short read: wanted {len} bytes at {start}, got {} (HTTP {})",
            body.len(),
            xhr.status().unwrap_or(0)
        )));
    }
    Ok(body)
}

enum Inner {
    Input {
        src: Arc<Input>,
        pos: u64,
        buf: Vec<u8>,
        buf_start: u64,
    },
    Memory {
        data: Arc<Vec<u8>>,
        pos: u64,
    },
    Output {
        path: PathBuf,
        data: Vec<u8>,
        pos: u64,
    },
}

/// A readable input, a re-read output, or an output being written.
pub struct File(Box<Inner>);

impl std::fmt::Debug for File {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("File")
    }
}

impl File {
    /// Open a registered input, or an output written earlier in this run.
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<File> {
        let k = key(path.as_ref());
        if let Some(src) = INPUTS.lock().unwrap_or_else(|e| e.into_inner()).get(&k) {
            return Ok(File(Box::new(Inner::Input {
                src: src.clone(),
                pos: 0,
                buf: Vec::new(),
                buf_start: 0,
            })));
        }
        let outputs = OUTPUTS.lock().unwrap_or_else(|e| e.into_inner());
        let data = outputs.get(&k).ok_or_else(|| not_found(path.as_ref()))?;
        Ok(File(Box::new(Inner::Memory {
            data: data.clone(),
            pos: 0,
        })))
    }

    /// Start a new output; it becomes visible to [`take_outputs`] when dropped.
    pub fn create<P: AsRef<Path>>(path: P) -> io::Result<File> {
        Ok(File(Box::new(Inner::Output {
            path: key(path.as_ref()),
            data: Vec::new(),
            pos: 0,
        })))
    }

    fn len(&self) -> u64 {
        match &*self.0 {
            Inner::Input { src, .. } => src.size,
            Inner::Memory { data, .. } => data.len() as u64,
            Inner::Output { data, .. } => data.len() as u64,
        }
    }

    fn pos_mut(&mut self) -> &mut u64 {
        match &mut *self.0 {
            Inner::Input { pos, .. } | Inner::Memory { pos, .. } | Inner::Output { pos, .. } => pos,
        }
    }
}

impl Read for File {
    fn read(&mut self, out: &mut [u8]) -> io::Result<usize> {
        match &mut *self.0 {
            Inner::Input {
                src,
                pos,
                buf,
                buf_start,
            } => {
                if *pos >= src.size || out.is_empty() {
                    return Ok(0);
                }
                let cached = *pos >= *buf_start && *pos < *buf_start + buf.len() as u64;
                if !cached {
                    let len = (out.len() as u64).max(READ_AHEAD).min(src.size - *pos);
                    *buf = fetch_range(&src.url, *pos, len)?;
                    *buf_start = *pos;
                }
                let from = (*pos - *buf_start) as usize;
                let n = out.len().min(buf.len() - from);
                out[..n].copy_from_slice(&buf[from..from + n]);
                *pos += n as u64;
                Ok(n)
            }
            Inner::Memory { data, pos } => {
                let from = (*pos as usize).min(data.len());
                let n = out.len().min(data.len() - from);
                out[..n].copy_from_slice(&data[from..from + n]);
                *pos += n as u64;
                Ok(n)
            }
            Inner::Output { .. } => Err(io::Error::other("file opened for writing")),
        }
    }
}

impl Write for File {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        let Inner::Output { data, pos, .. } = &mut *self.0 else {
            return Err(io::Error::other("file opened for reading"));
        };
        let start = *pos as usize;
        if data.len() < start {
            data.resize(start, 0);
        }
        let overlap = bytes.len().min(data.len() - start);
        data[start..start + overlap].copy_from_slice(&bytes[..overlap]);
        data.extend_from_slice(&bytes[overlap..]);
        *pos += bytes.len() as u64;
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

impl Seek for File {
    fn seek(&mut self, to: SeekFrom) -> io::Result<u64> {
        let len = self.len() as i128;
        let pos = self.pos_mut();
        let target = match to {
            SeekFrom::Start(n) => n as i128,
            SeekFrom::End(d) => len + d as i128,
            SeekFrom::Current(d) => *pos as i128 + d as i128,
        };
        if target < 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "seek before start of file",
            ));
        }
        *pos = target as u64;
        Ok(*pos)
    }
}

impl Drop for File {
    fn drop(&mut self) {
        if let Inner::Output { path, data, .. } = &mut *self.0 {
            let data = Arc::new(std::mem::take(data));
            OUTPUTS
                .lock()
                .unwrap_or_else(|e| e.into_inner())
                .insert(std::mem::take(path), data);
        }
    }
}

/// Directories are implied by output paths.
pub fn create_dir_all<P: AsRef<Path>>(_path: P) -> io::Result<()> {
    Ok(())
}

/// Write a whole output file.
pub fn write<P: AsRef<Path>, C: AsRef<[u8]>>(path: P, contents: C) -> io::Result<()> {
    File::create(path)?.write_all(contents.as_ref())
}

/// Read a whole input or earlier output as UTF-8.
pub fn read_to_string<P: AsRef<Path>>(path: P) -> io::Result<String> {
    let mut s = String::new();
    File::open(path)?.read_to_string(&mut s)?;
    Ok(s)
}

/// Remove an output written earlier in this run.
pub fn remove_file<P: AsRef<Path>>(path: P) -> io::Result<()> {
    OUTPUTS
        .lock()
        .unwrap_or_else(|e| e.into_inner())
        .remove(&key(path.as_ref()))
        .map(drop)
        .ok_or_else(|| not_found(path.as_ref()))
}

/// Lexically normalised path; there are no links to resolve.
pub fn canonicalize<P: AsRef<Path>>(path: P) -> io::Result<PathBuf> {
    Ok(key(path.as_ref()))
}
