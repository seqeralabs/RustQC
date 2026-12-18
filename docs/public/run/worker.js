// One run per worker: the page terminates it afterwards, which frees the
// module's memory and its threads.
//
// rustqc is an Emscripten program (web/build.sh). The user's files are
// mounted read-only with WORKERFS, which reads them in place, and linked into
// the working directory; outputs are written to Emscripten's in-memory
// filesystem, which lives in JS memory rather than in the 16 GiB wasm heap.
import createRustqc from './pkg/rustqc.js';

// src/web.rs marks progress lines with this when RUSTQC_PROGRESS is set.
const PROGRESS = '\x1b]rustqc;progress;';

/**
 * Every regular file under `dir`, as [relative path, bytes] pairs sorted by path.
 * The bytes are views of the in-memory filesystem's own arrays rather than
 * copies (FS.readFile copies): after a large run the wasm heap is close to
 * 16 GiB, and another copy of every output can crash the tab. `node.contents`
 * is an Emscripten internal: see the version pin in .github/workflows/ci.yml.
 */
function collect(FS, dir, prefix, skip, out) {
  for (const name of FS.readdir(dir).sort()) {
    if (name === '.' || name === '..' || (!prefix && skip.has(name))) continue;
    const path = `${dir}/${name}`;
    const rel = prefix ? `${prefix}/${name}` : name;
    const mode = FS.lstat(path).mode;
    if (FS.isDir(mode)) collect(FS, path, rel, skip, out);
    else if (FS.isFile(mode)) {
      const { contents, usedBytes } = FS.lookupPath(path).node;
      out.push([rel, contents ? contents.subarray(0, usedBytes) : new Uint8Array(0)]);
    }
  }
  return out;
}

// WORKERFS reads the File once per read() call, and BAM and GTF readers make
// many small reads, so a 12 GB BAM meant over a million blocking reads. Read
// 4 MiB ahead per open file instead. This replaces an Emscripten internal
// (WORKERFS.stream_ops.read): see the version pin in .github/workflows/ci.yml.
const READ_AHEAD = 4 << 20;

function readAhead(WORKERFS) {
  const ops = WORKERFS.stream_ops;
  const read = ops.read;
  ops.read = (stream, buffer, offset, length, position) => {
    const size = stream.node.size;
    if (position >= size) return 0;
    if (length >= READ_AHEAD) return read(stream, buffer, offset, length, position);
    let c = stream.readAhead;
    if (!c || position < c.start || position + length > c.start + c.bytes.length) {
      const end = Math.min(size, position + READ_AHEAD);
      const ab = new FileReaderSync().readAsArrayBuffer(stream.node.contents.slice(position, end));
      c = stream.readAhead = { start: position, bytes: new Uint8Array(ab) };
    }
    const from = position - c.start;
    const n = Math.min(length, c.bytes.length - from);
    buffer.set(c.bytes.subarray(from, from + n), offset);
    return n;
  };
}

self.onmessage = async ({ data: { files, args, channel } }) => {
  const bc = new BroadcastChannel(channel);
  const line = (text) => {
    if (text.startsWith(PROGRESS)) {
      bc.postMessage(['progress', text.slice(PROGRESS.length).replace(/\x07$/, '')]);
    } else {
      bc.postMessage([/^(Error|error):/.test(text) ? 'error' : 'out', text]);
    }
  };
  try {
    let exited;
    const done = new Promise((resolve) => { exited = resolve; });
    const mod = await createRustqc({
      print: line,
      printErr: line,
      onExit: (code) => exited({ code }),
      onAbort: (what) => exited({ code: 1, error: `RustQC crashed: ${what}` }),
      // RUSTQC_PROGRESS: send the progress bar to the status line (src/web.rs).
      // CLICOLOR_FORCE: colours, which the page turns from ANSI codes into CSS.
      preRun: [(m) => { m.ENV.RUSTQC_PROGRESS = '1'; m.ENV.CLICOLOR_FORCE = '1'; }],
    });
    const { FS } = mod;
    readAhead(mod.WORKERFS);
    FS.mkdir('/input');
    FS.mount(mod.WORKERFS, { files }, '/input');
    FS.mkdir('/work');
    for (const f of files) FS.symlink(`/input/${f.name}`, `/work/${f.name}`);
    FS.chdir('/work');
    mod.callMain(args);
    const { code, error } = await done;
    const outputs = collect(FS, '/work', '', new Set(files.map((f) => f.name)), []);
    // Wasm memory only grows, so its final size is the run's peak.
    const peakBytes = mod.HEAPU8.buffer.byteLength;
    const buffers = new Set(outputs.map(([, bytes]) => bytes.buffer));
    self.postMessage({ code, error, outputs, peakBytes }, [...buffers]);
  } catch (e) {
    self.postMessage({ code: 1, outputs: [], error: String((e && e.stack) || e) });
  }
};
