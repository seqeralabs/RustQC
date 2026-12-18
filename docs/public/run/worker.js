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

/** Every regular file under `dir`, as [relative path, bytes] pairs sorted by path. */
function collect(FS, dir, prefix, skip, out) {
  for (const name of FS.readdir(dir).sort()) {
    if (name === '.' || name === '..' || (!prefix && skip.has(name))) continue;
    const path = `${dir}/${name}`;
    const rel = prefix ? `${prefix}/${name}` : name;
    const mode = FS.lstat(path).mode;
    if (FS.isDir(mode)) collect(FS, path, rel, skip, out);
    else if (FS.isFile(mode)) out.push([rel, FS.readFile(path)]);
  }
  return out;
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
      preRun: [(m) => { m.ENV.RUSTQC_PROGRESS = '1'; }],
    });
    const { FS } = mod;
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
    self.postMessage({ code, error, outputs, peakBytes }, outputs.map(([, bytes]) => bytes.buffer));
  } catch (e) {
    self.postMessage({ code: 1, outputs: [], error: String((e && e.stack) || e) });
  }
};
