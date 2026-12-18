# RustQC in the browser

`rustqc rna`, compiled to WebAssembly with Emscripten, runs in two places:

- the docs site's [Run in your browser](https://seqeralabs.github.io/RustQC/run/)
  page, with threads;
- [biowasm](https://github.com/biowasm/biowasm) and so
  [sandbox.bio](https://sandbox.bio), on one thread, loaded with Aioli.

Both are the same Rust code built for `wasm64-unknown-emscripten`; only the link
flags differ. Files are read in place from the user's disk and never leave the
machine. The page runs every tool and gives the same output files as the
command-line tool. The user-facing explanation is on that page
(`docs/src/content/docs/run.mdx`); this file covers building and internals.

| File | What it is |
| --- | --- |
| `web/build.sh` | Builds both versions: `threaded` into `docs/public/run/pkg/`, `single` into `web/biowasm/build/` |
| Example data | The page's example lives on the `example-data` branch of [RustQC-benchmarks](https://github.com/seqeralabs/RustQC-benchmarks/tree/example-data); its README says how it was made. The page fetches it from raw.githubusercontent.com at a pinned commit. |
| `src/web.rs` | The progress bar's status line on the page, the threaded build's allocator |
| `docs/src/components/RunInBrowser.astro` | The page's UI |
| `docs/public/run/worker.js` | Web Worker that runs one analysis |
| `docs/public/run/sw.js` | Service worker that makes the page cross-origin isolated |

## The two builds

| | `threaded` | `single` |
| --- | --- | --- |
| For | Run in your browser page | biowasm / Aioli, sandbox.bio |
| Threads | Yes (`-pthread`, `PROXY_TO_PTHREAD`) | No |
| Page needs | Cross-origin isolation | Nothing |
| Module | ES module, `createRustqc()` | Classic script, global `Module` (biowasm's flags) |
| Output | `docs/public/run/pkg/` | `web/biowasm/build/` |

Both are wasm64, because on wasm32 plotters only draws text through the
browser DOM, which a worker does not have. Both need a browser with
WebAssembly Memory64 (Chrome / Edge 133+, Firefox 134+, Safari 27.3+). Memory
is capped at 16 GiB, the Memory64 limit in browsers.

The threaded build needs `SharedArrayBuffer`, so a cross-origin isolated page
(`Cross-Origin-Opener-Policy: same-origin` and
`Cross-Origin-Embedder-Policy` headers). GitHub Pages cannot send them, so the
page registers `sw.js`, scoped to `/run/`, which adds them to every response,
and reloads once. Dev and preview servers need nothing extra.

## Build

You need a nightly toolchain with `rust-src`, and Emscripten on `PATH`. CI
uses 6.0.13, the version biowasm builds with:

```bash
rustup toolchain install nightly --component rust-src
git clone --depth 1 --branch 6.0.13 https://github.com/emscripten-core/emsdk
./emsdk/emsdk install 6.0.13 && ./emsdk/emsdk activate 6.0.13
source ./emsdk/emsdk_env.sh
```

Then build, and preview the docs site:

```bash
./web/build.sh                # both; or ./web/build.sh threaded / single
cd docs && npm run dev        # http://localhost:4321/RustQC/run/
```

The docs deploy workflow (`.github/workflows/build_docs.yml`) runs
`./web/build.sh threaded` before `astro build`; CI builds both.

`wasm64-unknown-emscripten` is a Tier 3 target, so `std` is rebuilt with
`-Z build-std`. All flags are in `web/build.sh`, so native builds are not
affected. Both builds also run under Node, which is handy for testing:
mount a directory with `NODEFS` and call `callMain`.

## How it works

- **Files.** Emscripten provides `std::fs`, so RustQC's file code is the same
  as on the command line. The page's worker mounts the chosen files read-only
  with `WORKERFS` at `/input`, links them into `/work`, and runs there. Outputs
  are written to `/work` in memory. Aioli does the same with its own mount
  under `/shared/data`.
- **Reading.** `WORKERFS` reads a `File` with one `FileReaderSync` call per
  `read()`, which is slow for a large BAM read in small pieces. `worker.js`
  wraps it with a 4 MiB read-ahead per open file.
- **Page and worker.** The page builds the `rustqc` arguments from the staged
  files and options, then starts `worker.js` for each run. The worker calls
  `callMain` and waits for the program to exit. Then it posts every file under
  `/work` to the page, which opens them in new tabs as `blob:` URLs (rewriting
  an HTML report's relative links to point at the other outputs) and zips them
  for download. The worker is terminated after the run, which frees its memory.
- **Threads.** In the threaded build, Rust threads are Emscripten pthreads
  (Web Workers sharing the memory), so rayon and `std::thread` work as usual,
  and `main` runs on a pthread so the worker's own thread can serve the file
  system. The single build has no threads: `rustqc::io::with_pool` and
  `run_parallel` run their work in turn, and noodles inflates BGZF blocks
  inline.
- **Allocator.** Emscripten's malloc takes one lock for every call, and with
  several threads the run spends most of its time waiting for it. The threaded
  build puts per-thread free lists for small blocks in front of it
  (`src/web.rs`).
- **Terminal output.** stdout and stderr lines go to the page, coloured
  because the worker sets `CLICOLOR_FORCE`. The progress bar draws to a
  status line instead of a terminal: when the worker sets `RUSTQC_PROGRESS`,
  each redraw is sent as one line with a private escape prefix, and replaces
  the page's last line.

## Differences from the command-line tool

- **Speed.** A run takes about twice as long as the native binary with the
  same `--threads`. On a 201-million-read BAM under Node, `preseq` alone took
  49 s (native 25 s), and every tool took 228 s (native 125 s). The single
  build is much slower again, because it uses one thread.
- **Memory.** Every tool with 8 threads on that BAM needed 13 GB of the
  16 GiB cap; the page's default tools needed 7.6 GB. For very large BAMs,
  use fewer threads or leave the heaviest tools (`read_duplication`,
  `bigwig`, `tin`) off. `read_duplication` splits its two large hash maps
  into 256 in WebAssembly, so that tables freed as they grow can be reused
  (`ShardedCounts`).
- **Floating point.** `exp` and `ln` come from Emscripten's libc instead of the
  system maths library. They can differ in the last bit, so the dupRadar fit
  and TIN values can differ around the 14th significant digit.
- **Config files.** The usual config file locations do not exist. Pass a
  config with `-c`.
- **Limits.** Outputs count against the 16 GiB memory cap, and the zip
  download has no ZIP64 support, so it must stay under 4 GiB.
