# RustQC in the browser

`rustqc rna`, compiled to WebAssembly, runs on the docs site's
[Run in your browser](https://seqeralabs.github.io/RustQC/run/) page. Files are
read in place from the user's disk and never leave the machine. The page runs
the same code as the command-line tool, with all tools and all threads, and
gives the same output files. The user-facing explanation is on that page
(`docs/src/content/docs/run.mdx`); this file covers building and internals.

| File | What it is |
| --- | --- |
| `web/build.sh` | Builds the wasm bundle into `docs/public/run/pkg/` |
| Example data | The page's example lives on the `example-data` branch of [RustQC-benchmarks](https://github.com/seqeralabs/RustQC-benchmarks/tree/example-data); its README says how it was made. The page fetches it from raw.githubusercontent.com at a pinned commit. |
| `src/web.rs` | Entry point called by the page, terminal stand-ins, allocator |
| `src/fs/web.rs` | Browser `rustqc::fs`: blob-URL inputs, in-memory outputs |
| `docs/src/components/RunInBrowser.astro` | The page's UI |
| `docs/public/run/worker.js` | Web Worker that runs one analysis |
| `docs/public/run/sw.js` | Service worker that makes the page cross-origin isolated |

## Requirements

- **A browser with WebAssembly Memory64.** Chrome / Edge 133+ or Firefox 134+.
  Safari does not support it yet.
- **A cross-origin isolated page.** Threads need `SharedArrayBuffer`, which
  needs `Cross-Origin-Opener-Policy: same-origin` and
  `Cross-Origin-Embedder-Policy` headers. GitHub Pages cannot send them, so
  the page registers `sw.js`, scoped to `/run/`, which adds them to every
  response, and reloads once. Dev and preview servers need nothing extra.

Memory is capped at 16 GiB, the browser limit for Memory64. That is enough for
most single-BAM runs with every tool enabled (see the memory figures in the
[performance docs](../docs/src/content/docs/usage/performance.mdx)).

## Build

You need a nightly toolchain with `rust-src`, and the `wasm-bindgen` CLI at
the version in `Cargo.lock`:

```bash
rustup toolchain install nightly --component rust-src
cargo install wasm-bindgen-cli --version 0.2.130 --locked
```

Then build, and preview the docs site:

```bash
./web/build.sh                # writes docs/public/run/pkg/
cd docs && npm run dev        # http://localhost:4321/RustQC/run/
```

The docs deploy workflow (`.github/workflows/build_docs.yml`) runs the same
build before `astro build`.

`wasm64-unknown-unknown` is a Tier 3 target, so `std` is rebuilt with
`-Z build-std`. The flags it needs (atomics, shared memory, the 16 GiB
maximum and an 8 MiB stack) live in `.cargo/config.toml` under that target,
so native builds are not affected.

## How it works

- **Page and worker.** The page builds the `rustqc` arguments from the staged
  files and options, then starts `worker.js` for each run. The worker sets up
  a rayon pool with the requested number of threads (`wasm-bindgen-rayon`),
  then calls the binary's `run()` (`src/web.rs`). The worker is terminated
  after the run, which frees its memory.
- **Inputs.** A JS `File` cannot be shared between Web Workers, but its
  `blob:` URL can. Each input is registered by name with that URL, and
  `rustqc::fs` (`src/fs/web.rs`) reads it with synchronous ranged requests,
  4 MiB at a time, from whichever thread needs it.
- **Outputs.** Outputs are held in memory and handed to the page at the end.
  The page opens them in new tabs as `blob:` URLs, rewriting an HTML report's
  relative links (Qualimap's plot images) to point at the other outputs, and
  zips them for download.
- **Threads.** `rustqc::io::with_pool` and `run_parallel` use the global
  rayon pool instead of starting threads. noodles' BGZF helper threads are
  replaced by inline inflation.
- **Allocator.** `src/web.rs` replaces std's wasm allocator, which made
  extra threads slow the run down instead of speeding it up. std's allocator
  puts every allocation behind one spin lock, and grows memory a few pages at
  a time, and each grow of shared memory interrupts every thread. The
  replacement is dlmalloc behind a mutex that grows memory 64 MiB at a time,
  with per-thread free lists for small blocks.
- **Terminal output.** The usual terminal output (`src/ui.rs`) and log lines
  are posted to the page over a `BroadcastChannel`, which every thread can
  reach. Progress-bar messages replace the terminal's last line.

## Differences from the command-line tool

- **Speed.** A run takes about twice as long as the native binary with the
  same `--threads`. For example, 45 million reads with every tool took 52 s
  in Chrome and 29 s natively, with 8 GB and 7.4 GB peak memory.
- **PNG plots.** The pixels are the same, but the files are encoded by a
  different PNG encoder, so the bytes differ.
- **Floating point.** `exp` and `ln` come from Rust's `libm` instead of the
  system maths library. They can differ in the last bit, so the dupRadar fit
  and TIN values can differ around the 14th significant digit.
- **Config files.** The usual config file locations do not exist. Pass a
  config with `-c`.
- **Limits.** Outputs count against the 16 GiB memory cap, and the zip
  download has no ZIP64 support, so it must stay under 4 GiB.
