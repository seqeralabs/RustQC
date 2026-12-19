#!/bin/sh
# Build RustQC for the browser with Emscripten (see web/README.md), into
# docs/public/run/pkg/ for the docs site's Run in your browser page. The build
# is wasm64 (Memory64: Chrome/Edge 133+, Firefox 134+, Safari 27.3+) and uses
# threads, so the page must be cross-origin isolated.
#
# Needs emcc on PATH (emsdk 6.0.13, as in CI) and a nightly Rust with rust-src:
# wasm64-unknown-emscripten is Tier 3, so std is rebuilt.
set -eu
cd "$(dirname "$0")/.."
NIGHTLY=${NIGHTLY:-nightly}

# rustc passes each -Clink-arg through to emcc.
link() { for a in "$@"; do printf -- '-Clink-arg=%s ' "$a"; done; }
# simd_wasm64 lets memchr use SIMD on wasm64.
FEATURES="+bulk-memory,+mutable-globals,+simd128 -Zcrate-attr=feature(simd_wasm64) -Aunused-features"

# std is rebuilt with atomics, for threads.
RUSTFLAGS="-Ctarget-feature=+atomics,$FEATURES $(link \
    -pthread -sMEMORY64=1 -sALLOW_MEMORY_GROWTH=1 -sMAXIMUM_MEMORY=16GB \
    -sPROXY_TO_PTHREAD=1 -sEXIT_RUNTIME=1 \
    -sSTACK_SIZE=8MB -sDEFAULT_PTHREAD_STACK_SIZE=8MB \
    -sMODULARIZE=1 -sEXPORT_ES6=1 -sEXPORT_NAME=createRustqc -sINVOKE_RUN=0 \
    -sENVIRONMENT=web,worker,node -sFORCE_FILESYSTEM=1 \
    '-sEXPORTED_RUNTIME_METHODS=callMain,FS,ENV,WORKERFS,NODEFS,HEAPU8' \
    -lworkerfs.js -lnodefs.js -O3)" \
CARGO_PROFILE_RELEASE_PANIC=abort \
CC_wasm64_unknown_emscripten=emcc AR_wasm64_unknown_emscripten=emar \
    cargo "+$NIGHTLY" build --release --bin rustqc \
    --target wasm64-unknown-emscripten -Z build-std=std,panic_abort
out=docs/public/run/pkg
rm -rf "$out" && mkdir -p "$out"
cp target/wasm64-unknown-emscripten/release/rustqc.js \
    target/wasm64-unknown-emscripten/release/rustqc.wasm "$out/"
echo "Built $out. Preview it with: (cd docs && npm run dev), then open /RustQC/run/"
