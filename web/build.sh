#!/bin/sh
# Build RustQC for the browser with Emscripten (see web/README.md). Both builds
# are wasm64 (Memory64: Chrome/Edge 133+, Firefox 134+, Safari 27.3+) and run
# the same code; they differ only in threads.
#
#   ./web/build.sh threaded   threads (needs a cross-origin isolated page), for
#                             the docs site's Run in your browser page (docs/public/run/pkg/)
#   ./web/build.sh single     one thread, no isolation needed, biowasm's link
#                             flags: for biowasm/Aioli and sandbox.bio (web/biowasm/build/)
#   ./web/build.sh            both
#
# Needs emcc on PATH (emsdk; biowasm uses Emscripten 6.0.13) and a nightly Rust
# with rust-src: wasm64-unknown-emscripten is Tier 3, so std is rebuilt.
set -eu
cd "$(dirname "$0")/.."
which=${1:-all}
NIGHTLY=${NIGHTLY:-nightly}

# rustc passes each -Clink-arg through to emcc.
link() { for a in "$@"; do printf -- '-Clink-arg=%s ' "$a"; done; }
# simd_wasm64 lets memchr use SIMD on wasm64.
FEATURES="+bulk-memory,+mutable-globals,+simd128 -Zcrate-attr=feature(simd_wasm64) -Aunused-features"

if [ "$which" = all ] || [ "$which" = threaded ]; then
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
fi

if [ "$which" = all ] || [ "$which" = single ]; then
    # biowasm's EM_FLAGS (bin/shared.sh), plus: MEMORY64 and its 16 GiB maximum,
    # node in ENVIRONMENT and NODEFS so the same file also runs under Node, and
    # an 8 MiB stack (biowasm's is 5 MiB) since CRAM 3.1 decoding runs on it.
    RUSTFLAGS="-Ctarget-feature=$FEATURES $(link \
        -sMEMORY64=1 -sMAXIMUM_MEMORY=16GB \
        -sUSE_ZLIB=1 -sINVOKE_RUN=0 -sFORCE_FILESYSTEM=1 \
        '-sEXPORTED_RUNTIME_METHODS=["callMain","FS","PROXYFS","WORKERFS","NODEFS"]' \
        -sMODULARIZE=1 -sENVIRONMENT=web,worker,node -sALLOW_MEMORY_GROWTH=1 \
        -sSTACK_SIZE=8MB -lworkerfs.js -lproxyfs.js -lnodefs.js -O3)" \
    CARGO_PROFILE_RELEASE_PANIC=abort CARGO_TARGET_DIR=target/single \
    CC_wasm64_unknown_emscripten=emcc AR_wasm64_unknown_emscripten=emar \
        cargo "+$NIGHTLY" build --release --bin rustqc \
        --target wasm64-unknown-emscripten -Z build-std=std,panic_abort
    out=web/biowasm/build
    rm -rf "$out" && mkdir -p "$out"
    cp target/single/wasm64-unknown-emscripten/release/rustqc.js \
        target/single/wasm64-unknown-emscripten/release/rustqc.wasm "$out/"
    echo "Built $out (load it with Aioli: urlPrefix pointing at this folder)."
fi
