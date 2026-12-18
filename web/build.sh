#!/bin/sh
# Build the browser version of RustQC into the docs site (see web/README.md).
set -eu
cd "$(dirname "$0")/.."

# Keep the target_features section wasm-bindgen reads (and names for stack traces).
CARGO_PROFILE_RELEASE_STRIP=false cargo +nightly build --release --bin rustqc \
    --target wasm64-unknown-unknown -Z build-std=panic_abort,std
out=docs/public/run
rm -rf "$out/pkg"
wasm-bindgen --target web --out-dir "$out/pkg" \
    target/wasm64-unknown-unknown/release/rustqc.wasm

# wasm-bindgen-rayon starts its workers with wasm-bindgen's default 2 MiB
# stack; alignment readers need 8 MiB, as natively (CRAM 3.1 rANS-Nx16).
helper=$(ls "$out"/pkg/snippets/wasm-bindgen-rayon-*/src/workerHelpers.no-bundler.js)
sed -i.orig 's/pkg\.default(data\.module, data\.memory)/pkg.default({ module_or_path: data.module, memory: data.memory, thread_stack_size: 8 << 20 })/' "$helper"
rm "$helper.orig"
grep -q thread_stack_size "$helper" || { echo "could not set the worker stack size in $helper" >&2; exit 1; }

echo "Built $out. Preview it with: (cd docs && npm run dev), then open /RustQC/run/"
