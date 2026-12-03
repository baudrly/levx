#!/usr/bin/env bash
# Builds the WebAssembly module into web/pkg.
# Requires the wasm32-unknown-unknown target and a wasm-bindgen CLI matching the
# wasm-bindgen version in Cargo.lock; wasm-opt is used when available.
# Extra cargo arguments can be passed through LEVX_CARGO_ARGS.
set -euo pipefail
cd "$(dirname "$0")/.."

# shellcheck disable=SC2086
RUSTFLAGS="-C target-feature=+simd128 ${RUSTFLAGS:-}" \
    cargo build --release -p levx-wasm --target wasm32-unknown-unknown ${LEVX_CARGO_ARGS:-}
wasm-bindgen --target web --no-typescript --out-dir web/pkg \
    target/wasm32-unknown-unknown/release/levx_wasm.wasm
if command -v wasm-opt >/dev/null; then
    wasm-opt -O3 --enable-simd --enable-bulk-memory --enable-bulk-memory-opt --enable-sign-ext \
        --enable-mutable-globals --enable-nontrapping-float-to-int --enable-reference-types --enable-multivalue \
        -o web/pkg/levx_wasm_bg.wasm web/pkg/levx_wasm_bg.wasm
fi
ls -l web/pkg
