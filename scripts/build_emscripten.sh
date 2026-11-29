#!/usr/bin/env bash
# Builds pepin for wasm in its own build-wasm/ (the native build/ stays) and
# installs it into $EMINSTALL. Run from anywhere.
set -euo pipefail
source ~/emscripten.sh
REPO="$(cd "$(dirname "$(readlink -f "$0")")/.." && pwd)"
mkdir -p "$REPO/build-wasm"
cd "$REPO/build-wasm"
emcmake cmake -DCMAKE_BUILD_TYPE=Release -DBUILD_SHARED_LIBS=OFF \
    -DCMAKE_INSTALL_PREFIX="${EMINSTALL}" -DENABLE_TESTING=OFF \
    "$REPO"
emmake make -j"$(nproc)"
emmake make install
cp pepin.wasm "$REPO/html"
cp "${EMINSTALL}/bin/pepin.js" "$REPO/html"
