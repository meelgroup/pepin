#!/bin/bash
set -euxo pipefail
cd "$(dirname "$(readlink -f "$0")")"

npm ci
npm run build
rsync -vaP pepin.js pepin.wasm index.html visualize.html style.css js msoos.org:/var/www/msoos.org/pepin/
