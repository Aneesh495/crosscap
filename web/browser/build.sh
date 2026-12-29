#!/bin/sh
set -eu
cd "$(dirname "$0")"
test -f Cargo.lock
cargo build --locked --release --target wasm32-unknown-unknown
rm -rf site
mkdir -p site/dist/pkg
cp ../styles.css site/
cp ../dist/main.js site/dist/
cp worker.js site/dist/browser-worker.js
wasm-bindgen --target web --out-dir site/dist/pkg target/wasm32-unknown-unknown/release/crosscap_browser.wasm
python3 - <<'PY'
from pathlib import Path
html=Path('../index.html').read_text().replace('<html lang="en">','<html lang="en" data-mode="browser">').replace('href="/styles.css"','href="./styles.css"').replace('src="/dist/main.js"','src="./dist/main.js"')
assert 'data-mode="browser"' in html
Path('site/index.html').write_text(html)
Path('site/.nojekyll').touch()
PY
