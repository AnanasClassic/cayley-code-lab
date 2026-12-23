#!/bin/sh
set -eu
cd "$(dirname "$0")"
if [ -z "${DEJAVU:-}" ] && [ -d "$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/libreoffice-headless" ]; then
    export DEJAVU="$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/native/libreoffice-headless/libreoffice/LibreOfficeDev.app/Contents/Resources/fonts/truetype"
fi
"${PYTHON:-python3}" -B build.py
pdftoppm -scale-to 1050 -png output/pdf/linear-theory-review.pdf tmp/pdfs/page
