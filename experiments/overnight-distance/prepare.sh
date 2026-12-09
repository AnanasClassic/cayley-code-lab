#!/bin/bash
# Run in a clean copy of this directory on Linux x86-64.
set -euo pipefail
archive=${1:-../../docs/files/benchmarks.zip}
mkdir -p inputs vendor logs
unzip -jo "$archive" 'H/*.txt' -d inputs
unzip -p "$archive" benchmarks.json > references.json
curl -fLsS https://github.com/malb/m4ri/releases/download/20260122/m4ri-20260122.tar.gz -o vendor/m4ri.tgz
git clone https://github.com/QEC-pages/dist-m4ri.git vendor/upstream
git -C vendor/upstream archive 012e294fbf4496065e61bfdf1c48de18da28088a src LICENSE > vendor/dist.tar
python3 prep.py
