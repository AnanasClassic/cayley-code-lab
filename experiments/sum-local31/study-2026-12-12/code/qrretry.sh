#!/usr/bin/env bash
# Continue an interrupted offline build using the faster upstream iteration profile.
set -euo pipefail
date -u
hostname
base=$PWD
cd qrbuild
export PATH="$PWD/compiler/bin:$PATH"
export CARGO_HOME="$PWD/cargo"
export CARGO_TARGET_DIR="$PWD/target"
export RUSTFLAGS="-C target-cpu=x86-64-v3"
rustc -Vv
cargo -V
cd qedist/rust
cargo build --offline --locked --profile iter-fast -j 8 -p qedist-cli
cd "$base"
cp qrbuild/target/iter-fast/qedist-cli build/qedist-cli
sha256sum build/qedist-cli
build/qedist-cli --version
build/qedist-cli certify exact-data/K48.json --sector z --threads 1 --cutoff 22 --protocol w30-auto --json
date -u
