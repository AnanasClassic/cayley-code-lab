#!/usr/bin/env bash
# Optional reproduction of the independent reference solver in a private prefix.
set -euo pipefail
date -u
hostname
base=$PWD
cd qrtool
sha256sum -c *.xz.sha256
mkdir -p ../qrbuild ../qrbuild/compiler
prefix="$base/qrbuild/compiler"
for unit in rustc rust-std cargo; do
  name="$unit-1.91.1-x86_64-unknown-linux-gnu"
  tar -xJf "$name.tar.xz" -C ../qrbuild
  (cd "../qrbuild/$name" && ./install.sh --prefix="$prefix" --disable-ldconfig)
done
cd ../qrbuild
tar -xzf ../qrtool/code.tgz
export PATH="$prefix/bin:$PATH"
export CARGO_HOME="$PWD/cargo"
export CARGO_TARGET_DIR="$PWD/target"
export RUSTFLAGS="-C target-cpu=x86-64-v3"
rustc -Vv
cargo -V
cd qedist/rust
cargo build --offline --locked --release -j 8 -p qedist-cli
cd "$base"
cp qrbuild/target/release/qedist-cli build/qedist-cli
sha256sum build/qedist-cli
build/qedist-cli --version
build/qedist-cli certify exact-data/K48.json --sector z --threads 1 --cutoff 22 --protocol w30-auto --json
date -u
