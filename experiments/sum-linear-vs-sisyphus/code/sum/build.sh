#!/bin/sh
set -eu
cd "$(dirname "$0")"
mkdir -p build
case "$(uname -m)" in
    arm64|aarch64) default=-mcpu=native ;;
    *) default=-march=native ;;
esac
sed '/^int main(/,$d' sum8192.cpp > build/sum_core.hpp
for name in sum8192 sum check bench; do
    [ -f "$name.cpp" ] || continue
    "${CXX:-c++}" -std=c++17 -O3 "${ARCH:-$default}" -Ibuild "$name.cpp" -o "build/$name"
done
