#!/bin/bash
set -eu
g++ -std=c++17 -march=x86-64-v3 -O3 -shared -fPIC lookahead.cpp -o lookahead.so
