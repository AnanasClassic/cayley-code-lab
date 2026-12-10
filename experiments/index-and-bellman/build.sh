#!/bin/bash
set -eu
g++ -std=c++17 -march=x86-64-v3 -O3 experiment.cpp -o experiment.new
mv experiment.new experiment
./experiment test
