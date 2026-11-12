#!/bin/sh
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
g++ -static-libstdc++ -static-libgcc -O3 -std=c++17 -DNDEBUG "$base/main.cpp" -o "$base/genecaller"
