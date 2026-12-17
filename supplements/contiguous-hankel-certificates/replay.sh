#!/bin/sh
set -eu
p=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT HUP INT TERM
cd "$tmp"
"${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra "$p/enclosure.cc" -o enclosure
"${CXX:-g++}" -std=c++17 -O3 -Wall -Wextra "$p/span.cc" -o span
python3 -B "$p/reference.py"
python3 -B "$p/bench.py"
