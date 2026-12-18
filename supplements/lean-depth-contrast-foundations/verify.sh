#!/bin/sh
set -eu
cd "$(dirname "$0")"
lake env lean -o Tournament.olean Tournament.lean
LEAN_PATH=. lake env lean CutZero.lean
lake env lean Contrast.lean
