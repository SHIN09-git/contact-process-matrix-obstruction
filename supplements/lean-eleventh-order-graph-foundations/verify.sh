#!/bin/sh
set -eu
cd "$(dirname "$0")"
python3 -B verify-source.py
lake env lean Zeta.lean
lake env lean OrderEleven.lean
