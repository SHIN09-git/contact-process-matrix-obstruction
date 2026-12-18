#!/bin/sh
set -eu
cd "$(dirname "$0")"
lake env lean -o Tournament.olean Tournament.lean
LEAN_PATH=. lake env lean -o Skeleton.olean Skeleton.lean
LEAN_PATH=. lake env lean RationalSkeleton.lean
