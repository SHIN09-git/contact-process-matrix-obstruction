#!/bin/sh
# Usage: sh verify.sh
# Or: MATHLIB_DIR=/path/to/prepared/mathlib4 sh verify.sh
set -eu
cd "$(dirname "$0")"
here=$(pwd)
up="$here/../lean-tournament-rational-skeleton"
mathlib=${MATHLIB_DIR:-"$here/.mathlib"}
rev=f897ebcf72cd16f89ab4577d0c826cd14afaafc7
modules='Trajectories Rows RealClock TimeChange Grid Truncation Support Removal Survival PoissonMix FirstLaw Vacancy Seven'
lean --version | grep -F 'version 4.24.0,'
if [ -z "${MATHLIB_DIR:-}" ] && [ ! -d "$mathlib" ]; then
    git clone --depth 1 --branch v4.24.0 https://github.com/leanprover-community/mathlib4.git "$mathlib"
fi
test "$(git -C "$mathlib" rev-parse HEAD)" = "$rev" || { echo "Expected Mathlib $rev" >&2; exit 1; }
if [ -z "${MATHLIB_DIR:-}" ]; then
    (cd "$mathlib" && lake exe cache get \
      Mathlib/Probability/Distributions/Poisson.lean \
      Mathlib/Probability/Process/FiniteDimensionalLaws.lean \
      Mathlib/Probability/Kernel/IonescuTulcea/Traj.lean \
      Mathlib/Tactic/Linarith.lean Mathlib/Tactic/FieldSimp.lean \
      Mathlib/Analysis/SpecificLimits/Normed.lean) >&2
fi
mathpath=$(cd "$mathlib" && lake env printenv LEAN_PATH)
echo "mathlib $rev"
tmp=$(mktemp -d "$here/.check.XXXXXXXX")
trap 'rm -rf "$tmp"' EXIT
cp "$up/Tournament.lean" "$up/Skeleton.lean" "$up/RationalSkeleton.lean" "$tmp/"
for name in $modules; do cp "$name.lean" "$tmp/"; done
cd "$tmp"
sha256sum -c "$here/upstream.sha256"
export LEAN_PATH="$tmp"
# Compile the unmodified upstream files first, with Lean core only.
for name in Tournament Skeleton RationalSkeleton; do
    echo "Checking $name"
    lean -o "$name.olean" "$name.lean"
done
export LEAN_PATH="$tmp:$mathpath"
for name in $modules; do
    echo "Checking $name"
    if ! lean -o "$name.olean" "$name.lean" > "$name.out" 2>&1; then
        cat "$name.out"
        exit 1
    fi
    cat "$name.out"
    if grep -Eq 'sorryAx|warning:|error:' "$name.out"; then exit 1; fi
    grep -q "^'ClockLift\." "$name.out"
done
grep -q "^'ClockLift.seven_poisson' depends on axioms: \[propext, Classical.choice, Quot.sound\]" Seven.out
echo "OK: all 13 extension modules and 3 upstream modules checked."
