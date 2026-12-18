# Rational common-clock skeleton and finite step mixtures

This extension builds on the published finite tournament count-path proof:
Tournament.lean and Skeleton.lean are verbatim copies. Run sh verify.sh
under official Lean 4.24.0, with no external library.

For any positive rational clock N/D, multiply the entire physical generator
and the uniformization bound by D: the integer activation rate becomes D,
the integer removal rate becomes N, and the integer holding numerator is
U-D*A-N*s. The physical uniformization bound is U/D, so the normalized
activation, removal and holding probabilities remain exactly those of the
physical model with unit activation and clock N/D. Both conclusions are
separate from positivity: fine-row mass U, a common sufficient positive U,
and nonnegativity for genuine rate inputs are all kernel-checked.

The microscopic activation and recovery moves come from the published
label-preserving skeleton. The new one-step intertwining gives arbitrary
finite count-cylinder probabilities, and model-independent finite signed
rational sums of count observables. Nonnegative rational weights with
total one are in particular finite mixtures. The random-step corollary
uses an arbitrary finite list of integer step counts and their common
rational weights, including repeated counts or zero weights. No infinite
mixture, Poisson limit, continuous-time process or first-removal continuous
law has been formalized in this extension.
