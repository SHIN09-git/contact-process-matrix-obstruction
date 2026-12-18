# Formal discrete projected-path equality for regular tournaments

Official Lean 4.24.0; core only. Run: sh verify.sh
Tournament.lean is the unchanged first certificate. Skeleton.lean is the extension.

Microscopic states partition labels into pending (never removed), seen-and-occupied,
and vacant. The actual operator enumerates every occupied-source/vacant-target
arc, and every removal label. Separate lemmas show that these moves preserve
the vertex enumeration and have the asserted destination counts.

one_step connects the microscopic and count operators. count_path_weights proves
the identity for arbitrary finite lists of count observables along the discrete
path, not only endpoint observations. Taking indicators selects count cylinders.
The two concrete seven-vertex graphs have equal discrete path weights and equal
rational normalized weights under the common holding rate.

The implemented micro operator is scaled by U to keep arithmetic integer; the
common removal clock r is an integer in this extension. Theorems fine_positive,
fine_row_mass and common_bound establish nonnegativity with nonnegative arcs and
clock, total row mass U, and the common sufficient bound U=n*n+r*n+1 on regular
tournament inputs. Normalization uses the common U power once per step.
No Poisson randomization, continuous-time semigroup, or CTMC law is formalized.
