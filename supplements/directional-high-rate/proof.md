# The first bias-sensitive coefficient in the abstract nearest-neighbor line

Let the +1 arrow rate be \(p\beta\), the −1 rate \((1-p)\beta\),
with p∈[0,1], β>0, and recovery rate one. Set \(t=1/\beta\) and
\(\eta=p-1/2\). For finite A put \(u_A=t^{-|A|}g(A)\), with g
the true extinction probability. From an occupied interval
of length n denote the corresponding normalized value by \(u_n(t,p)\).
The directional graphical dual reverses p to 1−p, but a
consecutive interval is reflected to a consecutive interval;
thus the upper vacancy probabilities are the same as \(g([1,n])\).
The normalization matches the symmetric convention when β=2λ.

The first-step recurrence has left side \((R+|A|t)u_A\):
each occupied run contributes total effective rate β even
with an adjacent run one vacancy away. The normalized death
sum is unchanged. The birth sum is t times the directed
weighted sum over edges from A to its complement, a +1 edge
having weight p and −1 weight 1−p. The quantitative
[Liggett–Steif stochastic domination bound, Theorem 2.1](https://arxiv.org/pdf/math/0504530#page=9)
for β≥4 is uniform in p, so \(u_A\le4^{|A|}\).
The same first-step/cardinality induction or the
[finite-birth-count argument](../linked-run-expansion/proof.md)
therefore justifies fixed-shape expansions here. The zero-marker
factorization remains valid for directed nearest-neighbor clocks
and gives identical eligibility of the connected run profiles
through any fixed order.

## 1. The first-order antisymmetric pair

The leading coefficient is \(C(A)=\prod C_\ell\) over occupied
runs: the birth weights do not enter at this order. In the
first-correction argument, an isolated run of length a has
two extension weights summing to one, so its direct source
\(C_{a+1}/C_a-a\) is unchanged. For a unit gap between lengths
a,b, the baseline extension weights to replace are p for the
left run and 1−p for the right, whereas the merged event has
weight one. Hence the first-order pair excess over the
symmetric source (before weighting by \(C_aC_b\)) is
\(\eta(C_{b+1}/C_b-C_{a+1}/C_a)\).
The first-order pair recurrence is otherwise unchanged.
Writing \(C(x)=\sum C_nx^n,\ A_0(x)=C(x)-1,\ D(x)=C(x)^2\),
the raw connected gap-one pair has bivariate series
\(B_1(x,y)+\eta K(x,y)\), with antisymmetric
\[
K(x,y)=
\frac{A_0(x)[D(y)-1]-[D(x)-1]A_0(y)}
     {2-xC(x)-yC(y)} .
\]
Its diagonal is zero. In the raw connected-singleton first
correction, the first-order pairs of split runs enter through
that diagonal, so the singleton correction is unchanged.
Equivalently, the contiguous first coefficient is affine
in p and reflection makes it even in η.

For \(x\) now the common length variable, the antisymmetric
part of the pair series with the **left length fixed to one**
is \(\eta K_e(x)\), where
\[
K_e(x)=x\,\frac{[D(x)-1]-2A_0(x)}{2-xC(x)}
      =x\,\frac{A_0(x)^2}{2-xC(x)} .
\]
The right slice has the opposite sign. In an unconstrained
profile sum all first-order terms are therefore independent
of p, but the length-one slices at the ends of a unit gap
retain this antisymmetric contribution (and one factor
\(A_0\) for each other run). The merged-run length derivative
has opposite antisymmetric signs at the two pair positions
by reflection.

## 2. The exact quadratic second-order effect

Use the four second-order profiles and the same diagonal
matrix from
[the symmetric second-coefficient calculation](../catalan-second-correction/proof.md).
The death profile transformations and the \(-|A|f_1\) term
are unchanged, since the unconstrained diagonal \(f_1\)
does not depend on p. Only the aggregated birth source changes.
In the two exterior extension terms, extending the first
run has weight 1−p and extending the last has weight p.
Each extension subtracts the corresponding output slice of
length one. For a reflection-symmetric input with a unit
outer gap, the two slices have antisymmetric parts
\(+\eta K_e\) and \(-\eta K_e\), times \(A_0\) per other run;
the subtraction therefore contributes an additional
\(+2\eta^2 K_e\) times the same factors.
For a sole gap of length two, extending the left/right run
into the gap has weights p and 1−p instead, giving
\(-2\eta^2 K_e\) in the newly created unit-gap profile.
A unit-gap merge always has weight one; in the \((1,1)\)
profile its left and right length weights sum symmetrically
on the output pair and their odd parts cancel. Interface
terms absent from these cases have no bias contribution.

It follows, including the factor \(x^{-1}\) that converts
output length to input length, that the source vector in order
\((),(1),(2),(1,1)\) changes by
\[
\eta^2(0,\ 2K_e/x,\ -2K_e/x,\ 2K_e A_0/x).
\]
The unchanged four-profile matrix is invertible.
The replay substitutes the exact rational correction vector
in these four equations. For the singleton its correction
divided by \(\eta^2\) is
\[
\Delta(x)=\frac{(1-s)^3(5s+1)}
                 {2s(s+1)^2(s+2)(s+3)},\qquad s=\sqrt{1-4x}.
\]
Therefore for every fixed n and p,
\[
u_n(t,p)=C_n+t\,[t]u_n(t,1/2)
          +t^2\big([t^2]u_n(t,1/2)+\eta^2[x^n]\Delta(x)\big)
          +O_n(t^3).
\]
The expansion is uniform in p at fixed n because all birth
weights are in [0,1] and the path-remainder bounds use the
total rate only. The proof does not need a uniform derivative
of the remainder with respect to p.

The coefficient of \(\Delta\) is zero for n<3 and strictly
positive for each n≥3. Indeed \(1-s\) starts in degree one
and has positive subsequent coefficients, \((5s+1)/s=5+1/s\)
has nonnegative coefficients, and each \(1/(s+j)\), j>0,
is a positive geometric series in \(1-s\) with no degree gap.
Thus any two fixed p with differing |\eta| give a strict
order at sufficiently small t for fixed n≥3: the greater
|\eta| gives greater extinction probability. Nothing is
asserted here for rates outside that regime, for n growing
with t, for a critical threshold, or for supremums over varying
p-pairs whose difference shrinks with t.

## 3. Uniform bias does not change the refill–split comparison

The explicit
[death-only and Bessel comparison](../death-only-bessel/proof.md)
works with the present t, because the full effective outbound
rate of each run is β for all p. The same is true for the
[refill–split construction](../refill-splitting/proof.md):
an interior newly vacant point has two incoming arrows
whose total is β, among two surviving runs of total rate
2β. At an endpoint the remaining single run has rate β;
the two respective refill probabilities have numerators
p and 1−p and the same denominator \(1+(n-1)t\).
Their sum is exactly the same as in the symmetric
calculation. Its total recurrence, and consequently its
lower comparison on the actual interval exponent, are
independent of p. Zero-rate arrows at p=0 or 1 do not
compromise disjointness or independence of the child trials.
The upper comparison \(r(t,p)\le4t\) for β≥4 is likewise
uniform by the cited product domination. Thus the earlier
upper limsup bound for \((1-r(t,p)/(4t))/t^{2/3}\) holds
uniformly in p, even when p varies with t; it is not
the asymptotic constant or a claim comparing the limiting
exponent between two particular biases. There is no
physical propagation or outside peer-review claim.
