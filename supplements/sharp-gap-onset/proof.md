# Sharp gap-order onset for two intervals

Take the abstract line process with right/left arrow rates
\(p\beta,(1-p)\beta\), p∈[0,1], recovery one, and \(t=1/\beta\).
Let A and B be occupied intervals of lengths a,b≥1 with exactly
g≥1 vacant sites between them, A to the left of B. Let G(A)
denote true eventual extinction probability. We prove
\[
G(A\cup B)-G(A)G(B)
   =t^{a+b+g} H_{a,b,g}(p)+O_{a,b,g}(t^{a+b+g+1}),
  \qquad H_{a,b,g}(p)>0 .
\tag{1}
\]
The leading gap-order log interaction is \(H_{a,b,g}(p)/(C_aC_b)\),
where \(C_n\) denotes Catalan numbers. All lengths and p are
fixed. The error follows from the finite-birth-count expansion
in [the linked-run proof](../linked-run-expansion/proof.md),
valid also here using the total-rate domination convention
described in [the directional note](../directional-high-rate/proof.md).

## 1. Only births precisely filling the initial gap can contribute

Mark each of the g initially vacant gap sites by its own
variable \(z_x\) attached to every effective birth at x, with
all other birth factors one. If one marker is set to zero,
the left and right half-lines separated by its site factorize
exactly as in the linked-run proof. In particular the difference
\(u_{A\cup B}-u_A u_B\), where u means extinction normalized
by \(t^{-\text{starting count}}\) with the same gap markers,
vanishes upon setting any gap marker to zero. Its coefficient
at order m has total degree at most m; below m=g it vanishes
identically. At m=g it can contain only the monomial that
uses **each gap site exactly once**, with no births anywhere
else. Its coefficient uses just the leading factors of
the first-step denominators \(R+k t\) along those finite paths.
Negative first-order denominator corrections from any path
with fewer births cannot contribute to this monomial.

Let \(L_{a,j}^+(p)\) be the leading coefficient with one
starting left interval of length a and mandatory births
once at each of the consecutive j sites to its right, and
no births at any other site. Define \(L_{b,j}^-(p)\) for the
mirrored case, so \(L^-_{b,j}(p)=L^+_{b,j}(1-p)\).
If there are zero births, \(L^\pm_{a,0}=C_a\). Put
\(L^\pm_{0,j}=0\) for j≥1. A single start on the left cannot
reach a gap site past a previously unfilled skipped site by
nearest-neighbor arrows. Thus the contribution of \(u_Au_B\)
to the gap monomial is exactly
\[
 S_{a,b,g}=\sum_{j=0}^g L_{a,j}^+ L_{b,g-j}^- .
\tag{2}
\]
This partitions the marker sites into a consecutive prefix
born from the first independent process and the complementary
suffix born from the second. At this minimum order no repeated
birth at a marker or any unmarked birth is permitted.

## 2. The positive recurrence

At the leading coefficient, deleting a site from a single run
leaves independently decaying fragments across that now
permanently vacant site, since it was not a mandatory birth
site. If the right fragment is empty and j>0, the remaining
left fragment cannot reach the unfilled required sites.
Otherwise the portion on the side away from the targets just
contributes its Catalan factor. A birth before any deletion
can only fill the next right target and extend the run by
one. The initial R=1 denominator gives for a≥1,j≥1
\[
 L_{a,j}^+=\sum_{i=1}^a C_{i-1} L_{a-i,j}^+
                         + p L_{a+1,j-1}^+.
\tag{3}
\]
The j=0 version is the Catalan recurrence without the birth
term. Use 1−p for \(L^-\) in the mirrored version of (3).

Let \(F_{a,b,g}\) be the leading coefficient when the two
intervals start in the **same** process and all g markers
are born exactly once. With a=0 or b=0 this is the corresponding
one-sided L above. In a two-run state, the initial denominator
is R=2. If deletion is within one run, the outer fragment
contributes its Catalan factor and the inner fragment remains
with the other run; if the inner fragment is empty the
one-sided boundary applies. This independence is exact:
the recovered site was occupied initially and is not allowed
to be born in the minimal-budget term, so it permanently
separates the outer fragment (including attempts into that
site, whose clocks have different sources). If g≥2 the
first birth extends either run toward the other, reducing g
by one, with weights p and 1−p. If g=1 both arrows hit the
same vacancy, with combined weight one, and on filling it
the surviving contiguous run gives \(C_{a+b+1}\).

Subtract the product coefficient \(S_{a,b,g}\) in (2).
Multiplying (3) by the mirrored L and summing over j,
and doing the same for the other factor, shows that 2S has
the **same two deletion convolutions**, and its birth term is
\(p S_{a+1,b,g-1}+(1-p)S_{a,b+1,g-1}\), using
\(S_{a,b,0}=C_aC_b\). Thus \(H=F-S\) is zero whenever
a=0 or b=0 (g≥1), and for a,b≥1 obeys
\[
\begin{split}
2H_{a,b,g}={}&\sum_{i=1}^a C_{i-1}H_{a-i,b,g}
          +\sum_{j=1}^b C_{b-j}H_{a,j-1,g}\\
 &+\begin{cases}
   C_{a+b+1}-p C_{a+1}C_b-(1-p)C_aC_{b+1},&g=1,\\
   p H_{a+1,b,g-1}+(1-p)H_{a,b+1,g-1},&g\ge2 .
 \end{cases}
\end{split}
\tag{4}
\]
The g=1 source is strictly positive: the Catalan successive
ratios strictly increase, so \(C_{r+s}>C_r C_s\) whenever
r,s≥1, including each of the comparisons used in that source.
Equation (4) gives strict positivity by induction on g, then
a+b; this works even when an oriented birth weight is zero.
Equations (1) and (4) prove the exact order of onset. To
pass to the log interaction divide (1) by \(G(A)G(B)\) and
use \(\log(1+z)=z+O(z^2)\) and leading coefficients \(C_a,C_b\).

The first g=1 case recovers the connected pair correction
from [the high-rate Catalan proof](../catalan-first-correction/proof.md),
now with the explicit orientation weights. The coefficient
recursion in (4) does not claim a uniform gap-to-infinity
estimate or a critical-rate bound. No physical propagation,
priority, or outside review is asserted.
