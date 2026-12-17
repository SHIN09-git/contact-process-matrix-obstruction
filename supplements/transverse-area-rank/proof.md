# Robust exponential transverse probability ranks from sparse local entropy

Let X be a translation-equivariant binary factor of an iid
site field on Z^d, d≥2. Fix one coordinate direction, say e_1,
and assume the two sites 0,e_1 are dependent. Let P_L be the
joint table of the two complete facing layers on {0,1}×[0,L−1]^(d−1),
flattening the first and second layers into row and column
patterns, respectively. Then there are c,δ_*>0 such that for all
sufficiently large L and any probability table Q on the same block
with total variation at most δ_* from P_L,
\[
\operatorname{rank}_{\mathbb R} Q\ \ge\
\exp(c L^{d-1}).
\tag{1}
\]
The same exponential order holds if Q admits a coupling to P_L
whose expected fraction of mismatched bits among all sites in the
two layers is at most a sufficiently small constant, even if
joint TV distance tends to one. The constants depend on the law
and need not be optimal or
effective from an arbitrary factor description. In the proof
logs are natural; binary entropy is h(t)=−t log t−(1−t)log(1−t).

## 1. Real rank dominates mutual information

For any finite joint table P of random variables A,B, discard
zero-marginal rows or columns, which were zero. Write
\(M_{xy}=P(x,y)/\sqrt{P_A(x)P_B(y)}\). This diagonal scaling
preserves rank. For any real vector v on the B domain let
f(y)=v_y/\sqrt{P_B(y)}. Then
\[
\|Mv\|_2^2=\mathbb E[\mathbb E(f(B)\mid A)^2]
\le\mathbb E[f(B)^2]=\|v\|_2^2
\]
by conditional Jensen. All singular values of M are thus at most
one, and ||M||_F²≤rank P. A second Jensen step for log under P
gives
\[
I_P(A;B)=\mathbb E_P\log\frac{P(A,B)}{P_A(A)P_B(B)}
\le \log\sum_{x,y}\frac{P(x,y)^2}{P_A(x)P_B(y)}
=\log\|M\|_F^2\le\log\operatorname{rank}_{\mathbb R}P.
\tag{2}
\]
The expectation ignores zero entries. This proof uses only ordinary
real rank, not nonnegative rank or amplitude-factorization rank.
For related information-based tensor complexity arguments with
different amplitude conventions see [Convy et al. (2022), §3](https://pmc.ncbi.nlm.nih.gov/articles/PMC8862112/).

## 2. Fixed-spacing transverse probes have extensive information

Put I_0=I(X_0;X_{e_1})>0. Let ε∈(0,1/2) be small enough
that 4h(ε)≤I_0/2. A measurable binary factor can be approximated
in mismatch probability within ε by a binary function of the iid
inputs in a finite cube [-R,R]^d. For example, the conditional
expectations of the binary coordinate given this cube tend in
L1 to the coordinate by martingale convergence; threshold at
1/2 to obtain the stated binary approximations. Translate that same
function everywhere and use sampling spacing s=2R+1 in the d−1
transverse directions. The set of sampled positions in each
layer has size
\[
k=(1+\lfloor (L-1)/s\rfloor)^{d-1}\ge (L/s)^{d-1}.
\]
Within each layer the input cubes for these probes are disjoint,
so the approximating bits in that layer are independent.
Approximation bits in the two different layers may depend on each
other; independence between the layers is neither used nor true
in general.

Let U,V be the original k-bit vectors and U',V' their respective
approximations. Binary conditional entropy of one bit given its
approximation is at most h(ε) in each direction, by encoding the
mismatch indicator. The chain rule and conditioning reduces
entropy therefore give
\[
H(U)\ge H(U')-kh(\epsilon)
=\sum_i H(U'_i)-kh(\epsilon)
\ge kH(X_0)-2kh(\epsilon),
\]
and the same bound for V with H(X_{e_1}). By subadditivity
\(H(U,V)\le kH(X_0,X_{e_1})\) (group into paired projections).
Hence
\[
I(U;V)\ge k[I_0-4h(\epsilon)]\ge k I_0/2.
\tag{3}
\]
All approximations were only used to lower-bound the entropy of
the original sparse samples; we did not approximate their full
joint distribution by a product distribution.

## 3. Robustness under joint total variation

Project Q to the same sample positions, producing Q', a law no
farther than δ_* in TV from the true sample law. More generally
let δ≤1/2 be a bound on that projected TV distance. A maximal
coupling and the mismatch indicator on a domain of size M give
\(|H(\mu)-H(\nu)|\le h(\delta)+\delta\log M\):
conditional on mismatch, use the domain size to bound entropy.
Apply this to both k-bit margins and to the joint 2k-bit law.
Then
\[
I_{Q'}(U;V) \ge k[I_0/2-4\delta\log 2]-3h(\delta).
\tag{4}
\]
With δ_* = I_0/(32 log 2) (which is at most 1/32 for binary variables),
the right-hand side is at least \(3k I_0/8-3h(\delta_*)\).
For example for k≥24h(δ_*)/I_0 it is at least k I_0/4.
Marginalizing is left and right multiplication by row/column
aggregation matrices, so \(\operatorname{rank}Q\ge\operatorname{rank}Q'\).
Combining (2) and (4) proves (1) with \(c=I_0/(4s^{d-1})\)
for all sufficiently large L, including Q=P_L.

## 3a. Robustness under average bit errors, without small joint TV

Suppose instead a coupling of P_L and Q has expected fraction of
mismatches at most ε_* across the full pair of layers. Partition
transverse positions by their residues modulo s in each coordinate.
For L≥s all s^(d−1) residue classes are nonempty. Taking the sample
from both layers above one residue class, weighted by its
sample size, gives at least one residue class of paired size
\(k\ge\lfloor L/s\rfloor^{d-1}\) whose average mismatch probability
across its 2k bits is at most ε_*. The sparse entropy bound (3) works
for every such translate of the sampling grid.

For coupled sample vectors (U,V) from P and \((\tilde U,\tilde V)\)
from Q, write e_j for their marginal bit mismatch probabilities.
For either side or for the joint block, the magnitude of the
entropy difference is at most the sum of h(e_j) over its bits:
condition on the other vector and encode all mismatches, then
use the chain rule and subadditivity, in either direction.
Consequently the magnitude of the mutual information difference
is at most \(2\sum_j h(e_j)\le4k h(\epsilon_*)\), by concavity
and monotonicity of h up to 1/2. Take ε_*∈(0,1/2) small enough
that 4h(ε_*)≤I_0/4. Then I_Q≥k I_0/4 and the rank bound follows
from (2) and marginal aggregation. For L≥s, k≥(L/(2s))^(d−1)
so the positive exponential exponent remains proportional to
transverse area (with possibly smaller constant). The ambient
matrix size also gives the trivial upper bound \(2^{L^{d-1}}\),
so the logarithmic rank order is exactly transverse area, without
identifying its sharp constant. No independence,
identical error rates, or bound on the joint TV law is needed for
this coupling variant.

## 4. Application to the abstract nearest-neighbor grid process

For its symmetric rates λ per oriented nearest-neighbor edge
and unit recoveries, use the nontrivial upper stationary law.
As in [the line mixing proof](../mixing-rank/proof.md), it is a
factor of the independent families of graphical clocks, grouped
at the originating site as recovery plus all outgoing clocks.
The preceding binary approximation is legitimate despite the
continuous-valued iid inputs. An explicit finite-box truncation
is also available: use the graphical evolution starting full
at -T, with site-local input truncated to a cube of radius R.
The mismatch is at most
\(\mathbb P^{\{0\}}(T<\tau<\infty)+(2d\lambda T)^R/R!\) for R≥1.
The first term is graphical self-duality and monotone construction
of the upper law; the second follows by counting time-ordered
nearest-neighbor paths of length R up to time T, dropping recovery
constraints and applying the union bound. For repeated uses of
one edge the factorial moment formula counts distinct arrows,
as the required times are strictly ordered. There are (2d)^R
walks and the time simplex has volume T^R/R!. This yields the
desired small ε by choosing T then R, without a uniform numerical
estimate for the first term.

The adjacent vacancy covariance is strictly positive. To see
this with its parameter dependence, put q=Pr(X_0=0), p=1−q
and a=1+2dλ. The unconditioned rank-two determinant
D=Pr(X_0=X_{e_1}=0)−q² has zero time derivative at stationarity.
The single-clock product rule from
[the strict vacancy-correlation calculation](../shifted-hankel/proof.md)
with B empty applies here verbatim: clocks into either target
have negative coefficient equal to their rate times D, and any
arrow residual is the covariance of two decreasing events, hence
nonnegative by association. Recoveries have zero residual.
The particular arrow e_1→0 contributes the residual
λ Pr(X_0=X_{e_1}=0)(1−q). Thus
\[
D\ge\lambda q^2(1-q)/(2(1+2d\lambda))>0.
\]
Association of the upper law follows by the usual graphical
attractiveness argument (also from the cited downward FKG theorem).
Here q>0 by forcing a recovery with no incoming arrows in a unit
time; p>0 by the nontriviality assumption. Hence I_0>0. One
explicit lower bound is \(I_0\ge8 D^2\) by Pinsker's inequality:
the joint table differs from its product margins in all four
cells by ±D, so their TV distance is 2D. This is an application
to pure lattice probability and not an assertion about real-world
propagation, survival thresholds, an optimal exponent,
or the ranks of one-parameter contiguous-interval moment tables.
