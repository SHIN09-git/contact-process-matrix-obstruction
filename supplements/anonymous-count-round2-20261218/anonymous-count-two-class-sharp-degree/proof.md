# Sharp interaction degree for exact Markov counts with two clock classes

Consider the abstract finite one-site subset chain with empty absorbing, all activations from nonempty subsets strictly positive, and exactly two positive removal-clock values a≠b, occurring at m≤l sites, respectively. Allow arbitrary signed multilinear activation coefficients, and ask for the smallest degree that permits the full-start anonymous count to be a time-homogeneous Markov chain. The exact answer is
```
m=l=1:                    1.
m=1<l:                    2.
2<=m=l:                   m.
2<=m<l and a<b:           m.
2<=m<l and a>b:           m+1.
```
The smallest class being faster can cost an additional interaction order. The lower bounds do not assume class-symmetric original rates. The upper constructions may be taken class-symmetric and rational whenever the clocks are rational. No physical process or implementation is asserted.

The lower bounds are proved in the companion notes [two-class degree obstruction](../anonymous-count-weak-lumping-degree-obstruction/proof.md), [faster-minority obstruction](../anonymous-count-fast-minority-degree/proof.md), and [one exceptional clock](../anonymous-count-weak-lumping-small-class-sharp/proof.md). In equal-size classes either labeling is valid, so choose a<b. This note proves the matching upper bounds. A standalone explicit elementary check for m=1,2 is also in the last companion note.

## 1. A polynomial holding and linkage target

Put n=m+l, rho=b/a, s=rho−1, and let P(k)=E[rho^I] where I counts the a-class sites in a uniformly chosen k-subset. Its polynomial extension and neighboring identity are
```
P(k)=sum_(j=0)^m binom(m,j) s^j (k)_j/(n)_j,
(n-k)P(k+1)-rho k P(k-1)=[n-(1+rho)k-m(1-rho)]P(k).
```
Here (x)_j is the falling factorial. The first identity follows by expanding the weighted selection product, the second by applying the neighboring operator to each falling factorial: the operator (n-k)(f(k+1)-f(k))−rho k(f(k−1)-f(k)) sends (k)_j to j(n-j+1)(k)_(j−1)+j(rho−1)(k)_j, and the displayed binomial coefficients solve the resulting recurrence.

The pi_k posterior weights for k-subsets are proportional to prod_(i in S)1/d_i. Their normalizer and mean down rate are
```
Z_k=b^(-k) binom(n,k)P(k),   D_k=b k P(k-1)/P(k).
```
For a scalar theta≥0 set
```
G(k)=a(P(k)-1)+theta k P(k),
F(k+1)=b(k+1)G(k),
q(k)=a[(n-k)P(k+1)-n+(1+rho)k+m(1-rho)]
          +theta k(n-k)P(k+1).
```
They have q(0)=F(0)=F(1)=0 and q(n)=sum_i d_i. The neighboring identity gives
```
(q(k)-D_k) Z_k/Z_(k+1) = F(k+1)    for 0<=k<n.
```
In particular the desired weighted up rate from the pi_k row has some common total sigma_k=q(k)-D_k, and the desired arrival row has mass sigma_k pi_(k+1). We must realize it with positive transfers and prescribed source up totals q(k)-d(S). Once that is achieved, pi_k is unchanged during holds of rate q(k), down arrival has weights D_k pi_(k−1) by cancellation of each deleted site's weight against its d_i, and up arrival has weights sigma_k pi_(k+1). The count process from full then is Markov, with full as pi_n.

## 2. Positive transfer for large theta

For any positive weights, adjacent weighted subset laws pi_k,pi_(k+1) have a coupling supported on inclusion with strictly positive mass on every inclusion edge; see [positive inclusion flow](../anonymous-count-weak-lumping-arbitrary-clocks/proof.md). Briefly, recursively reveal a site. Its inclusion probability strictly increases with k by the strict log-concavity of elementary symmetric coefficients; couple its two bits monotonically and use the same remaining subset when the bits differ (then remaining sizes agree), or the recursive positive adjacent-size coupling when both bits agree. Every valid edge has positive mass in its appropriate branch. Average the coupling within clock classes to retain positivity.

For each k=1,...,n−1, the coefficient of theta in both q(k) and sigma_k is the same strictly positive scalar k(n-k)P(k+1). The theta-dependent part of the target source and arrival masses is therefore realized by scaling this positive coupling. For the theta-independent part allow a signed flow with its prescribed row and column margins; these total masses agree by the identity in Section 1. The bipartite inclusion graph is connected (k-subsets are connected by single-site replacements using a common (k+1)-superset), so route signed margins along a spanning tree, and then symmetrize. Adding sufficiently large theta now gives a positive total edge flow. Divide the flow out of S by pi_k(S) to get actual rates. This constructs rates for every n and sizes, with theta≥0 large rational if a,b rational.

## 3. Positive transfer at theta=0 when the smaller class is slower and m≥2

Assume rho>1, hence s>0, and theta=0. Use i for the a-class count in a k-subset and j=k-i for the b-class count. Let alpha(i) be the normalized source composition mass, proportional to pi_k(i) [q(k)-a i-b j], and beta(i)=pi_(k+1)(i) be the desired arrival composition. On the source support,
```
[q(k)-a i-b(k-i)]/a = C+s i,
C=(n-k)(P(k+1)-1)-s m.
```
The index i ranges from max(0,k-l) to min(m,k). Since P(k+1)-1≥s m(k+1)/n by keeping the first two nonnegative terms of P, we have C/s≥m k(n-k-1)/n. For 1≤k≤n−1 this gives positivity of C+s i: if k≤l, n-k-1≥m-1≥1; if k>l, then i>0. Thus the source masses and sigma_k are positive.

The class-count transition either retains i (a B addition) or increments i by one (an A addition). Such a flow is obtained, with positive mass on all its available edges, if and only if its cumulative bounds are strict at the respective valid edges:
```
mass i→i+1 = alpha(<=i)-beta(<=i),
mass i→i   = beta(<=i)-alpha(<=i-1).
```
These formulas follow by balancing mass accumulated at each threshold i; they also directly give the row/column sums. To check the second sign, C+s i is increasing, so alpha stochastically dominates pi_k (by one-crossing or by nonnegative covariance against every increasing indicator). The strict B-edge from any positive base inclusion coupling pi_k→beta therefore gives beta(<=i)>pi_k(<=i-1)≥alpha(<=i-1) whenever that edge is allowed.

For the first sign, on common support the ratio beta(i)/alpha(i), up to positive factors constant in i, is
```
(l-k+i)/[(k+1-i)(C+s i)].
```
This follows by dividing the two weighted hypergeometric composition weights. On its positive continuous domain its logarithmic derivative is positive whenever
```
C/s > H(i) := (l-k+i)(k+1-i)/(l+1)-i.
```
The function H is nonincreasing on the feasible domain since H'(i)=2(k-l-i)/(l+1)≤0. For k>l, H is maximized at i=k-l with value −(k-l), and the inequality follows from C+s i>0 at that minimum. For k≤l, H(0)=(l-k)(k+1)/(l+1) and, using k+1≤2k and m≥2,
```
C/s >= m k(n-k-1)/n
    >= 2k(n-k-1)/n
     > 2k(l-k)/(l+1)
    >= H(0).
```
The strict comparison uses (l+1)(n-k-1)-n(l-k)=(k+1)(m-1)>0. The starting zero-ratio point when l-k+i=0 causes no problem; the ratio is then zero and strictly rises immediately. At possible unequal support ends the arrival begins no lower and ends no lower than the source. Strict monotone likelihood ratio implies strict stochastic domination beta≻alpha at each threshold where the source has mass at or below and beta has mass above, by cross-multiplying cumulative sums (including the possible support endpoint with zero source mass). Thus the displayed A-edge masses are strictly positive wherever the A addition is allowed. This proves existence with theta=0.

To lift these composition flows to labelled rates, for each edge type divide its mass times sigma_k by the source composition mass pi_k(i) and by the number of vacant sites of that target type. All labelled inclusion edges of that type then have the same rate; the uniformity of pi_k and pi_(k+1) within each composition orbit gives the required labelled row and column flows. The same lifting applies to the symmetrized flows of Section 2.

## 4. Why these rates have small multilinear degree

Any resulting class-symmetric rate table b_j(S), zero at S=empty, has a unique Boolean multilinear expansion with coefficients c_(I,j), of degree at most n−1 initially. Suppose the q(k),F(k) target polynomials have degree at most R+1. The corresponding cardinality functions on subsets have no multilinear coefficients of degrees d>R+1: ordinary powers in k expand in the binom(k,j) basis of the same degree. Work downwards from d=n. Assume all degree-d activation coefficients are zero (true for d=n since a target is not an occupied source). At each d>R+1 and T of size d, the degree-d Möbius coefficient in q is then minus sum_(j in T)c_(T minus j,j); the coefficient in F is sum_(j in T)d_j c_(T minus j,j). Both vanish. Symmetry within the two clock classes makes the individual coefficients equal inside each target class for a fixed T, so the unweighted and weighted equations with a≠b force every one to be zero. Thus the degree-(d−1) activation coefficients vanish, and induction yields degree at most R. This argument needs only two clock classes and genuine class-invariant rates, not a special closed formula for each label.

For theta=0 the polynomials q,F have degree at most m+1; Section 3 with R=m gives the slower-minority/equal-size upper bound. For large theta these polynomials have degree at most m+2; Section 2 with R=m+1 gives the faster-minority bound and the one-exception upper bound. For m=l=1, take any total singleton hold above both clocks and set the corresponding activation to hold minus its deletion rate, giving degree one. Combined with the stated lower bounds, all cases are exact.

The assay uses a direct cumulative-flow construction on the class line (not a numerical feasibility optimizer), reconstructs the rate tables with rational arithmetic, and independently computes their Möbius coefficients to verify disappearance of higher degrees in tested sizes. The proofs of positivity and minimal degree are analytic.
