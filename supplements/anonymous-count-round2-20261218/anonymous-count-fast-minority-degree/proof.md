# A faster minority requires more than its population in interaction degree

In the abstract two-clock-class subset process, let m points have removal rate a and l points have rate b, with l≥m+1 and a>b>0. Empty is absorbing, and all one-site activations from nonempty subsets are strictly positive. If the full-start anonymous count is homogeneous Markov, the multilinear activation degree is at least **m+1**, even for signed interaction coefficients and without any permutation assumption on the original rates. This improves the weaker min(m,l) obstruction specifically when the minority clocks are faster. For m=1,2 the explicit small-class constructions attain this bound. For general m this note does not assert that degree m+1 suffices.

## 1. Full-start Markov implies class-symmetrized posterior linkage

Write n=m+l and d_i=a or b accordingly. Total exit rates must agree within each count layer because the next holding tail after a pure down path is a mixture of all hidden-state tails in that layer (all weights positive), and Markov requires a single exponential. The hidden pure-down posterior pi_k is proportional to prod_(i in S)1/d_i on k-subsets S. All-down future strings of lengths j=0,...,k recover the posterior distribution of class-A occupied count i: their probability is the posterior mean of j! e_j(d_u:u in S) divided by the known common total exit rates along the down chain, and the coefficient vectors of (1+a x)^i (1+b x)^(k-i) are independent for distinct i. Thus any history at count k has the composition distribution of pi_k. In particular the arrival row from a pure-down pi_k history followed by one up has the correct next composition. Average activation over label permutations within each clock class; this preserves degree, positivity and equal holding. The pi_k start row is invariant, so its averaged up-arrival row is exactly pi_(k+1) after normalization, because the original arrival has that composition marginal and averaging fills each class orbit uniformly. This reduces to weighted posterior linkage; no averaging assumption about arbitrary weakly lumped models is used.

Write q(S) for total exit, and F(T)=sum_(j in T)d_j b_j(T minus j), where b_j is the averaged activation rate. The up linkage says F depends on |T| (its arriving mass has the product weight of T times this quantity). Thus q and F are functions q(k),F(k) of count. If activation degree is at most m, both have cardinality-polynomial extensions of degree at most m+1: the unique multilinear Möbius coefficients of a cardinality-only function are constant within monomial degree, so its restriction to count is a linear combination of binom(k,j). Also q(0)=0 and F(0)=F(1)=0.

For degree m+1 monomials in these two polynomials, choose a homogeneous class-B subset T of size m+1, possible because l≥m+1. Its coefficient in q is −sum_(j in T)c_(T minus j,j), while in F it is b times the positive-sign sum of the same c terms. Thus the leading degree-(m+1) coefficients of the cardinality polynomials obey F_top=−b q_top. This remains true if both coefficients vanish.

## 2. A weighted partition polynomial and its neighboring identity

Set rho=b/a (so 0<rho<1). The normalizing constant Z_k=sum_(|S|=k) prod_(i in S)1/d_i has the representation
```
Z_k = b^(-k) binom(n,k) P(k),
P(k)= sum_(j=0)^m binom(m,j) (rho-1)^j (k)_j/(n)_j,
```
where (x)_j=x(x-1)...(x-j+1), with empty product one. This is the expansion of E[rho^I] for the number I of class-A sites in a uniformly sampled k-subset: expand a product of m factors 1+(rho-1)1_(selected) and count inclusion of j prescribed sites. In particular P(0)=1, P(n)=rho^m>0, degree P=m, and P(k)<1 for all integer k in 1,...,n.

The following polynomial identity will be used:
```
(n-k)P(k+1) - rho k P(k-1)
 = [n-(1+rho)k-m(1-rho)] P(k).
```
For verification, apply the operator (n-k)(f(k+1)-f(k))−rho k(f(k-1)-f(k)) to the falling factors. For f=(k)_j it gives j(n-j+1)(k)_(j-1)+j(rho-1)(k)_j, using k(k-1)_(j-1)=(k)_j. With the displayed coefficient p_j of (k)_j, one has p_(j+1)(j+1)(n-j)=(m-j)(rho-1)p_j. The operator on P therefore gives m(rho-1)P, which rearranges to the claimed identity.

The polynomials P(k) and P(k−1) have no common complex zero. Otherwise propagate the two zeros forward via the identity unless the current k equals n; propagation either reaches the forbidden zero at n or yields infinitely many zeros of a nonzero polynomial. Likewise kP(k−1) is coprime to P(k) since P(0)=1.

## 3. The impossible linked degree-m polynomial

The mean down rate at count k is D_k=(n-k+1)Z_(k-1)/Z_k=b k P(k-1)/P(k). Uniform holding leaves mean up rate q(k)-D_k. Up linkage also says this mean is F(k+1) Z_(k+1)/Z_k. Combining gives
```
(n-k)P(k+1)F(k+1)
 = b(k+1)[q(k)P(k)-b k P(k-1)].
```
It is valid for each integer k=1,...,n−1. At k=0 it holds by the zero values noted earlier, and at k=n because there is no up rate from full and D_n=q(n). Both sides have degree at most 2m+2. Their top coefficients agree due to F_top=−b q_top from the homogeneous B subset, so their difference has degree at most 2m+1. It has n+1≥2m+2 roots, giving the identity for all k.

Define G(k)=F(k+1)/(b(k+1)), a polynomial of degree at most m (since F(0)=0), with G(0)=0. Reduce the polynomial identity after division by b(k+1) modulo P:
```
(n-k)P(k+1)G(k) == -b k P(k-1)   (mod P(k)).
```
Using the neighboring identity, this says rho k P(k-1)[G(k)+a]==0 mod P(k). By coprimality, P divides G+a. Since deg G≤m=deg P and G(0)=0,P(0)=1, it follows that G=a(P−1). But G(1)<0, so F(2)=2b G(1)<0. This contradicts strict positivity of actual up rates from a singleton, which gives F(2)>0 on every two-site subset. Thus degree≤m is impossible.

The algebraic derivation uses only finite polynomial identities. The audit uses exact rational weights to check the partition polynomial and neighboring recurrence across several sizes and clocks, and the strict G(1) sign. It is supplementary to the all-m proof.
