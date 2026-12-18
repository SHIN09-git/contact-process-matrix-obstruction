# Hiding two removal-clock classes can require arbitrarily high interaction order

Consider an abstract finite subset chain whose occupied sites are removed at fixed positive individual rates. There are exactly two distinct rate values d_A≠d_B, at m_A,m_B sites respectively. Empty is absorbing. Every absent site has strictly positive activation from every nonempty subset. Express its activation as a multilinear function of currently occupied other sites; degree at most r means
```
b_j(S)=sum_(I subset S, 1<=|I|<=r) c_(I,j),   j outside S.
```
The coefficients may be signed; only the actual rates are positive. If the anonymous continuous count from full is an exact time-homogeneous Markov process, then
```
r >= min(m_A,m_B).
```
Thus no universal bounded degree of interactions can hide an arbitrary unequal fixed clock list, even though unrestricted positive set-dependent rates can do so via weighted inclusion flows. This is a necessary degree bound, not a matching construction at the lower edge. The model need not be initially symmetric within clock classes. One key step shows that such symmetry can be imposed by rate averaging **for this exact question**, using observable all-down statistics, not by assuming in general that mixtures of lumpable generators preserve the property.

## 1. Timing, downward signatures, and class symmetrization

Let q(S) be the total exit rate. The count Markov property implies q(S)=q_k on each layer |S|=k: a pure down prefix from full reaches every such S with positive density, and its next visible dwell law is a positive mixture of the exponentials exp(-q(S)t). A homogeneous Markov count has one exponential holding law there, so the rates must agree. Given these uniform holdings, after a full-to-k pure down prefix the posterior is
```
pi_k(S) proportional to prod_(i in S) 1/d_i .
```
Indeed all permutations of the removed sites give the same rate product prod_(i outside S) d_i, with common holding factors; the complement product differs from the expression above by one common scalar. This posterior is invariant under permutations of labels within each clock class.

Given a hidden subset of size k, the probability that the next j visible jumps are all down equals
```
j! e_j(d_i: i in S) / (q_k q_(k-1) ... q_(k-j+1)).
```
All downward orderings for a given set of removed sites share a rate product, and every denominator is a known common total exit rate. For any posterior this family, j=0,...,k, identifies the **distribution of the number of class-A sites** in its hidden subset: conditional on that number i, the generating polynomial of all e_j is
```
(1+d_A x)^i (1+d_B x)^(k-i).
```
For distinct i these polynomials are linearly independent, by dividing by (1+d_B x)^k and using the nonconstant ratio (1+d_A x)/(1+d_B x), which takes an interval of real values near zero. A Markov count therefore forces the composition distribution after **every** compatible count history at level k to agree with that of pi_k; no assertion of full label identification is made here.

Let U_k be the rate block from k to k+1. Its average over permutations preserving the rates d will be denoted bar U_k. Under the original model, starting at the pure-down posterior pi_k and seeing an up, the arrival row is proportional to pi_k U_k. Its composition marginal must agree with pi_(k+1). Averaging its coordinates within the two clock classes thus produces exactly pi_(k+1) after normalization: pi_(k+1) itself gives equal weights to subsets with equal composition. Since pi_k is invariant, that averaged row is precisely the row from pi_k bar U_k. Row holding rates stay q_k after averaging since removal totals are invariant under these permutations. The averaged rates stay strictly positive, have degree ≤r, and respect the same zero at empty. We may work with this averaged activation; it has both uniform holdings and the **exact** weighted up linkage
```
pi_k bar U_k is a positive constant times pi_(k+1),  1<=k<=n-1.
```
At k=n-1 the linkage is automatic since the arrival layer is unique. For k=0 both sides are interpreted via absorption, not an up event.

## 2. Highest-order coefficients in two linked symmetric count polynomials

Use the averaged coefficients, invariant under permutations stabilizing clock classes. For any occupied set S, q(S) is symmetric in all labels as a function of |S|. Its highest possible degree r+1 coefficient at a monomial T of size r+1 is
```
- sum_(j in T) c_(T minus j,j).
```
This follows by expanding each activation multiplied by 1_(j outside S); lower degrees and the removal sum do not contribute to the indicated monomial. Likewise weighted up linkage means the following function depends only on |T|:
```
F(T)=sum_(j in T) d_j b_j(T minus j).
```
To derive it, the pi_(k-1) arrival mass at T of size k is prod_(i in T)(1/d_i) divided by a layerwise constant times F(T); linkage says the normalized row is pi_k. Here F(0)=F(1)=0 automatically because b_j(empty)=0. Thus this cardinality-only function has highest degree r+1 coefficient
```
sum_(j in T) d_j c_(T minus j,j).
```
The multilinear expansion on the Boolean cube is unique (Möbius inversion), so both displayed coefficient sums are constants G,H, respectively using the **positive sign** in G, over all (r+1)-subsets T.

If r+1≤min(m_A,m_B), there exist homogeneous T of each type, forcing H=d_A G=d_B G and hence G=H=0. For a mixed T let X,Y be the partial sums of c_(T minus j,j) over its two target classes. Then X+Y=0 and d_A X+d_B Y=0, so X=Y=0. Permutations within each class stabilizing T act transitively on its members of that class; degree-r coefficients for their respective target j are equal. Therefore each is zero individually. For homogeneous T the same transitivity and G=0 give all coefficients zero. This eliminates every degree-r coefficient. Repeat the same argument down to degree one, since the assumed lower bounds on class sizes still hold for every smaller degree. The only remaining degree-zero term is zero by absorption, contradicting positive activation. The claimed lower bound follows.

## Scope and proof check

Exactly two clock classes are used for the two-equation elimination. The claimed lower bound includes unequal classes in any order and does not require algebraically generic values. It applies to all time-homogeneous Markov count realizations of the stated kind; allowing coefficients with signs does not bypass it. A rational finite check evaluates the independent composition signatures and the two-class coefficient elimination identity for sample clocks, as a supplement to the exact general proof.
