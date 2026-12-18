# Exact interaction degree for hiding one or two exceptional clocks

In an abstract finite subset chain, every occupied point is removed with a fixed per-point rate. There are m points of clock a>0 and l points of clock b>0, with a≠b; all permitted one-site activations from nonempty subsets are strictly positive, and empty is absorbing. The activation degree is its Boolean multilinear degree in currently occupied sources (signed coefficients allowed). The anonymous count starts full. The exact smallest degree needed to make it a homogeneous Markov count is:
* If m=l=1, degree 1.
* If m=1 and l≥2, degree 2, for either ordering of a,b.
* If m=l=2, degree 2, for either ordering of a,b.
* If m=2 and l≥3, degree 2 when a<b, and degree **3** when a>b.

Thus just switching which class has the faster clock can change the necessary interaction order, at the same population sizes. The lower bounds apply without any initial assumption of class-invariant activation. This is a result about the abstract exact observation model, not process inference or implementation.

## 1. Reduction to two class-symmetric polynomials

A count Markov chain requires total holding q(S) constant within each count layer: from full, every hidden subset of that count is possible after a pure down prefix, and the current hold is a mixture of its exponentials, necessarily a single exponential under Markov. The pure-down posterior at count k has weights pi_k(S) proportional to prod_(i in S)1/d_i by the constant holds and removal-product sum. For any candidate posterior at level k, the probabilities of the next j all-down jumps determine the mixture over class counts: apart from known factorials and common total-rate denominators, they are the averaged coefficients of (1+a x)^i (1+b x)^(k-i), polynomials linearly independent in i by the nonconstant ratio of the two linear factors. Hence any count Markov model must have the pi_k composition distribution after all histories. Averaging activation rates under permutations preserving classes therefore makes the arrival row after a pure-down line followed by one up **exactly** pi_(k+1), since the original arrival row has the correct composition and pi_k is invariant under the averaging. This preserves degree, strict positivity and constant holding within layers.

Let u(i,j) and v(i,j) denote an averaged activation into a vacant first- or second-class site, from i and j occupied sites of their respective classes. These are polynomials in falling-binomial basis (the symmetrized multilinear coefficients), with total degree at most the activation degree and constants zero. They are required positive on their naturally available lattice points except (0,0). The exact necessary conditions, also sufficient, are that
```
q(i,j)=a i+b j+(m-i)u(i,j)+(l-j)v(i,j),
F(i,j)=a i u(i-1,j)+b j v(i,j-1)
```
each depend only on i+j, at feasible compositions. The first expresses equal holds. The second is weighted up linkage, obtained by factoring the pi_k product from the row arriving at the current composition. Conversely when both hold, the pi_k row is preserved through a hold and updates to pi_(k±1) on each jump: for a down, pi_k(T+i)d_i is a constant times pi_(k−1)(T) for every i outside T. The count birth–death rates therefore depend on count alone. Formal evaluation at a negative argument in F is harmless when its coefficient i or j is zero. Cardinality-only identities verified on all lattice points are sufficient.

## 2. One exceptional clock

For m=1, write u=u(0,j). For degree one use u=U j, v=X j+Y i. Comparing compositions i=0 and i=1 at fixed k in both q and F gives degree-at-most-one polynomial differences. They vanish at k=1,...,l if the linkage holds, and for l≥2 must vanish identically. Coefficient comparison gives U−2X+Y=0 and −aU+2bX−bY=0, so U=0 since a≠b. This contradicts activation of the first-class site from any nonempty second-class subset.

At degree two, choose a scalar t>0 and K=(b-a)/(l+1). Set
```
u(0,j) = t b(l+1) j,
v(0,j) = t j [a(l+1-j)+b j] + K j,
v(1,j) = t (j+1)[a(l-1-j)+b(j+2)] + K(j+2).
```
The last two expressions combine into a polynomial of total degree two in (i,j) on i=0,1: their difference is linear in j. Direct substitution makes q and F cardinality-only. Positive leading factors at each allowed point follow from j≤l for u, j≤l−1 for v, and exclusion of the all-empty initial state. Taking t sufficiently large gives strict positivity for all permitted moves. If m=l=1 instead, choose arbitrary total singleton hold above both clocks and take the two singleton activations to be that hold minus their respective removal rate. The only arrival layer after an up is full, so this is a degree-one witness.

## 3. Two exceptional clocks: the unique quadratic candidate when l≥3

Write a general quadratic class form
```
u(i,j)=U i+V j+W i j+X binom(j,2),  i<=1,
v(i,j)=Y i+Z j+P binom(i,2)+Q i j+R binom(j,2),  i<=2.
```
For q and F separately, at fixed total k, the differences between class count 0 and class count 1 or 2 are polynomials of degree at most two in k (cubic leading terms cancel). If l≥3, class 0 and class 1 overlap for k=1,...,l, forcing the first difference identically zero. Class 1 and class 2 overlap for k=2,...,l+1, forcing the second identity too. These ranges are within the appropriate nontrivial holding and linkage conditions, and include a trivial F equality at k=1 which still supplies a root.

The coefficients of these four difference polynomials give a linear system. In order (q versus 1, q versus 2, F versus 1, F versus 2), each writing coefficients of k²,k,1, keep rows numbered 0,1,2,4,5,6,7,10,11. In the unknown order U,V,W,X,Y,Z,P,Q,R the determinant of this square subsystem is 2 a (a-b)^3(l+1)(l+2). Thus it has a unique solution when a≠b. The following gives that solution and satisfies all four polynomial identities. Set K=(b-a)/(l+2), H=K²(l+2)/[a(l+1)]:
```
U=2 b K/a,   V=b K/a,    W=X=0,
Y=3K,        Z=2K,       P=6H,    Q=3H,    R=2H.
```
If a>b then V<0 and the allowable transition u(0,1)=V is negative, so degree two is impossible. If a<b all nonzero displayed coefficients are positive and every nonempty allowable activation has its positive linear part, so degree two works. For l=2, label the slower class as a; the same polynomial is then positive and satisfies all identities, giving degree two. A degree-one model is impossible whenever both classes have at least two sites: the highest-order coefficient of q on a two-set is the negative sum of its two activation coefficients, and the highest-order coefficient of F is their removal-rate-weighted sum. Cardinality-only dependence makes each sum constant across two-sets. A homogeneous pair of each type therefore forces both constants zero; for a mixed pair the two distinct clock coefficients force both incident coefficients zero separately. Within-class permutation symmetry gives the same conclusion on homogeneous pairs. Strict positivity then fails.

## 4. A cubic positive witness when two a-clocks are faster

For a>b start with the unique degree-two algebraic solution above (negative rates are allowed in this intermediate particular solution). Add t times the following homogeneous correction, with t>0 to be chosen. In the formulas j counts occupied b-sites, c=a-b, and M=a(l-j)+b j:
```
u_0(0,j) = b j(l+1)(M+2a),
u_0(1,j) = b (j+1)(l+1)(M+2b),
v_0(0,j) = j[(M+a)(M+2a)+b c j],
v_0(1,j) = (j+1)[(M+b)(M+2b)+b c j-c(a-2b)],
v_0(2,j) = (j+2)[(M-a+2b)(M-2a+4b)+b c(j+2)].
```
Their q contribution **without the removal term** and their F contribution are cardinality-only; this follows by direct substitution into the two displayed expressions in Section 1 and cancellation of their composition differences. The u correction has degree at most three as a function on its grid (in fact at most two), since the two expressions differ by at most linear in j. The v correction's common cubic term is independent of i, its first difference in i is at most quadratic in j, and its second finite difference is at most linear in j, so the binomial expansion in i has total degree at most three. This can also be checked from the formulas by formal expansion.

Every allowable nonempty u correction is positive since j≤l and M≥0. For v with i=0 all nonempty terms have j>0 and are positive. For i=1, j≤l−1 so M≥a, and the bracket is ≥(a+b)(a+2b)−(a-b)(a-2b)=6ab>0. For i=2 and l−j≥2 both multiplicative terms are positive. If l−j=1 then M=a+bj and its bracket reduces to b²(j+2)(j+3)>0. These cover all targets. For sufficiently large t every actual activation becomes positive, while the linear identities for q and F remain valid. Thus degree three is attained in this last case.

The audit verifies all stated polynomial identities and the coefficient-system determinant exactly using symbolic rational arithmetic, then checks positive sample lattices. The analytic inequalities above establish positivity for arbitrary positive real unequal a,b under the stated ordering.
