# Arbitrary unequal clocks can be hidden by nonadditive activation

For every n≥2 and every positive removal-clock vector d=(d_1,...,d_n), there exists an abstract finite one-site occupancy model with strictly positive set-dependent activation from every nonempty proper subset, empty absorbing, and constant per-site removal rates given by d, whose anonymous count from the full start is an exact time-homogeneous birth–death chain. In fact the same is true from a specified weighted random start on any count layer; after every observed count event and hold the hidden posterior is the fixed weighted subset law for that count. If d is nonconstant the resulting count is **not strongly lumpable**: deterministic singleton initial states have different instantaneous count-decrease rates. This shows that the usual equal-clock constraint for positive *additive pair* models cannot be extended to arbitrary set-dependent activation. It does not modify that additive classification.

All ingredients construct finitely many positive rates; with rational input d the construction can be made exact rational. The permitted total holdings are designed, not imposed in advance.

## 1. Linked posterior laws and the fixed down block

Put w_i=1/d_i. On count layer k let
```
pi_k(S)=prod_(i in S) w_i / e_k(w),   |S|=k,
```
where e_k is the corresponding sum of k-fold products and pi_0,pi_n are point masses. For the actual down rate d_i, the arriving unnormalized mass at layer k−1 under pi_k is
```
sum_(i outside T) pi_k(T+i) d_i
= (n-k+1) prod_(j in T) w_j / e_k(w)
= D_k pi_(k-1)(T),
D_k = (n-k+1)e_(k-1)(w)/e_k(w).
```
Equivalently D_k is the pi_k mean of the downward rate d(S)=sum_(i in S)d_i. Thus every down event updates the target posterior automatically. We seek an up block satisfying pi_k U_k=(q_k-D_k)pi_(k+1), and whose row sum at S equals q_k-d(S); then total holds q_k depend only on k.

## 2. Strictly positive inclusion coupling of two weighted layers

There exists a probability coupling G_k(S,T) with marginals pi_k and pi_(k+1), supported on inclusion S⊂T and strictly positive on **every** such edge. A constructive proof is by induction on the number of sites. Split the last site with weight w, and let p_k be its pi_k inclusion probability. For interior layers
```
p_k = w e_(k-1)(w_other)/(e_k(w_other)+w e_(k-1)(w_other)).
```
Also p_0=0 and p_n=1. The elementary symmetric sequence of positive weights is strictly log-concave in its interior, so p_(k+1)>p_k. For a self-contained verification, adding one weight v replaces an old sequence A_r by A_r+v A_(r−1), with zeros past its ends. The difference of its r-th square and the product of neighbors expands as
```
(A_r²-A_(r−1)A_(r+1))
+v(A_r A_(r−1)-A_(r−2)A_(r+1))
+v²(A_(r−1)²-A_(r−2)A_r).
```
Each is nonnegative by the old decreasing adjacent ratios (or the zero boundary), and at least the first is strictly positive when r is interior in the new sequence and r is at most the old highest index; the old top also has a positive square with zero next term. Induction from one site gives the claim.

Couple the two last-site bits (0,0),(1,1),(0,1) with probabilities 1-p_(k+1), p_k, p_(k+1)-p_k respectively. On either common bit use the lower-dimensional inclusion coupling for adjacent remaining sizes, and on (0,1) use the **same** remaining set from its weighted size-k law. These mixtures give the exact marginals, because conditioning on a particular last bit yields precisely the weighted law of the corresponding remaining size, independently of the other bit choice. Every feasible inclusion edge falls in one of the three bit categories with positive probability and favorable inductive support. The endpoint cases with impossible categories simply have zero weight there.

## 3. Exact flow correction and birth–death law

In a fixed intermediate layer k, prescribe the signed row correction
```
Delta(S)=pi_k(S)[D_k-d(S)].
```
It sums to zero. The bipartite graph between k-sets and (k+1)-sets linked by inclusion is connected: any two k-subsets can be joined by one-point replacements, and consecutive ones have a common (k+1)-superset. There is a real signed edge array C with row sums Delta and column sums zero. To construct it, take a spanning tree of this bipartite graph, orient edges from rows to columns and route signed flow amounts from the leaves toward a chosen root. Assign divergence Delta to rows and zero to columns, adding/subtracting each leaf's required amount at its parent until the balanced root is reached. Its entries are rational when the demands are rational. Independently, one can relay each k-set's correction through shared supersets along a path to a fixed row. No positivity is required of C.

Choose q_k>D_k sufficiently large so all edge flows
```
F(S,T)=(q_k-D_k) G_k(S,T)+C(S,T)
```
are strictly positive. For example q_k-D_k>max |C(S,T)|/G_k(S,T) suffices. Give the actual activation S→T the rate F(S,T)/pi_k(S). Then the row sum is q_k-d(S) and the pi_k weighted arrival column is exactly (q_k-D_k)pi_(k+1)(T). All permitted activation rates are positive. This can be done independently for each k=1,...,n−1; k=0 is absorbing and k=n has only down rates.

An observed hold from the current count multiplies its entire candidate posterior by a common scalar exp(-q_k t), so it does not change pi_k. Down and up update pi_k to pi_(k−1) and pi_(k+1) by the exact column calculations. Induction on the signed observation history gives the asserted posterior and therefore rates D_k and q_k-D_k for the visible birth–death chain (with the stated boundaries). Full start is pi_n. For unequal d, two labelled singleton starts already have distinct instantaneous removal-to-empty rates, proving failure of strong lumpability.

The audit implements exact rational recursive coupling and a signed tree flow, checks every allowed edge strictly positive and every row/column identity for sample n and clock lists. It is a sanity check for the constructive sufficiency, not a converse for fixed holding generators.
