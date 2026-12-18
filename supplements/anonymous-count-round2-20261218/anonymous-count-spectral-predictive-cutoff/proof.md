# A logistic long-hold cutoff for three-site visible prediction

Take the abstract three-site occupancy model with unit removal clocks, positive symmetric edge weights a>c>b on edges 12,23,13, and no spontaneous addition. Start from singleton 1 or from singleton 3. Repeatedly observe one up and one down between counts one and two, with middle hold h at count two and lower hold (h+u)/2 on each side, u=log(a/c)/(a-c). Adjacent lower intervals are joined; predictions take place at the cut at the end of the last loop. For every h each finite history has positive density. We study a deterministic observation sequence, not typical random observations.

Write x=c-b, y=a-b, eta=(y-x)/2>0, v_1=1+a+b, v_2=1+a+c, v_3=1+c+b, A=exp(-u x/2), B=exp(-u y/2), and
```
delta=A²-b/c>0,  W=b/sqrt(ac)+A B,  R=W/delta .
```
For h→infinity and any nonnegative integer k=k(h) such that
```
delta exp(-x h) k - eta h  →  s in R ,
```
the predicting posterior from singleton 1 converges to the point mass at 1, while the predicting posterior from singleton 3 converges to
```
[ R exp(s) e_1 + e_3 ]/[ 1+R exp(s) ] .
```
For a prescribed future censor length v>0, the difference in no-visible-jump predictions (from 1 minus from 3) therefore tends to
```
[exp(-v_1 v)-exp(-v_3 v)]/[1+R exp(s)] .
```
In this valid observation family the cutoff center is asymptotic to eta h exp(x h)/delta loops, and its window width is exp(x h)/delta loops. The extra h does not follow directly from the inverse eigenvalue gap: it comes from the vanishing initial projection of singleton 3 on the leading mode. All parameters a,c,b remain fixed.

## 1. Exact transfer and uniform small terms

Write t=exp(-x h), z=exp(-y h). Summing all two-jump labelled routes, removing the common route factor a exp(-u v_1) exp(-h(3+a+c+2b))=c exp(-u v_3) exp(-h(3+a+c+2b)), gives the following full unnormalized transfer in order (1,3,2):
```
M = [ 1+(b/a) z,    (b/sqrt(ac)) sqrt(t z),   A sqrt(t) ]
    [ (b/sqrt(ac)) sqrt(t z), 1+(b/c) t,      B sqrt(z) ]
    [ A sqrt(t),             B sqrt(z), A² t+B² z ].
```
For example each doubleton D contributes an outer product of its endpoint indicators weighted by the lower holds, with the scalar edge weight of D times exp(-h q_D); q_12=2+c+b, q_23=2+a+b, q_13=2+a+c. Thus M is symmetric nonnegative definite and strictly positive entrywise. The top eigenvector can be chosen positive by the Rayleigh principle. There are two eigenvalues tending to one and a third tending to zero.

For lambda near one their Schur equation is the eigenvalue equation for the upper-left two-by-two block plus the outer product of (A sqrt(t), B sqrt(z)) divided by lambda-A²t-B²z. Initially this gives lambda=1+O(t) by the bound on that effective matrix. The diagonal entries are then 1+A²t+O(t²+z) and 1+(b/c)t+O(z), and the off-diagonal is (W+O(t)) sqrt(t z). The diagonal gap is at least delta t/2 for h sufficiently large: u=(log a-log c)/(a-c) is less than 1/c, whereas log(c/b)/(c-b)>1/c, so exp(-u x)>b/c. A real symmetric two-by-two matrix with diagonal gap D>0 changes either diagonal eigenvalue by at most the off-diagonal square divided by D (use the explicit square root). Thus the true near-one eigenvalues have expansions
```
lambda_1=1+A²t+O(t²+z),
lambda_2=1+(b/c)t+O(t²+z).
```
To assign branches, continuous Schur determinants at lambda=1+t w converge after division by t² to (w-A²)(w-b/c), and each disjoint bracket contains one root for h large. Consequently
```
log(lambda_1/lambda_2)=delta t+O(t²+z).
```
If k satisfies the scaling in the result, then k=O(h/t) and k(t²+z)=O(h(t+z/t))=o(1).

## 2. Hidden endpoint posterior as a two-mode balance

Let psi_j be normalized eigenvectors in the original singleton labels. Choose psi_1 strictly positive and orient psi_2 so its third coordinate is positive. The Schur equation gives psi_1→e_1 and psi_2→e_3; the discarded middle coordinate is bounded by a constant times sqrt(t) from the eliminated equation. More precisely its second effective coordinate gives
```
psi_1(3)/psi_1(1)
 = [(W+O(t)) sqrt(t z)]/[delta t+O(t²+z)]
 = R exp(-eta h)(1+o(1)).
```
This estimate does not require any leading approximation of psi_2(1). For prior 3, divide the unnormalized posterior row of M^k by lambda_2^k. Its leading two modes are
```
(lambda_1/lambda_2)^k psi_1(3) psi_1^T + psi_2(3) psi_2^T.
```
The omitted term tends to zero in norm since (lambda_3/lambda_2)^k→0 (lambda_3≥0 with lambda_3→0, k→infinity). The assumed scaling and the uniform logarithm estimate show the first multiplier tends to R exp(s), and the second to one. The row sum tends to 1+R exp(s). Dividing by it gives the stated posterior. From prior 1, instead divide by lambda_1^k; the second and third terms tend to zero because k log(lambda_1/lambda_2)=eta h+s+o(1)→infinity. Normalizing gives a point mass at 1. The event of no visible jump through v has probability exp(-v_i v) from singleton i. This finishes the cutoff proof.

For fixed s, rounding k to the nearest feasible integer changes delta t k by at most delta t and thus does not affect the limit. The sign of the prediction difference in the displayed result is intentional: v_1>v_3. The numerical check is only a precision-stable illustration with one rational-edge instance; the asymptotic theorem is analytic.
