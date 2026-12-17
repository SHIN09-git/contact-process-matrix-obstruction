# A first correction to the Catalan high-rate limit

Work on the abstract symmetric nearest-neighbor line, with
unit recoveries and rate λ per directed edge. For finite occupied
A let g(A) denote extinction probability, k=|A|, and
R(A) its number of consecutive occupied runs. Write
\(t=1/(2\lambda)\) and \(u_A=t^{-k}g(A)\), so \(u_\emptyset=1\).
For x outside A let n_A(x) count its occupied neighbors.
The first-step equation is exactly
\[
(R(A)+kt)u_A=
 \sum_{i\in A}u_{A\setminus i}
 +\frac t2\sum_{x\notin A}n_A(x)u_{A\cup x}.
\tag{1}
\]
Indeed the total birth-attempt rate that changes the set is
\(2\lambda R(A)\), and adding or deleting a site changes the
geometric normalization by one factor of t.

## 1. Coefficients with a justified remainder

The leading coefficient \(f_0(A)=\prod_{\text{runs}} C_\ell\) is the
Catalan factorization from
[the earlier high-rate note](../contiguous-hankel-certificates/proof.md).
It equals 1 at the empty set and satisfies
\(R(A) f_0(A)=\sum_{i\in A} f_0(A\setminus i)\)
by Catalan splitting. Define \(f_1(\emptyset)=0\) and, recursively
in k, set
\[
R(A) f_1(A)=\sum_{i\in A}f_1(A\setminus i)
          +\frac12\sum_{x\notin A} n_A(x) f_0(A\cup x)
          -k f_0(A).
\tag{2}
\]
This is not just a formal series identification. The
[Liggett–Steif stochastic domination bound, Theorem 2.1 and §3(a)](https://arxiv.org/pdf/math/0504530#page=9)
gives \(u_A\le4^k\) for λ≥2: its vacancy-product parameter
is 2/λ, and \(t=1/(2\lambda)\). We also have \(\sum_x n_A(x)=2R(A)\).
Subtract the zeroth coefficient in (1) and induct on k.
With \(E_0=0\) and \(E_k=kE_{k-1}+4^{k+1}+k4^k\), one gets
\(|u_A-f_0(A)|\le E_k t\).
Then subtract also (2) times t, and induct again: with
\(F_0=0\) and \(F_k=kF_{k-1}+E_{k+1}+kE_k\),
\[
|u_A-f_0(A)-t f_1(A)|\le F_k t^2 .
\tag{3}
\]
The first induction is available at every fixed cardinality
before the second is used. In both inductions divide by
R(A)≥1 for nonempty A and use the exact birth-weight sum.
These crude constants only assert fixed-cardinality errors.

High-infection expansions for survival are a classical technique:
see e.g.
[Neugebauer–Taraskin, Phys. Rev. E 76, 011119 (2007)](https://doi.org/10.1103/PhysRevE.76.011119).
We use an exact closed all-length coefficient, not Padé
extrapolation; novelty priority is not asserted.

## 2. A run correction and a one-vacancy gap correction

Set \(G(A)=f_1(A)/f_0(A)\). Dividing (2) by f_0, deletion inside
a run of length l at position i gets weight
\(w_{\ell,i}=C_{i-1}C_{\ell-i}/C_\ell\), whose sum over all i in
one run is one. The birth residual is the sum of a run term
\(C_{\ell+1}/C_\ell-\ell\) for each run and a gap term
\[
J_{a,b}=\frac{C_{a+b+1}}{C_aC_b}
        -\frac12\left(\frac{C_{a+1}}{C_a}+\frac{C_{b+1}}{C_b}\right)
\tag{4}
\]
for consecutive runs of lengths a,b separated by exactly
one vacant site. The run term counts two independent ends
(extending a run contributes \(C_{\ell+1}/C_\ell\) at an end,
with weight 1/2). At a single-vacancy gap the two arrows instead
hit the same hole and merge both runs; (4) replaces precisely
their two previous half-weight contributions. Wider gaps need
no correction, even if both outer ends extend into the same
wider gap (their destination sites are distinct).

There are functions \(U_\ell\), \(V_{a,b}\) such that
\(G(A)=\sum_{\rm runs}U_\ell+\sum_{\text{one-vacancy gaps}}V_{a,b}\).
To verify and construct them, set \(U_0=0,\ V_{0,b}=V_{a,0}=0\).
Deleting a site in a given run modifies that run, the at most
two adjacent pairs, and creates one pair between nonempty
fragments separated by the deleted site. The pair at a
preexisting gap keeps only the fragment closest to that gap;
if that fragment is empty, the gap widens and its pair term
is zero. If a singleton vanishes, its old neighboring gaps
do not create a one-vacancy gap (at least three consecutive
sites are then vacant). Thus the run recursion is
\[
U_n=\frac{C_{n+1}}{C_n}-n+
       \sum_{i=1}^n w_{n,i}
          (U_{i-1}+U_{n-i}+V_{i-1,n-i}).
\tag{5}
\]
A pair is affected by deletions in either of its two runs,
with the closest fragment retained, giving
\[
2V_{a,b}=J_{a,b}+
 \sum_{i=1}^a w_{a,i} V_{a-i,b}+
 \sum_{j=1}^b w_{b,j} V_{a,j-1}.
\tag{6}
\]
These recursions are finite by total size. Substituting (5)
and (6) cancels all unchanged contributions from other runs.
It verifies (2) for every finite shape by the uniqueness
of that cardinality recursion. In particular a contiguous
interval has \(f_1([1,n])=C_n U_n\).

## 3. Solve the diagonal generating functions

Let \(C(x)=\sum C_n x^n\), \(D(x)=(C(x)-1)/x=C(x)^2\), and
\[
A(x)=\sum_{n\ge0} C_nU_n x^n,\qquad
B(x,y)=\sum_{a,b\ge1} C_aC_bV_{a,b}x^ay^b.
\]
Multiply (6) by \(C_a C_b\) and use the convolutions in each
coordinate. On the diagonal \(y=x\), summing the source
\(C_a C_b J_{a,b}\) gives \(xD'(x)-(D(x)-1) C(x)\):
the first term of (4) contributes
\(\sum_{m\ge2}(m-1)C_{m+1} x^m=xD'-D+1\), and the
two half terms together subtract \((D-1)(C-1)\).
Hence
\[
B(x,x)=\frac{xD'(x)-(D(x)-1)C(x)}{2-2xC(x)},\qquad
A(x)=\frac{D(x)-1-xC'(x)+xB(x,x)}{1-2xC(x)}
\]
where the second identity is (5). Put \(s=\sqrt{1-4x}=1-2xC(x)\)
as a formal series. Substituting \(C(x)=2/(1+s)\) and
\(x=(1-s^2)/4\) reduces A to
\[
A(x)=-\frac{1}{1+s}+\frac{2}{(1+s)^2}
                      +\frac{4}{(1+s)^3}-\frac1{2s}
     =\tfrac12(-C+C^2+C^3-(1-4x)^{-1/2}).
\]
Since \(C^3=(C^2-C)/x\) and
\([x^n](1-4x)^{-1/2}=\binom{2n}{n}=(n+1)C_n\),
coefficient extraction gives
\[
f_1([1,n])=\tfrac12[C_{n+2}-(n+2)C_n]
\]
for all n≥0, also zero at n=0.

## 4. Consecutive Hankel determinant correction

Let \(H=(C_{i+j})_{0\le i,j\le d}\) and use its unit-diagonal
Dyck Cholesky factorization from
[the earlier note](../contiguous-hankel-certificates/proof.md),
so det H=1. The perturbed normalized Hankel array for the
actual sequence is \(H+tK+O_d(t^2)\), with
\[
 K=\tfrac12(H_2 - D_0 H-H D_0-2H),\qquad
 H_2=(C_{i+j+2})_{i,j},\quad D_0=\operatorname{diag}(0,\ldots,d).
\]
The first determinant variation is \(\operatorname{tr}(H^{-1}K)\).
For \(\operatorname{tr}(H^{-1}H_2)\), use the orthonormal monic
Catalan polynomials in the same note, with tridiagonal
multiplication-by-x matrix J: off-diagonals one, diagonal
1 at index zero and 2 elsewhere. This trace is the sum of
\(\|J e_i\|^2\) for i=0,…,d (on the full polynomial space,
so the last row still retains its step to d+1), namely \(2+6d\).
Cyclic trace gives the two diagonal terms total \(d(d+1)\)
and the last term \(2(d+1)\). Thus the expansion of the
determinant is
\[
1+\tfrac12 d(3-d)t+O_d(t^2).
\]
This is not fixed-rate positivity for all orders; the error
constants depend on the fixed d. No uniform n-to-infinity
passage, asymptotic of the true exponential rate, analytical
radius in t, or estimate of a critical rate is asserted.
