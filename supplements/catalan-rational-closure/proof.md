# Closure of every fixed-order interval coefficient in the Catalan field

Write \(t=1/(2\lambda)\) in the abstract symmetric nearest-neighbor
line model, and let \(u_A=t^{-|A|}g(A)\), where g is its true
extinction probability. All coefficients below mean fixed-order
asymptotic coefficients, with error justification from
[the finite birth-count argument](../linked-run-expansion/proof.md).
Put \(\mathcal F=\mathbb Q(\sqrt{1-4x})\), viewed on the formal
branch with square root 1 at x=0. The first and second explicit
coefficients in
[the first](../catalan-first-correction/proof.md) and
[second](../catalan-second-correction/proof.md) notes are special
cases of a general algebraic closure theorem.

## 1. Weighted connected observables

Use the raw connected series K of a block of consecutive runs:
the series for the whole shape is the sum over partitions of
its ordered runs into intervals, multiplying K for each block.
The zero-marker factorization proves that order-m K vanishes
when its gap profile \(\mathbf g\) has sum greater than m; see
[the partition version of the argument](../catalan-second-correction/proof.md).
In particular there are finitely many relevant gap profiles
for any fixed m, with at most m+1 runs.

For such a profile sum its connected order-m coefficients over
all positive lengths with weight \(x^{\sum\ell_i}\). We allow a
finite selection of length constraints \(\ell_i=b_i\), \(1\le b_i\le B\),
and multiply by a monomial \(\prod_i\ell_i^{e_i}\) of total
degree at most w (a fixed-length factor just gives a constant).
The theorem is that all of these series, for arbitrary finite
B,w and each fixed m, belong to \(\mathcal F\).
It also gives the same result for the raw (unconnected)
series with any fixed number of runs and fixed gap profile:
expand its interval partitions and distribute the weight and
length constraints to their separate blocks. At order m only
a finite product of orders ≤m can contribute. Taking one run
and no constraint or weight proves the stated contiguous result.

At order 0 only singleton blocks contribute and their length-k
coefficient is \(C_k\). The unconstrained generating function
over positive lengths is \(C(x)-1\in\mathcal F\); multiplying
by powers of length applies powers of \(x\,d/dx\), which
preserve \(\mathcal F\). A fixed-length slice is a monomial
times a rational number. This proves the base for all B,w.

## 2. Death maps give a finite same-order system

Fix m≥1, B,w. Take as unknowns all the above weighted
connected observables at order m for eligible profiles
\(\sum\mathbf g\le m\), constraints in [1,B], and weight
degree ≤w. The set is finite (empty and all-zero coefficients
need not be included). For each unknown, use the usual
first-step coefficient recursion on its corresponding *raw*
shape of \(r\ge1\) runs with that weight and constraints:
\[
r f_m(A)=\sum_{i\in A} f_m(A\setminus i)
        +\tfrac12\sum_{y\notin A} n_A(y) f_{m-1}(A\cup y)
        -|A| f_{m-1}(A).
\tag{1}
\]
Then sum it with those weights. The left side has coefficient
r on the chosen unknown itself. In any other occurrence of
a same-order connected unknown on the left, it is in a proper
partition block and multiplies contributions of other blocks
at order 0. Those blocks must be positive-length single
runs, so their length generating functions are multiples of x.
There are no constant off-diagonal terms on this side.

Each death on the right changes the profile by one of the
bijections in [the second-order note](../catalan-second-correction/proof.md):
a split creates a 1-gap; an endpoint shrink either enlarges
an adjacent gap or preserves all gaps; removal of a singleton
erases or merges gaps. The occupied length of the output
decreases by one, so the term has an overall x factor.
For a free run split, its input length is the sum of the two
new lengths plus one, so replacing its monomial weight preserves
the total degree bound w. For endpoint shrink the input length
is the output length plus one, and for singleton removal
its input weight is constant. If a deleted run had a fixed
length b≤B, shrink changes the output fixed length to b−1;
an interior split enumerates two positive lengths adding to
b−1; singleton removal has no surviving constraint at that
position. All other constraints remain unchanged. Thus the
death mapping never increases B or w. The output profile may
have larger gaps or more runs, but expanding that raw shape
into its connected blocks makes ineligible same-order blocks
zero. Any remaining same-order block is one of the finite
unknowns, multiplied by zeroth-order positive-length
singletons (or by 1 when no run is left over) and the
overall x. The other terms use smaller orders only.

This produces a linear system on the finite set whose
coefficient matrix has value \(\operatorname{diag}(r)\) at
x=0. All its coefficients are in \(\mathcal F\): zeroth-order
weighted singletons and fixed slices are in that field by the
base case, and all combinatorial multiplicities are integers.
In particular its determinant does not vanish identically
and it is invertible both over \(\mathcal F\) and as a formal
power-series matrix at zero.

## 3. Birth sources need only lower-order observables

The other two terms of (1) have lower order \(m-1\). The
\(|A|\) term raises weight degree at most one. Summing a
birth contributes an overall \(x^{-1}\) because the output
occupied length is one higher. It does not introduce unknown
order-m observables. For clarity, the conversions are:
* Extension of one run changes its input length to \(\ell'-1\)
  and imposes output length at least two. A free run weight
  expands as a polynomial in \(\ell'\), and restriction
  \(\ell'\ge2\) comes from subtracting the length-one slice.
  A fixed input length needs only a fixed slice one greater.
  The profile either stays the same or has the particular
  adjacent gap reduced by one.
* At a unit gap one birth merges the two runs. For free
  preimage lengths a,b and merged output length
  \(\ell=a+b+1\ge3\), the summed weight for the two original
  positions is
  \(\sum_{a=1}^{\ell-2} a^p(\ell-1-a)^q\).
  By binomial expansion and Faulhaber's formula this is a
  polynomial in \(\ell\) of degree at most p+q+1 on the
  valid range. Its extension to all output lengths is
  corrected by finitely many fixed small slices.
  If one input length is fixed b, the other is \(\ell-b-1\),
  a polynomial weight restricted to \(\ell\ge b+2\). If both
  are fixed the output length is one known value at most
  \(2B+1\). Other run constraints are unaffected.

Thus all birth source terms are finite linear combinations
of lower-order profile observables using lengths bounded by
a finite enlarged B (e.g. \(2B+2\)) and weight degree at
most w+1. The induction hypothesis is simultaneously for
*all* finite B,w at order m−1, so these sources belong to
\(\mathcal F\); the expansion into connected blocks handles
any ineligible output profile. The field also contains
\(x^{-1}\), and the original coefficient counting ensures
the source is a formal series without a genuine negative
power. The finite invertible system in §2 now proves the
closure at order m for this B,w. Since B,w were arbitrary,
induction proves the theorem.

This proof is constructive at every fixed order, not an
assertion of a polynomial-time bound uniformly in m. It
uses only the finite dimensionality of the symbolic
profile/weight system at a chosen order.

## 4. Individual coefficients have only polynomial size over Catalan

There is also a useful fixed-order bound. Let
\(v_j(A)=f_j(A)/C(A)\), where \(C(A)=\prod C_\ell\)
over its runs. By the Catalan asymptotic
\(C_n\asymp4^n/(n+1)^{3/2}\), for any birth the ratio
\(C(A+y)/C(A)\) is at most \(K(k+1)^{3/2}\) at k=|A|.
In fact extending a run gives ratio ≤4, and bridging two
runs a,b gives the ratio \(C_{a+b+1}/(C_a C_b)\), up to a
constant bounded by \(((a+1)(b+1)/(a+b+2))^{3/2}\).
A birth that creates no adjacency does not occur in the
nearest-neighbor process.

After dividing (1) by \(R(A)C(A)\), the deletion weights
sum to one by Catalan splitting, and
\(\sum_y n_A(y)=2R(A)\). For each j, bound \(\max_{|A|=k}|v_j(A)|\)
by the supremum at k−1 plus
\(K(k+1)^{3/2}\max_{|A'|=k+1}|v_{j-1}(A')|
 + k\max_{|A'|=k}|v_{j-1}(A')|\).
Inducting first on j, summing the k recurrence, with
\(v_0=1\), gives
\[
|f_j(A)|\ \le\ O_j((|A|+1)^{5j/2})\,C(A).
\]
In particular the fixed-j contiguous coefficient series has
radius at least 1/4, regardless of its representation inside
the quadratic field. This does not imply a uniform in j bound,
a convergent series as a function of t, or a uniform
positive-t remainder when the spatial interval grows. No
critical rate, real-world propagation, or external review is
asserted.
