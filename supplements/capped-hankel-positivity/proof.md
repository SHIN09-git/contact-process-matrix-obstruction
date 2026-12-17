# The first Hankel jet of the unrestricted finite-cap sequence

Fix a total rate L>0 and any normalized nearest-neighbor direction
split p in [0,1]. Let a_n(T) be the unrestricted extinction
probability from a full n-site interval at cap T, and a_0=1.
Put A_n(T)=a_n(T)/T^n for n>=0. For a fixed integer shift s>=0
and increasing nonnegative row and column lists
i_0<...<i_(d-1), j_0<...<j_(d-1), write

    H(T)=det [A_(s+i_a+j_b)(T)]_(a,b=0,...,d-1).

Define the explicit numbers C_n=2 zeta(2n+2)(L/pi_math^2)^(n+1).
Then for d>=2 the first nonzero power of H is
E=(d-1)(s+1)+sum_{a=0}^{d-2} i_a+sum_{b=0}^{d-2} j_b,
with strictly positive leading coefficient

    D=det [C_(s+i_a+j_b)]_(a,b=0,...,d-2).

The d=1 case just has constant term one. For the actual
probabilities a_n the degree increases by
d s+sum_a i_a+sum_b j_b without changing the leading
coefficient. In particular for consecutive lists 0..d-1
the normalized leading order is (d-1)(s+d-1).
For each fixed minor strict positivity holds for sufficiently
small positive T. The cutoff is **not uniform in the
orders or shifts**, and in particular no conclusion that
all minors are positive for one common T interval follows.

## 1. Formal localization and one extra recovery

In a finite padded segment J, use the connected-arrow
decomposition from [the short-time polymer proof](../capped-time-polymer/proof.md),
with the initially occupied sites occupying a contiguous interval I.
Condition on at least one recovery at every site in I.
Recoveries outside I are unconditioned. At each occupied site
the factor for k>=1 recovery marks is T^k/[k!(exp(T)-1)],
of order k-1 at zero; at any exterior vacant site the
factor for k>=0 is exp(-T)T^k/k!, of order k. After extracting
the common zero-arrow factor, each nonzero marked edge costs
at least one power of T. Components of the arrow graph
factor both for the true extinction event and for extinction
with **no effective birth anywhere**. Denote the latter
probability by q_n(T) after passage to the unrestricted line,
and q_0=1. The common factors of the two finite-volume
probabilities cancel in their logarithmic ratio.

For a nontrivial connected arrow component S the difference
of its two activities is of order at least |S|, not just
|S|-1. Indeed it requires both (i) a connected graph on S,
hence at least |S|-1 arrow marks, and (ii) at least one
effective birth followed by a recovery at that same site,
since the final state is vacant. For a site initially occupied,
an effective birth there first requires a recovery to vacant
and then another recovery after the birth; its recovery
weight has at least one extra power beyond the conditioned
minimum. At a site initially vacant any recovery after an
effective birth is already one power beyond the unconditioned
zero minimum. The difference is exactly zero on components
with exclusively initially vacant sites. These arguments hold
term by term in the sums over arrow/recovery counts, so no
sign or cancellation assumption is required for the bound.

Formally expand the log of the gas of disjoint connected
components (each component has positive order at T=0).
Every contributing log term is a connected cluster under
overlap. In the difference of the two logs, each product
difference contains at least one component-activity difference.
If the union of a cluster is S, its order is at least
1+sum_j(|S_j|-1)>=|S|, since a connected overlap ordering
shows |S|<=1+sum_j(|S_j|-1). The nonempty union is a
consecutive interval because every component uses nearest
neighbor edges. The contribution at given order depends
only on the finite relative geometry and which sites
in its union are initially occupied. An all-vacant union
has no difference contribution.

For clarity this formal comparison computes true unrestricted
Taylor jets. The finite padded generator powers from the
given initial interval stabilize through any prescribed
order once the empty padding exceeds that order: each
off-diagonal birth changes support by at most one spatial
step and all contributing diagonals then have the same local
rates. The Taylor series on finite intervals has a uniform
positive radius for fixed initial n and L. Indeed a reachable
state after k generator factors has at most n+k occupied
sites, with absolute row sum at most 2(1+L)(n+k); division
by k! bounds the Taylor coefficient by a geometric factor
times a fixed-degree polynomial in k. The finite laws
converge on the real time interval to the true unrestricted
law by the time-ordered arrow-path bound to the padding edge.
Thus stabilization and dominated convergence identify the
unrestricted Taylor coefficients, including all those after
normalization by the n compulsory deaths. The no-effective-birth
formula below also stabilizes once both outgoing neighbors
are represented. One can take J sufficiently large for
each coefficient before using the finite formal expansion.

At degree m in the difference of logs every cluster union
has length k<=m. If n>=m-1, an all-occupied union of length
k has n-k+1 placements (possibly zero at the boundary n=k-1);
a partly occupied union intersecting only one of the two
interfaces has a single placement for each choice of side
and number of occupied sites from 1 to k-1. All these
choices are possible since k-1<=n. A union using initial
vacancies on *both* sides would have length at least n+2,
so it cannot occur at this order. The sum of all the
coefficients is therefore affine in n for n>=m-1.
This proves, with formal series alpha,beta independent of n,

    log(A_n/(q_n/T^n))
       = n alpha(T)+beta(T)+O(T^(n+2)),

coefficientwise for each fixed n>=1. Alpha and beta have
zero constant and linear terms, since no activity difference
starts below degree 2. For n=0 the same inequality of
jets through degree n+1 holds trivially. Only finitely many
jet orders are used for any chosen minor, and alpha,beta
may be taken as polynomials truncated beyond them.

## 2. Exact endpoint jet of the no-birth subevent

The genuine no-effective-birth unrestricted probability at
n>=1 is

    q_n/T^n = <v_T, K_T^(n-1) v_T>,
    K_T(u,w) = exp[-T(u+w)/2 - LT|u-w|/2],
    v_T(u) = K_T(u,0).

This follows by integrating the first recoveries at Tu_i.
The signed holding costs telescope over the internal
edges and combine with the two real outgoing edges to
give equal boundary factors exp(-LT u_1/2), exp(-LT u_n/2);
the exp(-T u_i) factors come from the first recovery densities.
At T=0 the operator is the rank-one integration projection P0.
Write lambda_0(T) for its simple continuation and f_T for
the unit real eigenvector close to the constant 1. For
small T the corresponding eigenprojection and residual
R_T=K_T-lambda_0 f_T tensor f_T are analytic in operator
norm. Put u_T=v_T-<v_T,f_T> f_T and
B_*(T)=<v_T,f_T>^2/lambda_0(T), with B_*(0)=1.

Differentiation at zero gives R_T=T R_1+O(T^2), where
R_1=(I-P0)K'_0(I-P0) has centered kernel -L Q(u,w)/2,
Q(u,w)=|u-w|-m_0(u)-m_0(w)+1/3,
m_0(u)=u^2-u+1/2. Also u_T=T R_1(.,0)+O(T^2).
For the last identity f'_0=(I-P0)K'_0 1; subtract it
from the centered derivative of the kernel column at 0.
The kernel R_1 annihilates constants and on mean-zero
functions is the inverse of the negative Neumann second
derivative times L: differentiating twice gives -L f
and both first derivatives vanish at the ends. Its positive
eigenvalues are L/(pi_math j)^2 on the normalized cosines
sqrt(2) cos(pi_math j u), j>=1. Each such cosine at u=0
equals sqrt(2). By the spectral decomposition, for fixed n>=1,

    <u_T,R_T^(n-1)u_T> = C_n T^(n+1)+O(T^(n+2)),

where for n=1 the middle power is the identity. Dividing
the full scalar partition by lambda_0(T)^n B_*(T)
then gives 1+C_n T^(n+1)+O(T^(n+2)).
For n=0 use q_0=1 and directly differentiate B_* at zero.
Here lambda'_0=-1/2-L/6 and f'_0(0)=1/4-L/12, and
<v_T,f_T>=lambda_0 f_T(0). Thus B_*'(0)=-L/3=-C_0.
The same normalized expansion holds for n=0.

## 3. Extract the first determinant coefficient

Divide A_n(T) by
lambda_0(T)^n B_*(T) exp(n alpha(T)+beta(T)).
By the two preceding sections the result h_n(T) is
1+C_n T^(n+1)+O(T^(n+2)) at each needed n. The normalizing
factors split into row and column factors in the Hankel
matrix and are equal to one at T=0. Hence they do not
change the leading determinant coefficient or degree.

Write the normalized matrix as the all-ones matrix plus E_T.
For each entry of E_T factor T^(s+1+i_a+j_b), leaving
C_(s+i_a+j_b)+O(T). By rank-one multilinearity the determinant
of the sum is det E_T plus the sum of all single-entry
cofactors of E_T with their usual signs. The unique
smallest-degree candidate is the cofactor deleting the
largest row and largest column indices: its degree is
the displayed E and its sign is positive. All other
cofactors have strictly larger degrees, as does det E_T.

The remaining determinant of C is strictly positive:
C_n is a moment sequence of atoms L/(pi_math j)^2 with
positive weights 2L/(pi_math j)^2, j>=1. For an ordered
minor, Cauchy--Binet expresses the determinant as a sum
of products of two generalized Vandermonde determinants
and positive weights. For increasing positive distinct
nodes and increasing exponents each such Vandermonde
determinant is positive. To see nonvanishing, a nonzero
linear combination of k increasing monomials has at most
k-1 distinct positive roots (induct using Rolle after
factoring its lowest power). Its sign is constant on
ordered nodes, and taking nodes t^(k-i) for small t>0
makes the unique lowest power the diagonal permutation
by strict rearrangement, with sign positive. Finite
truncated moment sums thus contain at least one positive
term; passage to the entrywise moment limits preserves
the lower bound given by any fixed selected atom subset.
This proves the leading coefficient.

In addition, by the time analyticity at each positive T
from [the generic-rank proof](../capped-generic-infinite-rank/proof.md),
for **every fixed L>0 and split p**, at most a countable set
of positive times can have a singular finite ordered minor
(the union of their discrete zero sets). Thus the infinite
Hankel rank conclusion no longer needs an exceptional set
of rates; the signs at other times are not determined.

The replay is independent of the connected expansion:
it computes true finite-padded generator jets exactly in
GMP, and the no-birth jets by integrating powers of
linear functions over all ordered recovery simplexes.
In that replay padding M=5 ensures order through 9
after the n compulsory deaths: a path of generator
terms visiting the boundary needs at least M births,
n+M deaths, and one additional diagonal factor to
notice its missing outward edge; visiting beyond it
requires yet another birth. Hence the first possible
difference is beyond n+9.
