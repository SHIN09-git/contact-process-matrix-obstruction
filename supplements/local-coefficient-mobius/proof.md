# Connected-set extraction and two-magnitude directional terms

Let \(r_T\) be the spatial root of extinction by time T
in the abstract line process, and write \(P(T)=\log(r_T/T)\).
Use the convergent connected-arrow expansion of
[the preceding supplement](../capped-time-polymer/proof.md).
For two distinct positive integer jumps \(u<v\), take
rates \(a,b,c,d\ge0\) for \(+u,-u,+v,-v\), respectively.
Put \(s=a+b,\ t=c+d\), let \(P_0\) have rates
\((s/2,s/2,t/2,t/2)\), and set
\[
  Q=
  \begin{cases}
   (ad-bc)^2/149688,&v=2u,\\[2mm]
   \big((a-b)^2t^2+s^2(c-d)^2\big)/299376,&v\ne2u .
  \end{cases}
\tag{1}
\]
Then
\[
                     P(T)-P_0(T)=Q T^6+O_{s+t}(T^7)
\tag{2}
\]
as T decreases to zero. This differs from the
nearest-neighbor one-magnitude case where the first directional
term is of degree eight. If both magnitude totals are positive,
write \(\eta_1=(a-b)/s,\ \eta_2=(c-d)/t\).
For the double ratio, (1) is
\(s^2t^2(\eta_1-\eta_2)^2/598752\), so the order-six term
vanishes exactly on the common normalized bias line. This
does not state that the true pressures agree there. For others,
(1) is \(s^2t^2(\eta_1^2+\eta_2^2)/299376\).

## 1. Möbius inversion gives an exact finite family for each jet

On a finite vertex set V run the restricted process, retaining
only jumps with both endpoints in V, and let \(A_V(T)\) be its
extinction probability from V by time T. Define
\(F_V(T)=\log(A_V(T)/T^{|V|})\), with \(F_\varnothing=0\).
For a finite set S let its interaction be
\[
  G_S(T)=\sum_{V\subseteq S}(-1)^{|S|-|V|}F_V(T).
\tag{3}
\]
Each \(F_V\) consists of one-site terms and internal directed
rate terms from the prefactor in the connected-arrow formula,
plus the log sum of clusters of polymers. Each such cluster
depends only on the induced graph and rates of its vertex
union U. Taking (3) removes every term with \(U\subsetneq S\),
by the alternating sum over intermediate sets \(U\subseteq V
\subseteq S\). Hence \(G_S\) keeps only terms with exact union S.
It vanishes for a disconnected S, and its coefficient of
order m vanishes when \(|S|>m+1\), since connected clusters
contribute at order at least \(|S|-1\). These statements also
hold for the one-site and rate terms. For sets V whose
induced graph is disconnected, the finite extinction event
factors and gives the same vanishing result directly.

With finite jump range \(D\) the contributing connected sets
of size at most \(m+1\) have span at most \(Dm\).
For each translation class choose the unique representative
with least site zero. Inclusion into a finite n-site interval
gives \(n-\operatorname{span}(S)\) placements when n is
large enough. By the analytic spatial limit in the preceding
supplement the m-th pressure coefficient is exactly
\[
         [T^m]P=\sum_{\substack{\min S=0,\ S\ {\rm connected}\\
                               1\le |S|\le m+1}} [T^m]G_S .
\tag{4}
\]
There is no n-limit to approximate on the right. The connected
sets can be generated without omission by adding a neighbor
to a smaller connected set and renormalizing the least site:
every finite rooted connected graph has a spanning tree and
some leaf can be removed while preserving connectivity.
If some allowed signed rates vanish, one may use the
larger structural graph of allowed jump magnitudes; additional
disconnected-by-positive-rate terms are zero.

For fixed support the coefficients in (4) are polynomials
of total degree at most m in the rates. In the generator action
for an \(\ell\)-site set, a monomial contributing from full
to empty in \(\ell+j\) matrix steps uses at least \(\ell\)
off-diagonal deaths, which carry no rate variables, hence
degree at most j. The constant coefficient of
\(A_V(T)/T^{|V|}\) is one. The formal log operation preserves
the degree bound coefficient by coefficient, since its
products add the associated orders; so do (3) and (4).

## 2. Only finitely many local geometry classes are needed

Divide u,v by their common divisor to get coprime \(A<B\).
This is an isomorphism on the component of zero; equivalently
the finite coefficient extractor on connected sets sees exactly
the rescaled graph. For \(A+B>7\), the neighborhoods relevant
to (4) for \(m\le6\) are identical to those in the abstract
square lattice with its two coordinate jump types, on connected
sets of at most seven sites. To see this, use
\(\pi(x,y)=Ax+By\). The shortest nonzero vector in its kernel
in \(\ell_1\)-length has length \(A+B\). Any two vertices of
such a connected square-lattice set are joined by a path of
at most six edges in the set. Their images cannot coincide.
An additional edge between their images not induced by a
coordinate jump would give a kernel vector of length at most
seven, by subtracting the signed coordinate vector for that
edge. Conversely a line set can be lifted from one root along
a spanning tree, and every remaining edge goes to the
proper coordinate neighbor: a discrepancy would again give
a kernel vector of length at most seven. Thus the induced
graphs and all directed edge labels are preserved in both
directions. The lifts are unique up to translation (once
one vertex is specified all signed edges determine the
coordinates). This is a bijection of the connected set
translation classes used in (4), not an identification of the
infinite systems outside that local coefficient range.

The coprime small classes with \(A+B\le7\) are
\((1,2),(1,3),(1,4),(1,5),(1,6),(2,3),(2,5),(3,4)\).
Use \((3,5)\) as a representative for all others. As
(4) depends on the induced weighted graph only, these nine
finite lists suffice to certify the assertion for arbitrary
u,v.

## 3. The exact certificate

For each of the nine classes the replay computes (4) through
order six using exact rational arithmetic. For all tuples
\((a,b,c,d)\) of nonnegative integers with sum at most six
there are 210 points. At each point it computes \(P-P_0\)
through six and checks that the first five terms vanish
and the sixth equals (1). The constant term is zero.
Both sides are polynomials of total degree at most six,
including after substitution of the symmetric rates.
This grid is unisolvent: evaluate a polynomial expressed
in the products \(\prod_{i=1}^4\binom{x_i}{j_i}\)
in increasing total degree of the grid point. At the point
\((j_1,j_2,j_3,j_4)\) its corresponding product is one, and all
other products of equal or larger total degree vanish.
Thus the finitely checked identities establish (2) for every
real nonnegative rate choice. The audit also includes
a direct backward-generator path increment independent of
the connected-tuple extractor.

For \(v\ne2u\) with \(s,t>0\) the symmetric kernel is the unique
minimizer of the true capped-time pressure among all those
biases for sufficiently small T. Indeed analytic convergence
on a common bounded complex rate neighborhood as in the
preceding supplement gives uniform two-derivative control
of the residual \(O(T^7)\). The Hessian of the leading
quadratic in \((\eta_1,\eta_2)\) is a positive multiple of
the identity, so the full Hessian is positive definite on
the whole real bias square when T is small. Simultaneous
reflection sends \((\eta_1,\eta_2)\) to their negatives,
making the symmetric kernel an exact stationary point.
Strict convexity also gives strict increase along each
nonconstant radial bias direction. For \(v=2u\) the leading
Hessian has rank one, and this argument proves neither a
two-dimensional strict minimizer nor an ordering within
the common bias line. In neither case is there an implication
for the eventual vacancy root or the critical threshold.
