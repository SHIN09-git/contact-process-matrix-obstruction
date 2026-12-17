# Mixing, finite signed word rank, and rare two-sided conditioning

## 1. Finite rank upgrades ordinary mixing to a uniform relative bound

Let a stationary finite-alphabet sequence have word probabilities
p(W). Suppose its cylinder Hankel array p(UV) has finite real rank,
and it is mixing in the ordinary shift sense: for every pair of
fixed cylinder events their separated joint probabilities converge
to their product. Then there are constants C<∞, 0<θ<1 such that
for every gap of length n and all words U,V of arbitrary lengths,
\[
|p(U *^n V)-p(U)p(V)|\le C\theta^n p(U)p(V).
\tag{1}
\]
Here a star sums over the alphabet, and the constants depend on
the process, not on the probabilities of the two words. No
nonnegative hidden realization is hypothesized.

Construct a minimal real realization p(W)=ℓT_Wr by the Hankel
column construction described in [the earlier note](../upper-law-hankel/proof.md).
The finite-dimensional row and column spans are full. Let
S=Σ_b T_b, and Π=rℓ. Probability consistency under summing a last
symbol and stationarity under summing a first symbol give
Sr=r, ℓS=ℓ by the corresponding spans. Also ℓr=p(empty)=1.
Consequently Π²=Π and SΠ=ΠS=Π.

Fix spanning basis rows ℓT_{U_i} and columns T_{V_j}r.
Ordinary mixing on this finite collection says each pairing
\[
\ell T_{U_i}(S^n-\Pi)T_{V_j}r
=p(U_i *^n V_j)-p(U_i)p(V_j)
\]
tends to zero. The two basis changes are invertible, so S^n→Π
in operator norm. Since (S−Π)^n=S^n−Π for n≥1, every eigenvalue
of S−Π has modulus less than one. Its finite Jordan form gives
||S^n−Π||≤K θ^n for some θ<1, with any polynomial factors
absorbed by increasing θ strictly above the spectral radius.
The case n=0 may be included by increasing K.

Crucially, for arbitrary U, the basis evaluations of ℓT_U are
p(UV_j)∈[0,p(U)], which bounds its norm by K_1 p(U) in fixed
coordinates. Similarly ||T_Vr||≤K_2 p(V) using p(U_i V)≤p(V):
V occurs at a position depending on |U_i| and stationarity makes
its probability p(V) there. These are bounds on actual cylinder
probabilities, not sign constraints on the matrices. Thus
(1) follows by multiplying the three norm bounds. If p(U)=0
or p(V)=0 every term vanishes. Summation extends (1) to any
events specified in the finite intervals on the two sides; in
particular this is exponential relative (ψ-)mixing.

## 2. Two vacant flanks cannot force a fixed interior event to disappear

Let E_L,E_R be positive-probability events specified in two finite
intervals respectively to the left and right of a middle interval
I. Leave at least L unconstrained coordinates on each side of I.
Take any event F on I with p(F)>0 and write ε=Cθ^L<1.
Apply (1) once to E_L and F, then to E_L∩F and E_R (the union
of the first two intervals can be represented by an event on
its enclosing interval). The numerator lies between
(1−ε)^2 and (1+ε)^2 times P(E_L)P(F)P(E_R).
Applying (1) directly to E_L and E_R bounds their joint
probability between (1−ε) and (1+ε) times their product.
Thus, uniformly in the lengths of the two exterior intervals
and the rarity of their conditions,
\[
\frac{(1-\epsilon)^2}{1+\epsilon}
\le\frac{\mathbb P(F\mid E_L\cap E_R)}{\mathbb P(F)}
\le\frac{(1+\epsilon)^2}{1-\epsilon}.
\tag{2}
\]
The exterior joint event is positive by the lower bound.
The same bounds hold after summing cylinder events to impose
only some specified coordinates in each interval.
These conclusions use ordinary mixing, not just ergodicity.

## 3. Application on the abstract line

For the supercritical abstract symmetric nearest-neighbor contact
process on the integer lattice, its upper law is an equivariant
measurable function of the graphical clocks on negative times:
group at each site its recovery process and all its outgoing
arrow processes. These groups are iid over sites. The law is
therefore spatially mixing: approximate fixed events of the
factor in probability by finite-coordinate events of the
underlying iid process, whose far translates are independent.
The upper law has positive one-site occupation.

By [Bethuelsen–Forsström (2026), Theorem 2.6(b)](https://doi.org/10.1016/j.spa.2025.104831),
for every fixed finite interval [-L,L], the conditional probability
that it is entirely vacant, given that [-m,-L-1] and [L+1,m] are
vacant, tends to one as m tends to infinity. This is for the
stationary law and the supercritical regime; it is not a statement
about a finite absorbing chain. If the word Hankel rank were
finite, choose L so that ε in (2) is at most 1/2 and then fix
L as m increases. Take F to be the occupation of 0 so that the
two gaps have length L. Equation (2) bounds its conditional
probability below by p(F)/6>0 uniformly in m>L, whereas the
published result forces it to zero. This is a contradiction.

The ordinary word rank is therefore infinite; the invertible
two-symbol change to avoidance words from the
[previous proof](../upper-law-hankel/proof.md) gives the same for
the avoidance rank. This argument does not rely on the generator
obstruction for general bounded-below padded certificates, and
does not verify or replace that broader obstruction. It does not
imply an infinite rank result for contiguous-interval moments
alone, an explicit threshold or physical propagation conclusion,
or a result about thin-line marginals of a higher-dimensional
process. The comparison uses a published result; novelty priority
and external review of this short argument are not claimed.
