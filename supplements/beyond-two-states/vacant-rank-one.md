# A full obstruction for rank-one vacant matrices

Use the definitions in [low ranks](low-rank-and-symmetry.md). If \(\operatorname{rank}C\le1\), a nonzero pair of boundaries requires \(b\ne0\) and \(C=r\ell/b\), since \(Cr=r,\ell C=\ell\). (Rank zero forces both boundaries zero.) Put \(g=G/b\), let \(u_0=1\), and let \(u_n=g(I_n)\) for a run \(I_n\) of length \(n\ge1\). Then
\[
g(A)=\prod_{\text{occupied runs }J\subset A} u_{|J|}.
\]
For \(b<0\), \(g\) is bounded above; repeating any word with \(g>1\) would violate that bound, and \(h=b(1-g)\le0\). For \(b>0\) we require \(Lg\le0\). The proof below uses the product form and the rational series \(U(x)=\sum_{n\ge0}u_n x^n=\ell(I-xM)^{-1}r/b\). The entries of \(M\) may have arbitrary signs.

## Positivity, including singular and harmonic cases

Two words separated by a gap long enough that no single jump interacts with both (three vacant sites suffice) have the product rule for generator terms as well:
\[
L g(A\sqcup B)=g(B)Lg(A)+g(A)Lg(B).
\]
We translate one word to set the gap. If some value is negative, two copies of that word force its drift to be zero, and putting that word beside an arbitrary configuration forces all drifts to vanish.

In this harmonic case, \(I_1,I_2\) give \(u_2=u_1+(u_1-1)/(2\lambda)\) and \(u_3=u_2+(u_2-u_1)/\lambda\). Compare intervals of lengths \(i,j\) with one vacant site between them to a gap of at least three. The recoveries are identical. At the inner ends, the two births which extended separate runs now join the runs; hence
\[
2u_{i+j+1}=u_{i+1}u_j+u_i u_{j+1},\qquad i,j\ge1.
\]
Taking \(i=j=1\) gives \(u_3=u_1u_2\), and the three scalar equations imply
\[
u_1=1\quad\text{or}\quad u_1=\frac{\lambda+1}{\lambda(2\lambda+1)}.
\]
In the first case \(u_2=1\); in the second \(u_2=1/(2\lambda^2)\). The relation with \(i=1\) proves positivity of all \(u_n\) by recursion in both cases, contradicting the initial negative value. Thus \(g\) is nonnegative. At a zero of \(g\) all terms of \(Lg\) are nonnegative; successive recoveries then lead to \(g(\emptyset)=0\), impossible. All \(u_n\) are strictly positive.

## The circular test

Suppose \(g(A)<1\) for some \(A\), and let \(k\) be the first index with \(u_k<1\). We show that for each \(n\ge k\),
\[
u_{2n+1}<u_n^2. \tag{R}
\]
On a circle of length \(n+1\), define \(g_{\rm circ}\) as the product of the run values whenever there is a vacancy. Define its all-occupied value to be \(u_n\). For the circle of length two, opposite directed neighbor edges are counted with their multiplicities, just as in the projection of the line.

For a word with at least one vacancy, repeat its period \(m\) times on the line, starting at a vacant site, and leave the exterior empty. Divide its drift by its strictly positive value. Each local move changes only the touched runs, so the divided drift is \(m\) times the sum of the rates times their local relative increments for one period, plus a bounded error from the two cut ends. The same per-period sum is the circular divided drift unless the circle has just one vacancy. In that case the line births at each copy of that vacancy would join two distinct length-\(n\) runs (relative multiplier \(u_{2n+1}/u_n^2\)), while the circular births fill the circle (multiplier \(u_n/u_n=1\)). If \(u_{2n+1}\ge u_n^2\), the circular drift is therefore nonpositive even there. In the full state every deletion gives value \(u_n\), so its drift is zero. The empty state has no jumps.

Every state on the finite circle has a recovery path to the empty state, whose value is one. A superharmonic function with empty value one is at least one everywhere: if it had a smaller global minimum, each positively rated successor of the minimizing state would attain the same minimum. But a single run of length \(k\) is a proper state on this circle and has value \(u_k<1\). This proves (R).

## Dominant coefficients of a positive rational series

A single run on the line gives the inequality
\[
\sum_{i=0}^{n-1}u_i u_{n-1-i}+2\lambda u_{n+1}\le(n+2\lambda)u_n,\qquad n\ge1. \tag{I}
\]
For \(n\ge2\), the two end recoveries in particular give
\((n+2\lambda)u_n\ge2u_{n-1}\). Summing (I) gives
\[
U(x)^2\le U'(x)+\frac{2\lambda}{x}(U(x)-1)
-\frac{2\lambda}{x^2}(U(x)-1-u_1 x).
\]
The positive rational series has a finite positive radius \(1/\theta\): it is analytic near zero, and if it had no poles it would be a polynomial, whereas every coefficient is positive. Some pole has modulus \(1/\theta\); the triangle inequality \(|U(xe^{ia})|\le U(x)\) forces a pole on the positive radius and bounds the order of every pole on the circle by its order there. The displayed inequality forces order one (otherwise the squared pole outruns the differentiated pole). If \(U(x)\sim A/(1-\theta x)\), then \(0<A\le\theta\) by comparison of leading coefficients.

Write \(v_m=u_{m-1}/\theta^m\), \(m\ge1\). Partial fractions show
\[
v_m=F(z^m)+O(\tau^m),\quad 0<\tau<1,
\]
where \(z\) is the tuple of distinct unit-modulus phases of the dominant poles, \(K\) is the compact group generated by \(z\), and \(F(x)=\sum_\xi c_\xi x_\xi\) is a continuous trigonometric sum on \(K\). Any polynomial factors at smaller moduli are absorbed by increasing \(\tau<1\). Conjugate poles give a real function, positivity gives \(F\ge0\) on \(K\), and the coefficient at phase one gives \(0<\int_K F=A/\theta\le1\) for normalized Haar measure. Nonconstant coordinate characters have mean zero. The positive powers of \(z\), even after dropping any initial finite segment, are dense in \(K\), by recurrence of powers in a compact group.

Now (I), after dropping the positive birth term and rescaling, implies \(F*F\le F\), with
\((F*F)(x)=\int_K F(y)F(xy^{-1})\,dy\). Indeed, for \(m=n+1\), average \(\sum_{j=1}^{m-1}v_jv_{m-j}/m\). The exponentially small errors give \(O(1/m)\). In the dominant terms, two distinct phases average to \(O(1/m)\) by the geometric-series bound; equal phases give the terms \(c_\xi^2 z_\xi^m\) of \(F*F(z^m)\) (up to \(O(1/m)\)). The right hand side of the rescaled (I) divided by \(m\) is \(F(z^m)+O(1/m)\). Passing to subsequences gives the claim.

The nonempty open set \(S=\{F>0\}\) is a semigroup: if \(x,y\in S\), then \((F*F)(xy)>0\) by continuity near \(x\). In a compact group such an open semigroup is an open subgroup. To see this here, choose \(x\in S\) and a symmetric open identity neighborhood \(V\) with \(xV\subset S\). Some positive power \(x^j\) lies in \(V\) by compactness; then \(x^jV\subset S\) contains the identity. A symmetric neighborhood of the identity within \(S\) generates an open subgroup \(H\subset S\). Its index is finite by compactness; the group \(K\) is abelian, so each \(s\in S\) has a power in \(H\), giving \(s^{-1}\in S\). Thus \(S\) is an open subgroup, also closed. If it were proper, \(z\) would project to a generator of its nontrivial finite quotient of order \(d\ge2\). For \(m\equiv 1\bmod d\), then \(v_m=O(\tau^m)\) and \(v_{m-1}\) is bounded below away from zero, since \(F\) has a positive minimum on the compact set \(S\). This contradicts the end-recovery bound \(v_m\ge2v_{m-1}/(\theta(m-1+2\lambda))\). Hence \(F\) is positive everywhere.

Inequality (R) gives \(v_{2m}<v_m^2\) for \(m\ge k+1\), so \(F(x^2)\le F(x)^2\) on \(K\). Iterating the latter inequality at any \(x\) with \(F(x)<1\) would contradict the positive minimum of \(F\). Thus \(F\ge1\), and its mean at most one gives \(F=1\).

## Final contradiction

Now \(v_m=1+O(\tau^m)\); (R) forces \(v_m>1\) for \(m\ge k+1\), since a value at most one strictly decreases under dyadic iteration and then tends to zero. In particular \(\theta^{k+1}<u_k<1\). For \(1\le m\le k\), \(u_{m-1}\ge1\) and \(\theta<1\) give \(v_m>1\) as well.

Consider the local divided drift per period of the repeated word \(1^n0\), which must be nonpositive by the same long-repetition argument. For \(m=n+1\) it is
\[
\frac{1}{v_m}\sum_{j=1}^{m-1}v_j v_{m-j}-(m-1)
+2\lambda\left(\frac{v_{2m}}{v_m^2}-1\right).
\]
The recovery inside a run splits it, the only gap birth joins two runs, and all cut-end errors disappear in the per-period limit. Write \(v_j=1+\delta_j\), \(0<\delta_j=O(\tau^j)\).
The recovery sum becomes \(2\sum_{j\ge1}\delta_j+o(1)\) after subtracting \(m-1\) and dividing as above: the convolution of the errors is \(O(m\tau^m)\), and so is \((m-1)(v_m-1)\). The birth term tends to zero. The result is strictly positive for sufficiently large \(m\), a contradiction. No such \(u_k\) exists and \(h\le0\) everywhere.
