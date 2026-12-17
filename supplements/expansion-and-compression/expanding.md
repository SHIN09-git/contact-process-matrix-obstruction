# A simple positive expanding vacancy mode cannot support a certificate

The [original model](../../two_state_obstruction.tex) uses finite infected sets on the line, death rate 1, and birth rate \(\lambda\) per oriented infected-to-vacant edge. Let \(G(W)=\ell N_Wr\), \(h=G(\emptyset)-G\), with fixed padded boundaries; assume \(G\) is bounded below and \(LG\le0\). We may minimize the representation, keeping the scalar series and these conditions unchanged.

**Claim.** In dimension at most three, suppose the spectral radius of \(C\) is \(t>1\), \(t\) is an algebraically simple **positive real** eigenvalue, and \(C/t\) is power bounded. Then no nontrivial certificate exists. This includes a competing semisimple eigenvalue \(-t\). In any finite dimension the claim also holds when all other eigenvalues have modulus \(<t\), using the [strict mixing theorem](../harmonic-and-mixing-vacancy/mixing-vacancy.md) instead of the [power-bounded three-state theorem](../power-bounded-vacancy/proof.md). There is no sign assumption on \(G(\emptyset)\).

## 1. Resolving the leading mode with long independent gaps

Set \(\widehat C=C/t,\ \widehat M=M/t\) and \(\widehat N_0=\widehat C,\ \widehat N_1=\widehat M\). Choose right and left fixed vectors \(u,v\) at eigenvalue 1 of \(\widehat C\), normalized \(vu=1\). Vacancy powers are uniformly bounded and their Cesàro averages tend to \(Q=uv\). In all long-gap arguments below, separate each pair of fragments by its own vacant gap, whose length is independently averaged over a growing list of integers (starting at least two). Scale the original total word value by \(t^{-\text{length}}\), then take the averages. The lower bound on \(G\) contributes zero in the limit, because the mean of \(t^{-\text{length}}\) tends to zero for at least one growing gap. The single-jump drift of a concatenation affects a single fragment, since there are enough intervening vacancies.

For a line configuration \(A\) encoded by a word in an interval \([i,j]\), define two real boundary-sensitive values
\[
a(A)=t^{-j}\ell N_A u,\qquad b(A)=t^i v N_A r.
\]
They are independent of padding/choice of the interval, since \(\ell C=\ell, Cr=r, Cu=tu, vC=tv\). They vanish on the empty set because \(\ell u=0=vr\) (eigenvalues \(1\ne t\)). Under translation by \(z\) they multiply by \(t^{-z},t^z\), respectively. Also define
\[
f(A)=v\widehat N_A u,\qquad f(\emptyset)=1.
\]
This last series is padded by \(\widehat C\) with fixed boundaries at both ends and is translation invariant.

A precise way to do the limiting calculation is to put each fragment into a fixed local interval with one vacant buffer at each end (all its possible jumps now stay within that local interval). For a leftmost fragment in \([i,j]\), the limiting evaluated factor is \(\ell\widehat N_A u=t^{i-1}a(A)\), for a rightmost fragment it is \(v\widehat N_A r=t^{-j-1}b(A)\), and for any middle fragment it is \(f(A)\). The prefactors for the outermost fragments depend only on their fixed local frames, not on their jumps. All the vacant inter-fragment transfers tend to \(Q\) in their independent averages. Dividing out the outer constants therefore gives the following:
- The lower bound on two separated fragments gives \(a(A)b(B)\ge0\). By minimality neither family vanishes identically, so a joint sign flip of \(u,v\) makes both families nonnegative.
- The corresponding drift bound gives \(b(B)La(A)+a(A)Lb(B)\le0\).
- For a middle fragment \(W\) between two outer fragments of positive value, the lower bound gives \(f(W)\ge0\). The drift gives \(Lf(W)+d_{A,B} f(W)\le0\), where \(d_{A,B}=La(A)/a(A)+Lb(B)/b(B)\).
- If \(f(W)>0\), placing \(m\) copies of \(W\) between the same anchors gives \(mLf(W)/f(W)+d_{A,B}\le0\). Letting \(m\to\infty\) gives \(Lf(W)\le0\). Each \(m\) uses a fresh finite number of gaps, so no uniform interchange of these limits is needed.

If \(a\) vanishes on some nonempty state, the first drift inequality with a strictly positive \(b(B)\) forces all its successors to have \(a=0\). Every finite nonempty state can reach any other along births through a containing interval and selective recoveries without going empty. This would make the family identically zero. Thus \(a>0\) on nonempty sets, and similarly for \(b\). At a zero of \(f\), the one-middle-word drift inequality gives \(Lf\le0\), forcing zeros along successive recoveries and contradicting \(f(\emptyset)=1\). Therefore \(f>0\) and \(Lf\le0\) on all states. Its vacancy transfer is power bounded with simple fixed eigenvalue, so the three-state power-bounded theorem gives
\[
f(A)\ge1\quad\text{for all finite }A. \tag{1}
\]
In the strictly dominant case in any dimension use the mixing theorem for exactly this step. Finally the anchor drift inequality yields a finite real \(\kappa\) with \(La\le\kappa a,\ Lb\le-\kappa b\) on nonempty states: take the supremum of \(La/a\), bounded above by \(-Lb(B)/b(B)\) for every fixed nonempty \(B\). At the empty state the inequalities hold automatically.

## 2. The anchor functions cannot vanish at the receding fronts

We prove there is a fixed \(c_a>0\) with
\[
a(A)\ge c_a t^{-\min A},\qquad A\ne\emptyset. \tag{2}
\]
The finite rows \(\ell\widehat N_U\) span by observability. Pad on the left to make the words of one fixed length \(L\); this only multiplies each row by a positive factor \(t^{-k}\). For any suffix word \(V\), the row tests \(\ell\widehat N_U\widehat N_V u\) are nonnegative by the first step. Since \(v\) is a linear combination of these spanning rows and \(v\widehat N_Vu=f(V)\ge1\), their sum is uniformly at least some positive constant.

Start the process from \(A\) and isolate the length-\(L\) cell ending at \(x=\min A\) for the time interval \([0,1]\) by forbidding the four crossing arrows. Its interior is initially nonempty and the left exterior initially empty, hence still empty under isolation. The internal output can be any of the fixed length-\(L\) test words with uniformly positive probability, via births and recoveries within the cell. It is independent of the right exterior under isolation, so the preceding sum bound gives \(\mathbb E_A a(A_1)\ge c\,t^{-x}\). The geometric factor comes exactly from the fixed left endpoint \(i=x-L+1\), since \(a=t^{1-i}\ell\widehat N_{UV}u\). Outside the isolated event the values are nonnegative. As \(La\le\kappa a\), the nonnegative stopped supermartingale \(e^{-\kappa s}a(A_s)\) and Fatou yield (2). No bounded word norm is needed.

By the right-hand argument, using the spanning columns \(\widehat N_U r\), one gets
\[
b(A)\ge c_b t^{\max A}.
\]
Indeed normalize the right endpoint \(j\) and use \(b=t^{j+1}v\widehat N_{VU} r\); the test column sum again dominates the \(f\)-value in (1).

## 3. Survival contradicts one of the tilted bounds

If the certificate were positive anywhere, the original stopped Dynkin argument for \(G\) bounded below would give survival with positive probability from a finite state. Survival then has positive probability from a singleton by graphical additivity: the process from finitely many seeds is the union of their individual processes on the same arrows, and if each dies at finite time so does their union. From a singleton, survival implies unbounded excursions in at least one direction with positive probability, and by reflection each direction has positive probability of being unbounded. A process confined to a fixed finite interval cannot survive forever there: from every contained nonempty state there is a uniform positive probability of clearing the interval without births in the next unit time.

If \(\kappa\ge0\), \(b(A_s)\) is a nonnegative supermartingale, so its supremum over time is finite almost surely by the stopped maximal inequality. But an unbounded right excursion would make it unbounded by (2)'s right-hand counterpart. If \(\kappa\le0\), use \(a\) and an unbounded left excursion instead. These are contradictions in either case. Thus no nontrivial certificate exists.
