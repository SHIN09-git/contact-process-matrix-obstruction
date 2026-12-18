# Exact cap contraction in a finite first-event observation law

Work with a fixed finite abstract labeled subset model, all vertices initially occupied, positive site removal rates ρ_i and directed activation rates λ_ij≥0. Let P_t be the observation law of the full labeled first-removal fractions U conditioned on the configuration being empty at fixed cap t>0. Its density p_t is continuous on the closed cube by the finite prescribed-time matrix expression and continuous extension to ties. Normalize the vacancy-plus-U numerator by (t^n∏ρ_i) and call it F_t(U), so p_t=F_t/Z_t with Z_t=∫F_t. Let R=Σ_i ρ_i.

For any 0<t≤T put r=t/T and u_0=1−r. Then, for all U in the fraction cube,

    F_t(U) = p_T(u_0·1+r U)/p_T(u_0·1).

Consequently **one arbitrary positive cap's exact full density determines every shorter cap's normalized law**, and by analyticity it determines the full family at all positive caps. No recovery hazards need be known to perform the ratio. The result is not a claim about sparse/noisy probe sets in general, and it does not identify two matrices which are equivalent at every cap (e.g. exact internal circulations).

## Derivation and equality implication

Stretch the final t interval of the T experiment to fraction coordinates U. Requiring all first removals to lie in that final interval forces no removals before time T−t. Since every site was initially occupied, there can be no actual activation in this period. The initial full configuration contributes exactly exp(−R(T−t)) to the matrix word, and the remaining word is precisely the cap-t numerator with prescribed fractions U. The common T^n∏ρ factor has already been removed, so the product identity is

    F_T(u_0·1+r U)= exp(−R(T−t)) F_t(U).

At U=0 all prescribed removals are simultaneous at the beginning of the virtual window, and the process remains empty afterward; F_t(0)=1 by the continuous matrix expression. Dividing the two conditional density evaluations proves the formula and cancels both the initial factor and Z_T. Equality of probability laws at T gives equality of their continuous density versions because they agree almost everywhere; therefore it gives equality of F_t for every t≤T. For every fixed U the normalized numerator is entire in the cap parameter t: on each chronological chamber it is a finite product of exponentials with gap lengths proportional to t, and chamber boundary cases follow by the simultaneous commuting maps. The identity theorem yields equality of F_t for all t>0, and integration normalizes. The converse is immediate.

This strengthens the scope of the [public all-cap matrix-word equivalence test](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/b80d56246bceda9f1fafaf5279acbb8f52b545b1/supplements/capped-first-recovery-finite-graph-exact-equivalence): for exact full fixed-cap laws its all-cap equivalence decision also decides equality at any single specified positive cap, though the input algorithm still works from graph rates rather than finitely sampled observations.

## Exactly what finite probes and filtered samples can do

If an inverse method needs finitely many exact density ratios relative to virtual all-zero at t, the same ratios are obtained by probing p_T only at the affine images u_0·1+r U and at the virtual diagonal. Thus the separated-clock finite single-cap inverse that requires sufficiently small t can be applied at **any specified original T>0**, by selecting a sufficiently small virtual t≤T. This is an exact re-expression of its particular probe set, not a global claim that arbitrary finite probes identify the law. Very short virtual windows may amplify measurement error or be rarely sampled.

From actual cap-conditioned draws, accept those with all first events after time T−t, and rescale the accepted fractions by the same affine map. The accepted observations have distribution exactly P_t. Indeed the change of variable contributes r^n, and integrating the product identity shows acceptance probability

    a(T,t)=r^n exp(−R(T−t)) Z_t/Z_T
          =exp(−R(T−t)) Pr(empty at t)/Pr(empty at T).

For fixed T, small t gives a(T,t)∼ const·t^n, since Z_t→1 and ∏ρ_i>0. This is the sampling cost of that filtering method; no general optimality versus using the entire T data is claimed. For two models with acceptance probabilities a_0,a_1 the squared Hellinger distance between their full T laws is at least √(a_0 a_1) times the squared Hellinger distance between the virtual t laws. This is the positive contribution of the common acceptance subcube to the Hellinger partition identity; Bernoulli acceptance and rejected observations can carry additional information.

Finally p_T(v·1)/p_T(0)=exp(−R T v) determines the dimensionless product RT from a single full law. If absolute clock units are unknown, simultaneous rescaling of all rates and reciprocal time leaves the observation law unchanged; the contraction does not break that invariance. Exact reconstruction at longer caps uses an analytic determination argument only, not stable extrapolation under perturbations.
