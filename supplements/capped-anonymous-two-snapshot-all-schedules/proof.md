# Any two distinct positive snapshot times are generically locally sufficient

For the finite directed occupancy model with positive removal clocks, strictly positive off-diagonal weights as the generic parameter region, known n and full initial occupancy, observe the occupied subsets at fixed 0<t1<t2 under one common within-path anonymization. The exact two-snapshot law has full differential rank n² generically **for every fixed such schedule**. This applies unconditionally and, for any tail time T>t2, with vacancy at T conditioned on. The proof also yields the minimax RMS Theta(N^(-1/2)) over a sufficiently small regular neighborhood, in the respective independent-sample experiment. One snapshot is insufficient for n>=2; this remains a local, not a global, identification result.

## Factor separation at zero directed weights

Write X,R,Y,Z for patterns 00,01,10,11. At the boundary of zero activation weights, before conditional normalization, the generating polynomial factors as product of linear forms L_i=l_i X+m_i Y+k_i Z in the removal clocks, with
[
 l_i=1-e^{-r_i t_1},\quad m_i=e^{-r_i t_1}-e^{-r_i t_2},\quad
 k_i=e^{-r_i t_2}-\mathbf 1_{\mathrm{cond}} e^{-r_i T}.
]
(The last term is absent unconditionally.) Any three distinct clocks give independent forms. These coefficients are the integrals of `r_i exp(-r_i u)` over the three ordered disjoint death-time intervals [0,t1], [t1,t2], and [t2,T] or [t2,infinity]. For three distinct r, the evaluation determinant of `exp(-r_i u_j)` at ordered distinct u has constant nonzero sign. Indeed three exponentials with distinct exponents are a Chebyshev system: multiply a putative linear combination by the exponential of its slowest slope and apply Rolle's theorem, twice if needed, to bound its number of zeros by two. Sign constancy follows by continuity on the connected ordered-u region. Multilinearity and integration then give a nonzero determinant of the interval-integral matrix after multiplying by the positive r_i factors. The integrand is bounded and integrable even for the unbounded last interval. A single L changes projectively with r, since l/m, a ratio of integrals on two disjoint ordered intervals of `exp(-r u)`, is strictly increasing by comparing their log derivatives (the corresponding exponentially tilted means of u). Thus the individual clock differentials can be isolated on one form's hyperplane.

An edge derivative at zero weights has the pair form `B_uv product_(i outside {u,v})L_i`, with B_uv at most linear in R. At an intersection L_u=L_v=0, all other edge and clock derivative terms vanish, as does the contribution from differentiating the success normalizer. The two weight directions are isolated there if their constant and R coefficients in the two pair polynomials are linearly independent. The rest of the proof shows a nonzero determinant witness for **every schedule**. The determinant is analytic in the pair clocks if cross-product coordinates are used for their intersection, so positivity-neighborhood genericity of the finite set of required pair noncollisions then follows. After edges have been isolated, single-factor evaluation forces all clock directions to vanish. A nonzero analytic Jacobian minor at that boundary witness remains nonzero at nearby strictly positive weights. On a sufficiently small regular neighborhood, a nonsingular choice of finite probability coordinates gives a smooth local inverse; empirical frequencies and clipping to the neighborhood give the RMS upper bound. The finite observation law has fixed support within the strictly positive parameter region (unreachable patterns are identically zero), and the positive coordinates are bounded away from zero with bounded derivatives on a small compact neighborhood, so Hellinger distance is at most a constant times parameter distance. Two nearby interior parameter points at distance proportional to N^(-1/2) then give the matching minimax lower bound on that neighborhood.

## A fast-slow witness with explicit asymptotic signs

Set source clock a at u and target clock b at v in B_uv, holding b>0 fixed and taking a→infinity. Let `Y=-k_v<0` and `Z0=m_v>0` fixed. Parameterize the pair intersection by `Z=Z0-l_v X/k_v` and solve L_u=0. Then `X~(-Y)e^(-a t1)` and Z→Z0, since the fast form's l_u→1, m_u~e^(-a t1), k_u=O(e^(-a t2)). Define `eta_b=1-e^(-b(T-t2))` in the conditioned case, otherwise eta_b=1; analogous eta_a tends to one. We write the pair coefficients as B_(uv,0), B_(uv,R).

The first-activation derivative is obtained by weighting the source's presence at tau, the target's earlier removal, and the difference between a fresh activation at tau and its original continuation. For tau<t1, at the pair intersection the same cancellation applies in the two observation settings: the integrand is `X² (1-e^(-a tau))(e^(b tau)-1)` with no R part. For t1<tau<t2 it is
[
 S_a(\tau)e^{-b(t_2-\tau)}
 \big[(1-e^{-bt_1})(\eta_b R-X)
      +(e^{-bt_1}-e^{-b\tau})(\eta_b Z-Y)\big],
]
where `S_a(tau)=Y(e^(-a tau)-e^(-a t2))+Z(e^(-a t2)-1_cond e^(-a T))`. Conditional activations after t2 only lose endpoint successes; their integrand at the intersection is
`e^(-bT)(1-e^(-b(T-tau)))(e^(-a tau)-e^(-aT)) Z²`.
All three formulas follow from the independent first-tick paths in the single effective activation derivative: when a target survives to the second snapshot it must then remove before T, if applicable; an activation still occupied at T subtracts its original accepted mass. These formulas do not require the clocks to be bounded away from each other except at the selected witness.

For the forward edge u→v, the middle integral dominates both coefficients. Using `S_a(tau)=Y e^(-a tau)+O(e^(-a t2))`, Taylor expansion of its fixed slow factors at t1 gives
[
 B_{uv,0}\sim Y b e^{-bt_2}(\eta_b Z0-Y)\,\frac{e^{-at_1}}{a^2},\qquad
 B_{uv,R}\sim Y e^{-b(t_2-t_1)}(1-e^{-bt_1})\eta_b\,\frac{e^{-at_1}}{a}.
]
For the constant coefficient the 00 contribution contains X=O(e^(-a t1)) and is negligible, while e^(-bt1)−e^(-b tau) vanishes linearly at t1. Early contribution is O(X²) and the optional late contribution is O(e^(-a t2)); both are negligible. The two asymptotic constants are nonzero.

For the reverse edge v→u, swap a and b in the rate roles, keeping the same pair-intersection coordinates. The middle integral's R coefficient is concentrated at tau=t2 and equals asymptotically `Z0 k_v/a>0`, using `S_b(t2)=Z k_v`, and eta_a,1−e^(-a t1)→1. The constant coefficient is O(e^(-a t1)/a): in the middle integral both X and e^(-a t1)−e^(-a tau) are O(e^(-a t1)); the early integral is O(X² e^(a t1)/a), and the optional late integral is O(e^(-aT)). These endpoint asymptotics use only direct integration of e^(-a x), x e^(-a x), and Taylor remainders bounded by a constant times x² on a fixed compact interval. In particular the two terms in the determinant have orders
[
 B_{uv,0} B_{vu,R}\asymp e^{-at_1}/a^3\quad\text{with a nonzero leading coefficient},\qquad
 B_{vu,0} B_{uv,R}=O(e^{-2at_1}/a^2).
]
They cannot cancel for sufficiently large a. This proves the required witness for every fixed schedule in either observation convention. Analyticity now proves the claimed generic rank, and the count law of a single snapshot has only n free coordinates.

## Replay scope

The audit independently checks the earlier exact equal-spacing examples with an explicit rational bound on ln 2 in both conventions; the general schedule and all-n claims use the asymptotic inequalities proved above. No estimate here is uniform as the snapshot separation tends to zero or as model clocks approach an exceptional set.
