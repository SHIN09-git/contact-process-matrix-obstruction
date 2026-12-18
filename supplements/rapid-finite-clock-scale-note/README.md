# Three correction regimes for finite fast–slow transitions

*Mathematical research note; no peer-review status claimed.*

A fixed-time transition in a finite fast–slow chain has a leading exponential rate given by the maximal fast spectral abscissa on the relevant endpoint restriction. We identify its first correction when the fast matrix can be defective. Positive fast resolvent poles turn successive rare jumps into a finite signed graph. Nonnegative cycle costs yield an exact polynomial prefactor, with an absolutely convergent series of feedback schedules at equality. A negative cycle instead gives a stretched-exponential correction, whose exponent is a minimum cycle ratio and whose coefficient is the unique root of a positive finite-matrix crossing.

## 1. Setup and elementary reduction

Write Q(T)=vF+∑_a T^a Q_a, where v=T^{-γ}, γ>0, all slow powers a>0 are fixed reals, and all generators are finite. Parallel elementary off-diagonal jump types may be marked independently. Fix start x, endpoint y, and cap ℓ>0. If y is unreachable in the union support the entry vanishes identically. Otherwise restrict to vertices on some support path from x to y, retaining the original diagonals: every trajectory contributing to the entry stays within this restriction, and exit from it is killing. Put β=α(F), its fast spectral abscissa after restriction.

In accelerated coordinates M_T=Q(T)/v. We shall often write M_T^+=F+E_T after omitting only the slow diagonal, where E_T has elementary off-diagonal terms c_e T^{a_e+γ}. The positive path expansion bounds the original transition between e^{-Cℓ T^{a_min}} times the diagonal-omitted one and the diagonal-omitted one itself. Thus omitting the slow diagonal does not affect any of the equivalents below. No fast diagonal is altered.

There is always the leading logarithmic law
```
v^{-1} log (exp(ℓQ(T)))_xy → ℓ β.
```
For the upper bound, M_T→F. A bounded family of n-dimensional matrices satisfies ||exp(sM)|| ≤ C(1+s^{n−1}) exp(s α(M)): in unitary Schur form a strictly upper-triangular insertion raises the index, hence at most n−1 ordered insertions contribute. For the lower bound take an original fast communicating block attaining β. Enter and leave it along fixed union-support paths in times of order 1/v; their weights are bounded below by positive powers of T, since the accelerated rates on those paths have such bounds. The middle irreducible fast block, normalized by exp(sβ), converges to a positive Perron projection, while choosing no slow jump costs only exp(−O(T^{a_min})). All entry and exit costs vanish on the v-log scale. This argument includes a singleton block.

The key question is what remains after factoring exp(ℓ v β): a polynomial, a mixture of infinitely many equally weighted slow schedules, or another exponential speed?

## 2. Positive fast poles

For a fast-only reachable pair i→j (including the empty path), let h_ij be the largest number of β-critical fast strongly connected components on a fast-only path from i to j. If no such component is accessible on that leg put h_ij=0. We call h>0 legs macro and h=0 legs micro. Nonreachable fast legs are omitted.

The resolvent has positive leading coefficient L_ij:
```
((β+s)I−F)^{-1}_{ij} ∼ L_ij s^{-h_ij},   s↓0.
```
For a macro leg, order the fast components topologically and expand the inverse as a finite sum over component paths. Each critical component has a simple pole with strictly positive rank-one residue on its block, and each other block has a positive inverse at β. Inter-block path matrices are nonnegative, so the largest possible pole has a positive coefficient and cannot cancel. For a micro leg the relevant support contains only strictly subcritical blocks and L_ij is the finite integral of e^{-βs}(exp(sF))_ij over s≥0. Scalar partial fractions consequently give for a macro leg
```
e^{-βs}(exp(sF))_ij ∼ L_ij s^{h_ij−1}/(h_ij−1)!.
```
Other poles have strictly smaller real parts on the relevant fast support. Fast endpoint entries with h=0 decay exponentially after normalization. Both estimates have a global positive-time polynomial (or decaying) bound, using finite dimension and the exact finite Jordan expansion.

## 3. A finite signed schedule graph

A schedule consists of slow marked edges, interspersed with admissible fast legs from x to y. Group each fast leg i→j with the slow edge e=j→u that follows it. Group those marked events on the already endpoint-restricted state set. A cycle here is relevant if the endpoints can enter and leave it along combined paths, which our restriction guarantees: such connector paths can be split into fast-only legs, slow labels, and a terminal fast-only leg. Give the grouped edge i→u weight
```
w_e(γ)=a_e+γ−γ h_ij.
```
The terminal fast leg to y, when it is not followed by a slow edge, has cost γ−γ h. A macro leg has negative amplification −γ(h−1); a micro leg costs γ by being confined to a short fast-time window. Require a schedule to use at least one macro leg. Such schedules exist, since any selected critical fast block lies on a union-support x→y route. For a schedule σ, let k be its slow-edge count, s its number of micro legs, m its number of macro legs, and R the sum of h−1 over macro legs. Its power and coefficient are
```
b_σ=Σ a_e + γs−γR,
C_σ=(∏ c_e)(∏ fast legs L_ij) ℓ^{m−1+R}/(m−1+R)!.
```

### Theorem 1 (polynomial and critical feedback)
If all relevant grouped cycles have nonnegative total weight, the minimum b_* of b_σ is attained and
```
(exp(ℓ Q(T)))_xy ∼ exp(vℓβ) T^{b_*} Σ_{σ:b_σ=b_*} C_σ.
```
Strictly positive cycles leave finitely many minimizing schedules. Zero-cost cycles can yield infinitely many minimizers, with the coefficient sum convergent. If a relevant negative cycle exists, no finite polynomial factor suffices after exp(vℓβ): the ratio against any fixed power T^b tends to infinity.

**Proof.** In the nonnegative off-diagonal Duhamel expansion insert the slow marked rates at ordered times and normalize each fast leg by exp(β v duration). For fixed schedule, change each micro duration to its fast-scaled duration, costing v^{-1}. Each macro duration contributes v^{h−1}, and the limiting simplex integration is a Dirichlet integral of the macro duration powers. Its product of factorials cancels the factorials from the fast asymptotics and leaves C_σ. This gives a fixed term equivalent. All-micro schedules are exponentially negligible: every normalized leg has a uniform e^{-η v duration} bound, also after summing the ordered insertions.

For a general schedule with macro legs, integrate its micros to infinity using the finite resolvent bound and retain the macro simplex volume. If its slow-edge count is k this bounds its normalized weight by C^{k+1} T^{b_σ}/(m−1)!. In the nonnegative case shortest-path reduction on the finite graph augmented by a macro-used flag gives a finite attained b_*. After dividing by T^{b_*}, for schedules with m≥δk the factorial beats the exponential schedule count; otherwise the inequality b_σ ≥ k a_min+γ(k+1−m)−γD m, D=max(h−1), gives a positive linear lower bound for small enough fixed δ. Those terms admit a uniform summable geometric bound for small T. Dominated convergence then completes the coefficient sum. If a reachable negative cycle exists, insert finitely many copies into a reachable schedule; each copy lowers b. For any specified b choose enough copies to force a smaller exponent. Positivity of that particular term gives the claimed divergence. ∎

This theorem simultaneously gives the limiting macro durations within a winning schedule: they have Dirichlet proportions of parameters h_ij. Scaled micros have independent densities proportional to their normalized fast kernels. One must use proportions with the actual total macro duration divided out, since the prelimit sum differs from ℓ by the small total micro duration.

## 4. First stretched correction where feedback is negative

For a grouped edge define its cost c'_e=a_e+γ and reward h_e=h_ij. Let ν be the minimum over grouped directed cycles of ∑ c'_e / ∑ h_e with positive denominator. Simple cycles suffice by decomposition; zero-reward cycles have strictly positive cost. Negative cycle weight in Section 3 is equivalent to ν<γ. All relevant paths are considered in the x→y restriction.

Take grouped weights w_e=c'_e−ν h_e. They have no negative cycle, and at least one zero cycle. Add an auxiliary source with zero arrows to all vertices; let d be its finite shortest-distance potential. Retain exactly the equality edges w_e+d_i−d_u=0. On those terms define the nonnegative matrix
```
C(z)_{iu}=Σ_{retained i→u} c_e L_ij z^{-h_ij}, z>0.
```
Every retained directed cycle includes at least one edge h>0, since its total w is zero. The Perron radius of each positive recurrent block decreases strictly with z and hence so does their finite maximum. It tends to infinity at zero by a retained cycle with positive total h, and to zero at infinity because the h=0 retained subgraph is acyclic. Thus there is one κ>0 for which ρ(C(κ))=1.

### Theorem 2 (first stretched exponential)
If ν<γ, then
```
log (exp(ℓ Q(T)))_xy = ℓ β T^{-γ} + ℓ κ T^{-γ+ν} + o(T^{-γ+ν}).
```

**Proof.** For s>0 use the positive transfer matrix B_T(s)=((β+s)I−F)^{-1} E_T. At s=zT^ν, each grouped term has coefficient c_e L_ij z^{-h_ij} and exponent w_e. Conjugating by diag(T^{-d_i}) eliminates negative exponents and gives limit C(z), hence convergence of radii at each fixed z. If ρ(B_T(s))<1, the Metzler PF inequality implies α(F+E_T)<β+s: otherwise a nonnegative PF vector would satisfy u≤B_T(s)u, contradicting (I−B_T)^{-1}≥0. If the radius is >1, its nonnegative PF vector is a positive sub-solution of F+E_T at β+s, giving spectral abscissa at least β+s; using continuity and a slightly larger s makes it strict. Comparing at fixed z<κ and z>κ brackets α(F+E_T)−β at κ T^ν(1+o(1)). The Schur bound transfers the upper bound to the required entry. For the lower use a winning irreducible block of F+E_T, a positive Perron vector in it, and entrance/exit support paths in accelerated times of order one. The smallest component of the max-normalized Perron vector is bounded below by a positive power of T, by iterating its eigenvalue equation on support paths of bounded length. The normalized loss in the entry lower bound is only polynomial. Since T^{-γ+ν}→∞, all logarithmic polynomial terms disappear. Restore the slow diagonal using the initial comparison. ∎

Complex eigenvalues, defective original fast blocks, and ties across route classes are not excluded here. The displayed limit is logarithmic; smaller diverging scales are not removed by this formula.

## 5. Elementary three-state check

Fast arrows 1→2→3 have original rates c_1 v and c_2 v, with fast diagonal −v on all three states (any missing rate goes to killing). The sole slow arrow 3→1 has original rate u T^a. Remove only its slow diagonal loss at factor 1+o(1). The off-diagonal physical matrix B obeys B^3=η I, η=c_1c_2 u T^{a−2γ}. Exactly,
```
P^+_{13}(ℓ)=e^{-vℓ} c_1 c_2 v² Σ_{k≥0} η^k ℓ^{2+3k}/(2+3k)!.
```
If a>2γ, the k=0 term dominates. If a=2γ, all terms contribute positively to the cap coefficient. If a<2γ, let ξ=η^{1/3}. Filtering the exponential series by cubic roots of unity yields
```
P^+_{13}(ℓ)∼e^{-vℓ} c_1c_2 v² ξ^{-2} e^{ξℓ}/3,
```
since ξ→∞ and the other two modes have real part −ξ/2. The predicted ν=(a+γ)/3, κ=(c_1c_2 u)^{1/3}, gives the same ξ=κ T^{-γ+ν}. This single example shows why a stable leading rate alone is not enough.

## 6. Exact fixture and sources

Run `python3 -B verify.py` (standard library only). The script evaluates the full finite characteristic polynomials of several serial return fixtures and checks a case with two interacting equal-ratio cycles. This is a bounded exact arithmetic consistency check, not a substitute for the general proofs above. No scale classification beyond the fixed finite model is intended.

The approach uses established Perron and singular-perturbation tools; for min-plus eigenvalue methods see Akian, Bapat and Gaubert, [*Min-plus methods in eigenvalue perturbation theory*](https://arxiv.org/abs/math/0402090). For the broader theory of Markov chains with rare transitions, see Freidlin and Koralov, [*Metastable distributions of Markov chains with rare transitions*](https://arxiv.org/abs/1607.07866). The statements here ask a separate fixed-time, specified-endpoint question. We claim no priority for the general tools.
