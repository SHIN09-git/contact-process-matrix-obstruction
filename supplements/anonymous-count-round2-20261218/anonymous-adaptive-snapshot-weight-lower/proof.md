# A rare-cell lower bound for sequentially timed anonymous snapshots

Let an abstract finite continuous-time subset process on [n] start full, have positive one-site off-diagonal rates except that empty is absorbing, and depend analytically on p locally independent real parameters. A laboratory design of m snapshots means m readouts of the current cardinality, no intervening labels or events, over a deterministic bounded horizon T. Later snapshot times within a trial may depend on earlier counts and external randomness, and all choices can depend on data from previous independent trials. The model and inference here are purely mathematical. Work locally in a compact ball in an injective labelled chart (or a chamber disjoint from its nonmatching relabellings). All constants may depend on the model, point, n, m and ball; not on T, sample size N or the choice of design.

**Result.** Fix a real beta>0. For each feasible count word c=(c_1,...,c_m), put c_0=n and L(c)=sum_{j=1}^m |c_j-c_(j-1)|. Define
```
A_m(beta)= sum over feasible c with L(c)<2 beta
           binom(m+ceil(beta-L(c)/2)-1,m).
```
If A_m(beta)<p, then every sequential design has local minimax RMS error at least a constant times
```
min(1, 1/(sqrt(N) T^beta)).
```
This is a necessary information bound, not a matching accuracy claim. For m=2 and arbitrary adaptive timing, it gives beta=Omega(p^(1/4)), i.e. Omega(sqrt(n)) for the labelled pair model with p=n^2. If all policies are restricted to using fixed prescribed positive time ratios in each individual trial, with only scale allowed to vary *before* the first observed count, replace the term binom(m+q-1,m) by q, giving beta=Omega(p^(1/3)) for m=2, i.e. Omega(n^(2/3)) for p=n^2. The fixed-ratio conclusion does not apply to selecting among arbitrary ratios based on live observations or trials.

## 1. Normalized corner expansion

Consider a deterministic path of states of the timing policy with fixed realized counts. Write a_j>=0 for the actual successive time gaps on that branch. The analytic function P_theta(c;a) is the probability mass assigned to that word by the branch policy (temporarily condition on external random seeds). It equals the matrix product of layer-to-layer blocks of exp(a_j Q_theta), with full start and final summation. This equality for an adaptive policy follows by conditioning successively: on that branch the chosen next a_j is a deterministic function of already observed counts, and the Markov rule transitions from the preceding hidden state using exactly that a_j. All count words that leave empty or have out-of-range symbols are identically impossible; others are called feasible.

Let ell_j=|c_j-c_(j-1)|. Each matrix exponential block has factor a_j^ell_j, since every less-degree power of Q has zero corresponding block (each Q factor can change the count by at most one). This yields
```
P_theta(c;a)=(product_j a_j^ell_j) F_theta(c;a),
```
with F analytic near the closed nonnegative timing corner, uniformly in the compact parameter ball. F_theta(c;0)>0: choose at each gap any monotone labelled path of ell_j steps between its count layers; directions are allowed until empty, and no positive jump from empty is required. Its rate product in the leading block coefficient is positive, with denominator ell_j!. Other paths contributing to that coefficient are monotone as well, so no cancellation; when ell_j=0 its coefficient is identity. Shrinking a design-independent T_0 therefore gives uniform positive lower bound on each F throughout [0,T_0]^m. This also covers exactly zero gaps: if the branch changes count through a zero gap it has identically zero mass; otherwise take 0^0=1.

## 2. Same low-weight coefficients, all policies at once

For each feasible c with L<2 beta match the coefficients of F through total integer order strictly less than q_real=beta-L/2; no matching is imposed for other cells. The number of included monomials is binom(m+ceil(q_real)-1,m). Fix a center theta_0 and small rho>0; the continuous map from its p-dimensional ball sphere to the A_m(beta) real coefficients has an antipodal pair theta_± at distance 2 rho by Borsuk–Ulam. The point pair does not depend on the policy. Within a ball chosen disjoint from relabelled copies, the distance also gives the corresponding quotient lower bound, or use a fixed chart if no symmetries are being removed.

On every possible observed branch, the analytic remainders and their first parameter derivatives are uniformly bounded; by the mean value theorem after subtracting each parameter's requisite Taylor polynomial,
```
|F_+(c;a)-F_-(c;a)| <= C rho T^ceil(beta-L/2)   if L<2 beta,
                       C rho                       otherwise.
```
Here T bounds each gap individually and all cells are finite. Multiplying the common monomial and comparing square roots using the positive lower bound on F gives
```
(sqrt(P_+(c;a))-sqrt(P_-(c;a)))^2 <= C rho^2 T^(2 beta).
```
In a deterministic adaptive policy the gaps on this branch have the same values under both parameters, since they are specified by the same observed count word. Summing over finitely many words gives Hellinger-squared at most C rho² T^(2 beta), with no restriction on the policy. Randomized policies are handled by revealing common external seeds independently of the parameter and then averaging the squared Hellinger distances. Discarding seeds is data processing. Any design with fewer than m reads is emulated by padding zero-gap reads.

For sequentially adaptive choices across independent trials, condition on the common observed history when comparing the two conditional next-trial kernels. Hellinger affinity of each conditional kernel is at least 1-C rho² T^(2 beta) uniformly. Iterating the affinity integral gives a joint affinity at least (1-C rho² T^(2 beta))^N, so total variation is bounded away from one if rho is a sufficiently small multiple of min(rho_0, 1/(sqrt(N) T^beta)). Two-point testing then gives the asserted risk rate throughout the ball.

## 3. Counting and a restricted timing refinement

For every L the number of feasible words with that value is at most 2^m binom(L+m-1,m-1): count words are determined by nonnegative absolute increments summing to L and their signs (some signs are counted more than once at zero). Thus A_m(beta)=O_m((1+beta)^(2m)). For fixed ratios a_j=t b_j (positive b_j known and common to all branches), each F(c;t b) is a one-variable analytic function, so it suffices to match ceil(beta-L/2) coefficients for that cell. The analogous count is O_m((1+beta)^(m+1)); the same proof handles random schedules that vary only the scale t, with arbitrary across-trial adaptivity. Choosing a sufficiently small constant in beta proportional to the stated power of p gives the bounds. No tail uniformity in growing n/m is asserted: the statements describe necessary short-time powers for each model size. Complete continuous paths and many-grid experiments are not the experiments considered here.
