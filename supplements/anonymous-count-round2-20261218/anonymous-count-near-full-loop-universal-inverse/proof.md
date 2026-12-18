# The near-full down–up filter transfer is always invertible

Consider an abstract one-site subset process on n≥3 sites. Deleting occupied site i has rate d_i>0 independent of the subset; each vacant site can be activated at any strictly positive set-dependent rate when some site remains occupied. Empty is absorbing. No pair additivity, symmetry, genericity, or equal-hold assumption is needed for the following transfer statement.

Start and end at count n−1 and observe one down then one up, optionally with arbitrary finite prescribed pre-jump and final holding intervals. The resulting n-by-n nonnegative unnormalized filtering transfer on missing-site labels is **always invertible**. Consequently it maps any two distinct initial posterior rows to distinct endpoint rows after normalization, and preserves that distinction under an arbitrarily long sequence of such same observed loops, regardless of their holding durations. In a directed additive pair model, for every fixed positive removal-clock list, outside finitely many rate hyperplanes even the predictions of the next visible hold differ after all such common suffixes from two attainable warm histories. No exact fixed finite count suffix exists on that generic class, with no exceptional prescribed common positive hold to avoid.

## 1. A signless row-balanced matrix hidden in the rate products

Ignore the positive diagonal holding factors in the n−1 layer, which cannot affect invertibility. At the intermediate count n−2, write p_ij=p_ji>0 for the exponential of its holding factor when the missing set is {i,j}. Let f_ij>0 denote the activation rate of i from precisely that state; f_ij need not equal f_ji. In missing-site row coordinates i and column coordinates j, the raw transfer K has
```
K_ij = d_j p_ij f_ij     for j≠i,
K_ii = sum_(j≠i) d_j p_ij f_ji.
```
The down from row i removes j. An up restoring i gives endpoint j; an up restoring j returns to i. Therefore L=diag(d_i) K has positive off-diagonal entries and its diagonal satisfies
```
L_ii = sum_(j≠i) L_ji.
```
All diagonal entries are positive. Transpose and row-scale: L^T = D(I+P), where D is its positive diagonal and P is row-stochastic, with zero diagonal and strictly positive off-diagonals. If P v=−v, select an index i maximizing |v_i|. Equality in the triangle inequality for v_i=−sum_(j≠i)P_ij v_j forces every j≠i to equal exactly −v_i (including their moduli; this argument works also for complex coordinates). Choose two other distinct indices j,k, possible since n≥3. Applying the same argument at j forces v_k=−v_j=v_i, contradicting v_k=−v_i unless v_i=0. Thus −1 is not an eigenvalue, and every factor is invertible. This fails for n=2, where the down reaches the empty absorbing state and the loop itself cannot occur.

## 2. Uniform-in-durations nonerasure on a generic directed slice

Suppose the q_i, total exit rates of near-full states missing i, are pairwise distinct. Start at full and let the first down produce the fixed missing-site row proportional to d_i. Compare two warm histories with different positive holds before a further down, then the same positive intermediate hold and an up, so both end immediately upon return to count n−1 at the same chosen absolute time. Adjust the pre-first-down full waiting interval to keep that total time fixed and positive. The distinct near-full holding intervals tilt the first-down row by exp(-q_i t) differently. The remainder common down–up transfer is invertible by Section 1, so the two warm posteriors at that same time are distinct. Append any prescribed common sequence of count-one-step-down/up loops with any positive holds. Its transfer remains an invertible product; normalization cannot make originally nonproportional probability rows proportional. Since each q_i is distinct, different near-full rows give different exponential mixtures for the next no-count-jump tail at some positive requested duration. This shows genuine observable memory with arbitrary long common tails and the same absolute times, even after fixing all the appended holds to any single h>0.

For directed additive activation, q_i=sum_(j≠i)d_j + sum_(j≠i)a_ji. The column-sum coefficients differ for distinct i, so pairwise distinctness holds outside finitely many proper affine hyperplanes on every fixed d slice. For arbitrary set-dependent activation, the same reasoning needs just the stated q_i condition. Without this condition the conclusion from invertible transfer is only hidden posterior separation; an anonymous prediction may not see it. In particular a strongly lumpable model has hidden alternatives at a fixed count the observer need never resolve.

## 3. Consequence on equal-holding unequal-clock pair slices

This additional subsection uses the standard strict two-loop history identity, which we give here. Assume q(S) depends only on |S| and activation is additive directed pair with positive weights. Set dbar=(sum d_i)/n, x_i=d_i−dbar, reciprocal pair sum B=a_ij+a_ji common (forced by equal singleton and doubleton holdings), and Z_ij=a_ij−B/2. Then Z is skew with row sums −x_i, since d_i+sum_j a_ij is common. The incoming totals are (n−1)B/2+x_i. If G_i=sum_(j≠i)d_j f_ji at zero intermediate wait, K gives (d K)_i=2d_i G_i. Thus starting after the first down with row d, taking one extra down–up loop tilts missing-site weight by G_i. The probability of the future all-down sequence is a positive fixed constant times the posterior mean of 1/d_i, since the rates of total exits in those layers are common. Its increase after that one extra loop has sign −sum_i x_i G_i. Direct expansion gives, up to an additive constant,
```
G_i = -x_i²-(n−2)B x_i/2 -(Z x)_i;
sum_i x_i G_i = -sum_i x_i³ -(n−2)B sum_i x_i²/2.
```
For nonzero x, let m=−min x_i and u=m/(n−1). Summing (x_i+m)(x_i−u)²≥0 and using sum x_i²≥n m u gives sum x_i³≥−(m−u)sum x_i². Strict positivity of the weights implies m<(n−1)B/2 via skew row sums, so the displayed signed sum is strictly negative. The first two all-down predictions from d and dK thus differ.

Since within-layer holdings cancel as common scalars, write r_l=(d K^l phi)/(d K^l 1), where phi is the all-down future column. If r_l were eventually constant c, then d K^l(phi−c1)=0 on an entire integer tail. The characteristic recurrence of K has nonzero constant coefficient by universal invertibility (Section 1), forcing these zeros backwards to l=0 and contradicting r_0≠r_1. Therefore arbitrarily late consecutive r_l differ. Their two histories after l versus l+1 loops can share the last l loops and all their positive prescribed timings, at the same absolute time, by placing the extra early loop within the pre-suffix time budget using a shorter positive full initial wait. The two histories have distinct future all-down predictions. This removes a genericity proviso on the **entire** strictly positive equal-holding unequal-clock additive pair slice, not a claims about other parameter conventions.

The audit checks the exact balance identity for rational positive clocks/activation rates and arbitrary rational attenuation factors p_ij. It also verifies exact invertibility in many small cases; the proof itself is all n.
