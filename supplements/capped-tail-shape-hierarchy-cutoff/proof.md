# The cutoff deficit is no faster exponentially than a one-seed tail

Use the notation and homogeneous-cycle approximation of
[the pair-star comparison](../capped-tail-pair-star-inequality/proof.md).
Let X_t start from one occupied site, and write
`u(t)=P(|X_t|=1)`, `ell(t)=P(t<tau<infinity)` for the eventual
extinction time tau. For an arbitrary nonnegative summable
translation-invariant directed kernel (including the zero kernel)
and unit recovery, we show
```
 limsup_(t→infty) [-log log(r/r_t)]/t
       <= gamma_* := lim_(t→infty) [-log u(t)]/t
                   = lim_(t→infty) [-log ell(t)]/t .
```
In particular the single-seed exponent exists, and computable
finite shape generators give a convergent sequence of upper
bounds on gamma_* (the finite coefficient systems are exact for
a fixed kernel; for arbitrary infinite inputs their effective
computability depends on the representation of the rates).
There is no corresponding lower bound on the bulk exponent
here. Denote the positive cutoff deficit by Delta_t=log(r/r_t);
the statement concerns -log Delta_t, not log r_t itself.

## 1. The normalized pattern inequality at arbitrary orders

On a finite directed cycle let q_A be the probability of the exact terminal pattern A
and put p_A=q_A/q_empty, so p_empty=1. Then for any finite A
and any i not in A,
```
                     p_(A+i) >= p_A p_i .
```
For A empty this is equality. Condition on all sites outside
A+i vacant, and apply conditional association (van den Berg–
Häggström–Kahn Thm 3.3, as in the pair-star theorem) to the
increasing events of all A occupied and of i occupied. Their
joint probability has numerator p_(A+i); the sum of pattern
weights in the conditioning event is sum_(B subset A)
(p_B+p_(B+i)). Multiplication and canceling the
terms indexed by B=A gives
```
 p_(A+i) sum_(B proper subset A) p_B
                         >= p_A sum_(B proper subset A) p_(B+i).
```
Induction and the positive empty term prove the assertion.
We never condition on all A occupied when invoking association.

## 2. A finite closed system modulo translation

Choose a finite translation-class family S of nonempty
configurations on the line, containing the singleton class.
Represent each by its minimum-zero finite set. Consider the
line chain of shape classes (not the finite cycle), killed
on leaving S or hitting the empty set. Let Q be its generator,
including the complete holding rate q(A) of the original process
on the diagonal. A flip changes size, so cannot return to the
same shape class. For B≠A its jump rate Q_(A,B) is the sum of
the original flip rates from representative A to any translate
of B. This definition includes births and recoveries; no rate
into excluded states is reassigned. For finite n large enough,
all shapes in S embed in the cycle as distinct translation
orbits, each with n elements. Indeed n>2R+2 for a common bound
R for diameters ensures the wrap-around gap from the last to
first site exceeds each other consecutive gap; hence there
is a unique minimum-zero normalization on each such orbit.
The singleton has n-element orbit as well.

Births into A from smaller footprints in S on the large cycle
have rates at least their line counterparts: any line birth
transition between two classes in S can be translated so its
target A is the chosen representative of its class; the source
becomes a distinct translating representative, with the arrow
rate to the target at least the line rate by folding.
Conversely, for purposes of the lower bound extra folded
arrows may be dropped. Recovery sources of one larger shape
are translates of the finitely many supersets A+k in S.
For each such class B, the number of oriented transitions
from a fixed B to any A translate equals the number into
fixed A from B translates. This follows from translation (each
ordered edge orbit contributes one to each, since both endpoints
have free translation action). The same counting with rates
holds for line translations, or directly on the large cycle.
If line supersets translating from B could wrap, they still
embed distinctly for all sufficiently large n because all
relevant offsets are in a fixed finite range (A and each
B have bounded diameter, and A is nonempty). Thus the exact
line off-diagonal entries of Q transpose give terms present
in the cycle forward equation for p_A. The negative diagonal
of the cycle's exact generator is no worse than the line
one: when A embeds, deleting self-arrows and folding some
arrows into its occupied sites only removes effective births.
For each i∈A, summing compact internal offsets simply
identifies additional sites as occupied, never new ones.

The exact normalization by empty contributes
`-|A| kappa_n p_A`, plus the k outside A terms
`p_(A+k) - kappa_n p_A` for outgoing recoveries from supersets.
Every such difference is nonnegative by §1. For the selected
supersets in S keep the positive term p_(A+k), paying another
`-kappa_n p_A` once for each kept outside site k.
Birth source terms are positive. A fixed finite constant C_S
therefore gives the finite system
```
                  U' >= Q^T U - C_S kappa_n U,
```
where U collects p_A. The large-cycle estimates for
kappa_n(1) and int_1^t kappa_n from the pair-star comparison
are uniform in n. The same integrating factor therefore
proves, componentwise,
```
     kappa_n(T) >= c_S (e^((T-1)Q))_(singleton,singleton),
                   T>=1.
```
The constant c_S is positive independent of n and T.

## 3. Exponents and passage to true roots

Let u_S(t)=(e^(tQ))_(singleton,singleton) be the probability
the restricted shape chain returns to the singleton class
at time t without killing. The function u_S is positive
and supermultiplicative, because at the intermediate time
the class is again the singleton. The same argument applies
to u(t) in the true chain by translation. Both are bounded
below by exp(-bt) (do not leave the initial singleton).
For each such function the continuous-time Fekete argument
applies: write t=ms+r, 0<=r<s, and bound the last part below
by e^(-bs); hence the exponential limit exists and is the
infimum of -log u(s)/s, or analogously for u_S.
Denote the restricted limit by gamma_S.
If desired one may compute gamma_S from the irreducible
component containing singleton, retaining the *original*
killing rate on the diagonal when excluding states: any
path that leaves this component cannot contribute to a
singleton return. The component is a finite transient
Metzler system, so its principal eigenvalue is -gamma_S
and the diagonal transition probability has positive
leading coefficient (or use bounds via the Perron vector).
Transience follows because any exact configuration has
a uniformly positive finite-time chance for its present
particles to recover without births while staying in or
exiting the finite family, eventually absorbing or killing.
For finitely many shapes take the smallest positive chance.

Integrate the inequality for kappa_n between T and T+1
and pass n→infinity at each fixed T. Then
```
 Delta_T >= log(r_(T+1)/r_T)
          >= c_S int_T^(T+1) u_S(t-1) dt.
```
Since u_S(t+s)>=u_S(t)e^(-bs), this is bounded below by
a positive constant times u_S(T-1). Thus the bulk limsup
exponent is at most gamma_S. Choose nested exhaustive
families (e.g. all shapes of diameter <=R, at least the
singleton). On every finite time interval a path from
one seed has finitely many flips a.s. under the summable
bound, so its shape family is finite; u_S(s)↑u(s) for
each fixed s. Consequently
```
 inf_S gamma_S = inf_S inf_(s>0) [-log u_S(s)]/s
               = inf_(s>0) [-log u(s)]/s = gamma_*.
```
No uniform semigroup coefficients in S are used.

Finally the last transition to the empty state is a unit
recovery from a singleton. Hence `ell(t)=int_t^infinity u(s) ds`
by the compensator of that single absorption event. Lower
bound this integral by a constant times u(t) using
supermultiplicativity on [t,t+1]. For gamma_*>0 the
exponential limit of u gives `u(s)<=e^(-(gamma_* - epsilon)s)`
for all sufficiently large s, so the reverse exponent
inequality for ell follows by integration and epsilon↓0.
For gamma_*=0 it follows from ell(t)<=1 instead.
This completes the comparison for all summable kernels.
