# Explicit logarithmic-accuracy finite-state approximants to the classical renewal witness

The [all-finite-state obstruction](../finite-state-exclusion/proof.md)
rules out global exact generator certification, while the
[approximation construction](../finite-state-approximation-and-testing/proof.md)
shows arbitrary fixed occupation caps can be passed. Here is a
quantitative construction for **\(\lambda>2\)**, using the explicit
classical Holley–Liggett renewal witness rather than the unknown
upper invariant law. It uses only \(m\) hidden transfer states.

Choose \(2<\lambda'<\lambda\), and put \(q=2/\lambda'<1\) and
\(a=1/(2\lambda')\). The original
[Holley–Liggett witness](https://doi.org/10.1214/aop/1176995567)
is the avoidance probability \(g_*(A)\) of a stationary renewal
law, satisfying \(L_{\lambda'}g_*\le0\).
As recorded in [Konno §2.2.1, Lemmas 2.2.3–2.2.4](https://www.math.kobe-u.ac.jp/publications/rlm03.pdf#page=39),
its inter-renewal gap \(D\) has tail
\[
F(n)=\mathbb P(D\ge n)=\mathsf C_{n-1}/(2\lambda')^{\,n-1},
\quad n\ge1,
\]
where \(\mathsf C_j\) are the Catalan numbers. In particular
\(a\le F(n+1)/F(n)\le q\) at all positive \(n\).

## 1. Discrete moment matching and hidden states

Let \(J_m\) be the \(m\times m\) symmetric tridiagonal matrix with
diagonal \(1,2,\ldots,2\) and adjacent entries one.
It is positive definite (its leading principal determinants
are one), irreducible, and has largest eigenvalue strictly less
than four by the row-sum Perron bound with a strict endpoint
inequality. For normalized eigenvectors \(v_j\), set
\[
\theta_j=\lambda_j(J_m)/(2\lambda')\in(0,q),\qquad
w_j=|(v_j)_0|^2,\quad \sum_jw_j=1 .
\]
Weights are positive: a zero first coordinate would force each
next coordinate to vanish. Choose a renewal-gap geometric mixture
with tail
\[
F_m(n)=\sum_j w_j \theta_j^{\,n-1}.
\]
The Dyck two-step transition count for the infinite tridiagonal
\(J\) gives \((J^k)_{00}=\mathsf C_k\).
Truncation at \(m\) leaves this entry unchanged for \(k<2m\):
a walk from zero hitting index \(m\) and returning needs at least
\(2m\) steps. Thus \(F_m(n)=F(n)\) for \(1\le n\le2m\).
All ratios \(F_m(n+1)/F_m(n)\) are at most \(q\).

The stationary geometric-mixture renewal process has an explicit
\(m\)-state transfer realization. At a step, hidden state \(j\)
emits a zero with probability \(\theta_j\) and stays in that
state. Otherwise it emits a one and chooses a new state with
weights \(w_k\). The two emitting matrices and stationary row are
\[
T_0=\operatorname{diag}(\theta_j),\qquad
(T_1)_{jk}=(1-\theta_j)w_k,\qquad
\pi_j=\frac{w_j/(1-\theta_j)}{\sum_i w_i/(1-\theta_i)} .
\]
Their sum is stochastic and fixes the all-ones column and the
row \(\pi\). Its avoidance \(g_m\) is an exact padded matrix
product using \(C=T_0+T_1,\ M=T_0\).

## 2. A stationary coupling with exponential accuracy

An integer age \(b\ge0\) since the last renewal resets to zero
at the next step with probability \(1-F(b+2)/F(b+1)\),
and otherwise increments by one. The same statement holds for
\(F_m\). These two reset probabilities are equal for
\(b\le2m-2\), and both are at least \(1-q\).

Couple the two age chains by the same uniform random variable
at each step. If ages disagree, they both reset with probability
at least \(1-q\). If the ages agree, they cannot separate before
age \(2m-1\), and the conditional probability of separation
at any common age is at most \(q\). Starting both at zero,
each age is at least \(s\) with probability at most \(q^s\)
(no reset in the last \(s\) steps). Thus for the disagreement
probability \(b_t\) one has
\[
b_{t+1}\le q\,b_t+q^{2m}.
\]
The uniform age tails give a stationary coupling by taking a
subsequential limit of time-averaged joint laws on the countable
pair space. Each marginal has its unique stationary renewal
age law by the uniform reset probability. Renewal bits are the
age-zero indicators, so in the resulting coupling their per-site
disagreement probability is at most
\(\epsilon_m=q^{2m}/(1-q)\).

For any set \(A\) of \(k\) sites, the avoidance error is at most
\(k\epsilon_m\) by the union bound. It is also at most \(q^k\),
since each renewal law has conditional vacancy probability at
most \(q\) given its full past (and hence each avoidance is
at most \(q^k\)). In particular
\[
\sup_{A\ {\rm finite}}|g_m(A)-g_*(A)|
    \le 2m\,q^{2m}/(1-q).
\]
This approximates an explicit renewal witness, not the exact
extinction function of the contact process.

## 3. How many states pass every test at a given occupation cap?

For the classical renewal input, conditional vacancy probability
given the full past is at least \(a\), and renewal probability
at least \(1-q\), from its gap-tail ratios. The bounds survive
conditioning on partial events in that past. Hence for any
finite \(A\) with \(|A|\le K\) and absent site \(x\),
\[
g_*(A)-g_*(A\cup\{x\})
   =\mu_*(\eta|_A=0,\eta(x)=1)
   \ge (1-q)a^K
\]
by ordering the specified sites from left to right. At the higher
rate \(\lambda\), \(L_\lambda g_*(A)\le
-2(\lambda-\lambda')(1-q)a^K\) on nonempty configurations of
size at most \(K\), by the two end infection edges and
\(L_{\lambda'}g_*(A)\le0\). Passing from \(g_*\) to \(g_m\)
changes this generator evaluation by at most
\(2(1+2\lambda)K(K+1)\epsilon_m\). So it is sufficient to choose
\[
q^{2m}<
\frac{(\lambda-\lambda')(1-q)^2 a^K}
     {(1+2\lambda)K(K+1)} .
\tag{*}
\]
The resulting \(g_m\) is strictly below one at any singleton,
equals one at the empty state, and satisfies the strict
generator sign on **every** nonempty set of at most \(K\)
sites, no matter how large its gaps are.
By the [finite-state obstruction](../finite-state-exclusion/proof.md)
it fails somewhere at a larger occupied count.

For fixed \(\lambda',\lambda\), formula (*) is linear in \(K\)
up to a logarithmic term in the number of hidden states.
The refinement is explicit and does not rely on knowing any
finite cylinder of the true upper invariant law. It does not
say that this sufficient state count is optimal, that the
global certificate can be passed, or that any critical rate
is changed.
