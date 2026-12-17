# Arbitrary finite jumps and asymmetric path memory

We extend
[the nearest-neighbor transfer theorem](../finite-time-transfer/proof.md)
to the abstract line process with any finite-support directed
kernel, unit recoveries, and real nonnegative rates.
Write \(L=\sum_d\lambda_d\), \(J=\sum_d|d|\lambda_d\).
For each fixed \(T>0\), let \(a_n(T)\) denote extinction by T
from a full n-site interval in the unrestricted process, and
write \(r_T=\lim_n a_n(T)^{1/n}\).
We prove
\[
            a_n(T)=r_T^n(C_T+O(\theta_T^n)),
            \qquad C_T>0,\quad 0<\theta_T<1.
\tag{1}
\]
For any fixed finite list of allowed jumps, \(r_T\) is locally
jointly real analytic in positive T and the nonnegative rates,
with a local analytic extension even at coordinates equal to
zero. The constants in (1) are for each fixed T and kernel;
no large-time uniformity is asserted.

## 1. A path transfer with asymmetric widths

Define \(P=\max(\{d>0:\lambda_d>0\}\cup\{0\})\) and
\(Q=\max(\{-d:d<0,\lambda_d>0\}\cup\{0\})\).
Here P is the maximum incoming distance from the left and
Q from the right. Put \(S=P+Q\).
Use the odd/even path spaces and finite reference measures of the
nearest-neighbor proof, with rescaled path time in \([0,1]\).
The local weight \(W(\xi_1,\ldots,\xi_{S+1})\) is the
same time-density formula, centered at \(\xi_{P+1}\), using
incoming hazard
\[
     \sum_{d\ne0}\lambda_d
                   \xi_{P+1-d}(t-)
\]
at each birth and in the integrated holding factor (choice of
left or right limits in that integral is immaterial).
It depends on no other paths. With the reference count scale
chosen large enough in a bounded complex neighborhood, W is
uniformly bounded and holomorphic in \(T,\lambda\), by the same
argument using at most \(L\) total birth hazard at each site
(or the sum of absolute rates in a complex neighborhood).
The formula again follows by grouping full-path Markov hazards
by site. For \(S=0\) the chain consists of independent recoveries
and \(r_T=1-e^{-T}\).

For \(S\ge1\), on \(L^2(\Omega_o^S,\mu^{\otimes S})\) use
\[
 (Kf)(x_1,\ldots,x_S)=\int W(x_1,\ldots,x_S,z)
                       f(x_2,\ldots,x_S,z)\,d\mu(z).
\tag{2}
\]
Boundedness follows by Cauchy–Schwarz. \(K^S\) replaces
the whole input memory, so is an integral operator with kernel
a product of S bounded weights. It is Hilbert–Schmidt on this
finite reference space. For a restricted interval with \(n\ge S\),
one can write the extinction probability as
\(\langle l,K^{n-S}h\rangle\):
the transfer weights evaluate centers \(P+1\) through \(n-Q\);
the first P and last Q site weights go into boundary functions
depending only on their respective S memory sites. This statement
also holds with initially empty finite padding: integrate its
even paths into the corresponding boundary function. Indeed
a left exterior center can see only the first Q central sites,
and the first P central centers can see at most the first S.
The reflected assertion applies to the other end.

## 2. Positive bridges use only the two extreme jumps

If \(Q>0\), take arbitrary input and output S-tuples of odd
paths. In the kernel of \(K^{2S}\) use S intermediate one-flip
bridge paths, all remaining occupied through the latest birth
time in the input and output tuples. This is a positive-measure
choice of bridges. Index the input sites \(1,\ldots,S\), the
bridges \(S+1,\ldots,2S\), and the output \(2S+1,\ldots,3S\).
In transfer step j the center is \(P+j\) and the newly added
vertex is \(S+j\). The input centers evaluated are
\(P+1,\ldots,S\); their right neighbors at distance Q are among
the bridges, and \(\lambda_{-Q}>0\) supplies every needed
input birth. The output centers evaluated are
\(2S+1,\ldots,2S+P\); if P>0, their left neighbors at distance P
are bridges and \(\lambda_P>0\) supplies every needed output
birth. If \(P=0\), there are no output centers to support.
All bridge centers have no births. Thus the kernel of \(K^{2S}\)
is strictly positive almost everywhere. If \(Q=0\) and \(P>0\),
the same indexing works directly: no input centers are evaluated,
and all output centers can use the bridges at distance P.

On input and output tuples consisting entirely of one-flip paths,
the same construction gives a uniform positive lower bound,
since no births need support and only bounded holding exponents
appear. Hence \(\rho(K^{2S})>0\). Apply the strict positive
compact-kernel argument from the nearest-neighbor proof; it
gives a simple isolated leading eigenvalue for \(K^{2S}\)
with positive eigenfunction and adjoint eigenfunction and no other
peripheral point. Commutation and spectral mapping give the same
properties for K, with eigenvalue \(\rho>0\).
The boundary functions are nonnegative and strictly positive on
the one-flip sector (choose all padding paths zero), so the
leading projection has positive coefficient. This proves
\(A_n(T)=\rho^n(C_0+O(\theta^n))\) for the restricted interval,
and suppression of the outgoing arrows gives
\(e^{-JT}A_n(T)\le a_n(T)\le A_n(T)\). Thus \(\rho=r_T\).
The proof does not need the support's gcd to be one.

## 3. Adding unused memory preserves the nonzero spectrum

For analyticity at zero entries, fix larger allowed widths
\(P',Q'\) covering the finite parameter list.
At a base parameter with some entries zero, the enlarged
operator may not have positive powers, but adding unused
memory one position at a time preserves its nonzero spectrum
and algebraic multiplicities.

If we add an unused position on the left, the new weight is
independent of the oldest input path. The image of the new
operator consists of functions independent of that path,
and its restriction to this subspace is exactly the old
operator (omit the oldest input). Nonzero generalized
eigenspaces lie in this image subspace because the operator
is invertible on each such generalized eigenspace. Equivalently
the quotient operator is zero. If we add an unused position
on the right, the new weight does not depend on the newly
integrated path. Write the new operator as \(UV\), with V
integrating the last coordinate of its long-memory function,
and U mapping a short-memory function \(g\) to
\(W(x_1,\ldots,x_{S+1})g(x_2,\ldots,x_{S+1})\).
Then \(VU\) is exactly the old operator. The nonzero
spectrum and algebraic multiplicities agree by the usual
\(UV,VU\) identity and intertwining. Both claims also apply
when starting from zero memory, interpreting the old
operator as the scalar one-site weight integral.

The enlarged operator is analytic in the rate parameters
on the fixed-width complex neighborhood, by uniform Cauchy
bounds as above, and remains power compact there. At any
base real point its nonzero simple Perron eigenvalue and
gap have just been identified from the active memory.
The local Riesz projection gives the analytic continuation
of that eigenvalue, and the gap identifies it with the
positive leading root at nearby nonnegative parameters.
This is an analytic extension, not a stochastic
interpretation of negative-rate values.

## 4. Relative padding and computable bounds

For a padded interval with M initially vacant sites on each
side, denote its extinction probability by \(a_{n,M}(T)\).
The operator spectral gap, with the norm of the integrated
boundary functions bounded by a fixed constant to the M-th
power, gives
\[
 a_{n,M}(T)/r_T^n=C_M+O(D_1^M\theta^n)
\]
at fixed T and rates, for \(D_1\ge1,\theta<1\) independent
of n,M, with \(C_M\ge e^{-JT}C_0>0\).
It remains to remove exterior restrictions multiplicatively.

Let D be the maximum absolute active jump length (the zero
case is immediate). Any active path leaving the padded
interval must first use an arrow from the central interval
I to outside I, then, counting this first arrow, take at least
\(k=\lfloor M/D\rfloor+1\) arrows to get past the padding.
Define the increasing event that there is a time-ordered
sequence of k arrows starting with any such outward arrow,
ignoring recoveries and the eventual destination. The
sum of rates for the first arrow is
\(\kappa(n)\le J\); from each ensuing site the total jump
rate is L. The Poisson factorial moment formula for strictly
ordered distinct event times, also when an edge repeats,
bounds the probability of this increasing event by
\[
                       \epsilon_M=J L^{k-1}T^k/k! .
\]
This is uniform in n. If no such sequence occurs the
padded and unrestricted trajectories agree. Conditional on
recoveries, the padded extinction event is decreasing in
arrows. Harris association with the increasing sequence
event therefore gives
\[
          (1-\epsilon_M)a_{n,M}(T)\le a_n(T)\le a_{n,M}(T).
\]
As in the nearest-neighbor proof, \(C_M\downarrow C_T>0\)
and \(0\le C_M-C_T\le C_M\epsilon_M\).
Choose \(M=\lfloor c n\rfloor\) with small c>0 so that
\(D_1^c\theta<1\). The factorial bound and spectral error
give (1).

There is also a simple certified enclosure not needing any
operator discretization or a known spectral-gap constant:
\[
        e^{-JT/n} A_n(T)^{1/n}\ \le\ r_T\
                                  \le A_n(T)^{1/n}.
\tag{3}
\]
The lower bound follows from supermultiplicativity of actual
capped extinction in n and independent suppression of its
outbound arrows on the n-site interval. For the upper bound
partition a large finite interval into consecutive n-site
blocks and a remainder, then delete all interblock arrows
as well as external arrows. The resulting independent block
extinction probability is an upper bound for the true one;
send the number of blocks to infinity. \(A_n(T)\) is a
finite continuous-time Markov probability obtained by a
matrix exponential, with rigorous numerical enclosures
possible by uniformization. Thus the ratio of the two
bounds in (3) is at most \(e^{JT/n}\) for every n. These
bounds concern the fixed-time root only, not an upper
bound for the eventual root \(r\).

Finally, in the regime \(r<1\) the finite-first-moment
[protected-block theorem](../protected-block-tail/proof.md)
applies here and gives \(a_n/r^n\to0\).
Equation (1) therefore forces \(r_T<r\) at every finite
T, and the same log-convexity argument as in the
nearest-neighbor proof gives \(C_T\to0\) as T grows.
