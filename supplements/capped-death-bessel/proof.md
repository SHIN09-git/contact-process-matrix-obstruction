# The time-capped no-effective-birth root is a Bessel cross product

In the abstract nearest-neighbor line at unit recovery and
total jump rate \(L=a+b>0\), let \(q_T\) be the spatial
exponential root of extinction by time T from a full interval
with no effective births. Equivalently, this is the
zero-birth endpoint contribution in the
[conditioned fluctuation note](../capped-path-fluctuations/proof.md).
The direction weights a,b need not be positive individually.
Set \(\eta=e^{-T/2}\), and let \(u_T\) be the least positive
root of
\[
   J_{L-1}(u)\,Y_{L+1}(\eta u)
        -Y_{L-1}(u)\,J_{L+1}(\eta u)=0 .
\tag{1}
\]
Then
\[
  q_T=\frac{4L}{u_T^2}.
\tag{2}
\]
If \(j=j_{L-1,1}\) is the first positive zero of \(J_{L-1}\),
the limiting root is \(q_\infty=4L/j^2\), agreeing with the
[death-only infinite-horizon result](../death-only-bessel/proof.md).
Moreover,
\[
 q_\infty-q_T \sim
 \frac{2^{\,2-2L} L j^{\,2L-2}}
      {\Gamma(L+1)\Gamma(L+2)\,[J'_{L-1}(j)]^2}
       e^{-(L+1)T} .
\tag{3}
\]
This asymptotic concerns the death-only subevent; it does not
give the rate of convergence of the full root \(r_T\).
If \(L=0\), directly \(q_T=1-e^{-T}\).

## 1. The scalar kernel, and its differential equation

With no effective births, each initially occupied site has a
single relevant first recovery time x in \([0,T]\) at density
\(e^{-x}\,dx\). For consecutive recovery times x and y the
forbidden internal arrow energy is
\(a(x-y)_++b(y-x)_+
 =L|x-y|/2+(a-b)(x-y)/2\).
The signed part telescopes to the two endpoints.
Outbound arrows are prohibited while the relevant endpoint
is still occupied, contributing only bounded positive
endpoint weights for each fixed T. Thus the root is the
positive algebraically simple top eigenvalue of the continuous
strictly positive compact kernel
\[
           K_T(x,y)=e^{-(x+y)/2-L|x-y|/2}
\]
on \(L^2([0,T],dx)\). This also proves exact bias independence.

Put \(\gamma=L/2\) and \(F(x)=e^{x/2} f(x)\) for an eigenfunction
of eigenvalue q. Its equation is
\[
        qF(x)=\int_0^T e^{-\gamma|x-y|} e^{-y}F(y)\,dy .
\tag{4}
\]
The Green kernel's first derivative has jump \(-2\gamma\)
at zero. Differentiation on \((0,T)\) and at the endpoints
gives
\[
 F''-\gamma^2 F+\frac{2\gamma}{q}e^{-x}F=0,\qquad
 F'(0)=\gamma F(0),\quad F'(T)=-\gamma F(T).
\tag{5}
\]
Conversely any nonzero solution of (5) solves (4): subtract
the convolution solution and use the homogeneous
equation \(H''-\gamma^2 H=0\) with both homogeneous
Robin conditions, which admit no nonzero solution
(\(H'(0)=\gamma H(0)\) permits only the increasing exponential,
excluded at T). The kernel is positive definite: extending
functions by zero and using the Fourier transform of
\(e^{-\gamma|x|}\), which is \(2\gamma/(\gamma^2+\xi^2)>0\),
gives a strictly positive quadratic form after the
\(e^{-x/2}\) factors. In particular all nonzero eigenvalues
are positive, though only the largest is needed.

## 2. Cross product and large-cap asymptotic

Set \(u(x)=\sqrt{4L/q}\,e^{-x/2}\).
Equation (5) becomes the Bessel equation
\[
             u^2 F_{uu}+uF_u+(u^2-L^2)F=0 .
\]
The left Robin condition is \(uF_u+LF=0\) at \(u=u(0)\);
the right condition is \(uF_u-LF=0\) at \(u=\eta u(0)\).
The standard
[Bessel derivative recurrences](https://dlmf.nist.gov/10.6)
change these to order \(L-1\) at the left and order \(L+1\)
at the right for the J,Y solution basis. Their determinant
is (1). Conversely each positive root produces a nonzero
solution of (5), hence an eigenvalue of \(K_T\).
The map \(u\mapsto4L/u^2\) is decreasing and the compact
positive kernel has a largest positive eigenvalue, so its
root is the least positive one.

The padded operators \(K_T\) on \(L^2([0,\infty))\), defined
by zeroing the kernel outside \([0,T]^2\), converge in
Hilbert–Schmidt norm to \(K_\infty\). By positivity and the
variational principle \(q_T\uparrow q_\infty\); every finite
T gives a strict inequality because an extended
finite-interval maximizer vanishes on \((T,\infty)\),
where the positive kernel forces the eigenfunction to be
strictly positive. For the infinite-interval equation (4)
(with upper limit infinite), \(F(x)\to0\):
\(e^{-x}F(x)=e^{-x/2}f(x)\) is integrable by Cauchy–Schwarz,
and convolution with the exponentially decaying kernel tends
to zero at infinity by dominated convergence. Therefore the
Bessel solution has no \(Y_L\) component as \(u\to0\),
including \(0<L<1\) where an \(L^2\) condition on f
alone would not be sufficient to exclude it.
The left Robin condition then requires \(J_{L-1}(u(0))=0\).
Conversely that condition and the decaying \(J_L\) solution
give the integral equation by the same Green uniqueness
argument with decay in place of the right condition.
Thus \(q_\infty=4L/j^2\), with the first positive simple zero
j (order \(L-1>-1\)), and \(u_T\to j\) from above.

For large T divide (1) around u near j, where
\(Y_{L-1}(u)\ne0\). By the
[small-argument forms](https://dlmf.nist.gov/10.7), for \(\nu=L+1>0\),
\[
 \frac{J_\nu(v)}{Y_\nu(v)}
  \sim-\frac{\pi\,v^{2\nu}}{2^{2\nu}\Gamma(\nu+1)\Gamma(\nu)}
           \qquad(v\downarrow0).
\]
Combining with the nonzero derivative at j gives
\[
 u_T-j
 \sim -\frac{Y_{L-1}(j)}{J'_{L-1}(j)}
        \frac{\pi j^{2L+2}}
             {2^{2L+2}\Gamma(L+2)\Gamma(L+1)}\, e^{-(L+1)T}.
\]
The [Bessel Wronskian](https://dlmf.nist.gov/10.5)
at j is \(-J'_{L-1}(j)Y_{L-1}(j)=2/(\pi j)\).
This makes the constant positive. Finally,
\(q_\infty-q_T\sim (8L/j^3)(u_T-j)\), giving (3).

## 3. Every scalar no-birth eigenmode has positive weight

Let \(h_n^{(0)}(T)\) denote the exact probability of extinction
by T with no effective births in the full line from n
consecutive occupied sites. The two boundary outbound factors
are \(e^{-b x_1-a x_n}\) in the recovery-time integral.
Combined with the signed telescoping term and the two
half-factors of the recovery densities at the endpoints,
they give the same weight
\(w(x)=e^{-(L+1)x/2}\) at each end. Thus the *entire finite n*
probability is exactly bias-independent, and
\[
           h_n^{(0)}(T)=\langle w,K_T^{n-1} w\rangle ,
           \qquad w(y)=K_T(0,y),\quad n\ge1 .
\tag{8}
\]
For n=1 the two weights multiply at the same site, as required.
Each eigenvalue \(q_j>0\) of \(K_T\) is simple, since the left
Robin condition determines the initial derivative from the
initial value, yielding a one-dimensional solution of the
differential equation. The positive definite kernel has no
nullspace, hence on the infinite-dimensional Hilbert space
it has infinitely many positive eigenvalues tending to zero,
and the corresponding real orthonormal eigenfunctions span
the space. If \(f_j(0)=0\) its transformed function in (5)
would have zero value and derivative at the endpoint, so
it would vanish identically. Consequently
\[
        h_n^{(0)}(T)=\sum_{j\ge1}q_j^{n+1} f_j(0)^2 .
\tag{9}
\]
Indeed \(\langle w,f_j\rangle=q_j f_j(0)\) by continuity
of the integral eigenfunctions. This is a positive spectral
moment representation with genuinely infinite support.
For example every finite Hankel block
\((h_{i+j+1}^{(0)}(T))_{0\le i,j<m}\) is strictly positive
definite: its quadratic form is the sum of positive weights
\(q_j^2 f_j(0)^2\) times squared polynomial evaluations at
infinitely many distinct positive arguments q_j. This
does not establish Hankel positivity for the full capped
extinction probability in the presence of births.

An optional exact expression for the weights uses a cylinder
function \(Z_\nu=A J_\nu+B Y_\nu\) with \(\nu=L\) satisfying
\(Z_{\nu-1}(u)=Z_{\nu+1}(\eta u)=0\) at a root u of (1).
The eigenfunction is \(e^{-x/2}Z_\nu(u e^{-x/2})\) up to
normalization; its squared norm is
\[
 \frac{2}{u^2}\int_{\eta u}^{u}s Z_\nu(s)^2\,ds
       =Z_\nu(u)^2-e^{-T}Z_\nu(\eta u)^2 .
\]
The identity follows by differentiating the primitive
\(s^2[Z_\nu(s)^2-Z_{\nu-1}(s)Z_{\nu+1}(s)]/2\)
and applying the two boundary conditions. The squared
endpoint weight of the normalized eigenfunction is thus
\([1-e^{-T}(Z_\nu(\eta u)/Z_\nu(u))^2]^{-1}\).
The denominator is positive by the nonzero norm, and
\(Z_\nu(u)\) cannot vanish by the left Robin condition.
