# A primal-dual bracket for the parity end capacity

We use the capacity Cap from [the end-capacity theorem](../microscopic-parity-boundary-capacity/proof.md).
Restrict to z>=0 with the folded weight rho(z)=2psi(z)^2,
where psi is the normalized relative ground state of -8 d_z²+|z|.
The infimum is unchanged: averaging a full profile with its
reflection reduces its convex energy, and even extension of a
half profile preserves the folded energy with no condition other
than the usual weak matching on z=0. Let p=sqrt(rho); on the
positive half-line -8p''+zp=E p, p'(0)=0. Define m_j=∫ z^j rho
and K_j=∫ z^j (p')². All integrations by parts below are
valid by Airy decay, with the single named boundary term at 0.

The ODE integrated against p' gives p(0)^2=1/E. Integration
against z^j p and z^n p' respectively gives
```
 K_j=(E m_j-m_(j+1))/8 + j(j-1)m_(j-2)/2
                         + 1_(j=1) p(0)^2/2  (j>=1),
 8 n K_(n-1)=(n+1)m_n-nE m_(n-1) (n>=1).
```
Together with E=8K_0+m_1, the instances used here yield
```
 m1=2E/3,   m2=(4E m1+8/E)/5,   m3=(16E³+168)/35,
 K3=E m3/72+(5/3)m1.
```

We only need a coarse energy bracket 9/5<E<41/20.
For a lower bound take a positive comparison function with
logarithmic derivative -g(z), where
g(z)=(sqrt(z+1/2)-1/sqrt(2))/sqrt(8). It has derivative zero
at the Neumann boundary z=0. Its local energy is
sqrt(2)(t+1/t)-1 for t=sqrt(z+1/2), hence at least
2sqrt(2)-1>9/5. The weighted ground transform first on smooth
compact trials gives the inequality for the bottom spectral
energy by density; no assumption that the comparison function
is the actual eigenmode is needed. Above, a Neumann Gaussian
trial proportional to exp(-z²/12) gives
E<=2/3+sqrt(6/pi)<41/20, using for instance pi>3.14.

## 1. Strict improved lower bound by a divergence-free current

Work on the half-domain U>z/2, z>0. For a current with
components (J_U,J_z) define its dual energy
```
 D(J)= ∫ [J_U²/(2 U² rho) + J_z²/(8 U² rho)] dU dz.
```
Take base current J^0=(rho z/m1,0). It pairs to one with
the gradient of every admissible h: integrate along each
fixed z ray from obstacle 0 to the trace 1, then use ∫rho z=m1.
This ray identity follows as in the capacity proof, and
the pairing is absolutely integrable by Cauchy–Schwarz.
It has D(J^0)=1/m1.

Write t=U/z and F(t)=1-1/(2t) for t>=1/2; set F=0 below
1/2. Perturb by the divergence-free current
J^1=(B_z,-B_U), where B=rho(z) z² F(U/z). This pairs to zero.
Indeed one may first truncate F for t>=L (cutoff on [L,2L])
and truncate z away from zero and infinity with a smooth
cutoff of derivative O(1/z) on its transition. Then B,
extended by zero at the obstacle, is compactly supported in
the open upper half-plane with zero boundary trace along the
obstacle, and its rotated weak gradient is distributionally
divergence free. Pair it with the locally H¹ zero-extended
h, which is an admissible test after a compact cutoff.
The truncated currents converge in dual energy norm:
the t-dependent norms `∫ F²/t², ∫ (F')², ∫ (F')²/t²` are
finite, and the derivative cutoff in t costs O(1/L).
The z cutoff contribution is bounded by the tail of ∫z rho,
and the remaining z integrals need at most m1 and K3.
Hence the pairing identity holds for the actual J^1.

Let A denote the dual energy inner product of J^0 and J^1.
Integrate B_z against z/(2m1 U²); the zero B trace on the
obstacle and truncation justify integration by parts, giving
```
 A = - (1/(2 m1)) ∫ B/U² = -1/2,
```
since ∫_(1/2)^∞ F/t²=1 and the z integral is m1.
With a(z)=2+z rho'/rho, direct differentiation gives
```
 D(J^1) = ∫ rho z { (a F-t F')²/(2t²)+(F')²/(8t²) } dz dt.
```
The mixed contribution vanishes since ∫rho z a=0.
Moreover ∫rho z a²=4 K3-4m1, and the t integrals
of F²/t², (F')², (F')²/t² are respectively 2/3, 2/3, 8/5.
Thus
```
 D(J^1)/m1 = [ (8/3)+(16E³+168)/420 ]/3 + 1/3 + 1/5 < 5/3,
```
by the coarse upper bound on E. Minimize D(J^0+cJ^1) in c;
it is 1/m1-1/(4D(J^1)), still positive because its normalized
pairing is one. Therefore Cauchy–Schwarz gives
```
 Cap >= [1/m1-1/(4D(J^1))]^(-1) > (20/17)m1 .
```

## 2. Improved upper bound by a polynomial profile

Now set s=z/(2U) in the half-domain (0<=s<=1). The exact
energy in these coordinates for h(s,z) is
```
 ∫_0^∞ ∫_0^1 rho(z) z [h_s² + (z h_z + s h_s)²/s⁴] ds dz.
```
Use
```
 h(s,z)=1-s³ + (-23/5+(7/5)z) s³(1-s)
                 + (13/5-(9/10)z) s⁴(1-s).
```
It equals zero at s=1 and extends by zero to the obstacle,
and tends to one in L²(rho) as U→infinity by polynomial
domination and the finite moments. Its energy is finite by
the displayed integrand; it may be clipped if desired.
Exact polynomial integration in s gives energy
```
  (47156/7875) m1 - (652/375) m2 + (3197/10500) m3 .
```
Using the moment formulas, the ratio to m1 is
```
 (57546 E⁴-383376 E³+1650460 E²+604233 E-1150128)
      /(275625 E²).
```
It is strictly below 41/10 for every E∈[9/5,41/20]:
the accompanying exact script verifies positivity of the
difference numerator on 25 subintervals of length 1/100 by
the nonnegative Bernstein basis (all coefficients strictly
positive). Hence the claimed strict upper bound holds. These
primal and dual arguments give actual variational bounds and
not a discretization or fitted approximation to Cap.
