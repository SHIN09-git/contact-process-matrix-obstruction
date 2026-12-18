# Poisson terminal layer under fixed-cap extinction conditioning

In the abstract finite-range line model, start with n contiguous
occupied sites and condition on being empty by a fixed T>0. In any
bounded reversed-time window of width u/n before T, rescale space
by n and time by n. Effective recoveries converge to a homogeneous
Poisson point process on [0,1]×[0,u] of intensity
`kappa_T = (d/dT) log r_T > 0`; births in this terminal layer
have conditional probability tending to zero.

In particular n(T−tau) converges to Exp(kappa_T), and the final
recovery location divided by n is independently uniform.
A simple strictly positive derivative lower bound for the root's
increments extends to all summable kernels. The Poisson law uses
finite range and does not address eventual time or real propagation.

`python3 -B audit.py | diff -u checks.txt -`
