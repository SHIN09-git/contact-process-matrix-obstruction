# Tail telescoping eliminates the third-jet ambiguity

Write r_j=lambda_j+lambda_(-j) and b_j=lambda_j-lambda_(-j) (j>0).
Here r is nonnegative summable, |b_j|<=r_j, and S denotes a finite
labeled occupied seed set on the abstract integer line. Let A_S(T)
be its probability of being empty at time T divided by T^|S|.
Use the first- and third-coefficient identities from
[the earlier jet calculation](../capped-directed-identifiability/proof.md),
which are proved there for any summable kernel. First singleton and pair
coefficients give every r_j. For x,y>0 and z=x+y, 18 times the cubic
coefficient of A_(0,x,z) minus its reflected-seed analogue is
```
C(x,y)=(r_z-r_y)b_x+(r_x-r_z)b_y+(r_x-r_y)b_z.
```
Check the sign of the last term by subtracting the contributions of
the two endpoints in the oriented sum: the coefficient at b_z is
(r_x+r_z)-(r_y+r_z)=r_x-r_y. The data are oriented, not unordered.

## 1. Injectivity at every infinite-support kernel

Suppose two allowed biases give identical C and let c be their
difference, so |c_j|<=2r_j. Fix x with r_x>0; put k=c_x/r_x.
Set u_j=c_j+k r_j. Substitution into C(c)=0 gives the **exact**
recursion
```
  (r_x-r_(y+x)) u_y + (r_x-r_y) u_(y+x) = 0 .
```
Indeed b_j=-k r_j for j=y,z and b_x=k r_x cancels this one C row.
For a sufficiently large y all r_j, j>=y, are strictly below r_x;
thus u_y/(r_x-r_y) = -u_(y+x)/(r_x-r_(y+x)). Iterate along this
residue class. The quotient's absolute value is constant and tends to
zero because c_j and r_j tend to zero and r_x>0. Hence
```
   c_y=-k r_y for ALL sufficiently large y.
```
There are infinitely many positive r_y. Applying this tail relation
at any two fixed nonzero x forces the ratios c_x/r_x to have the same
value k. Apply it once more at any x in the support and choose a
positive tail rate: now c_y/r_y equals both k and -k, so k=0.
All zero-total positions are already zero from the box constraint.
No assumption of contiguous support or comparable tail weights is used.

## 2. Finite-prefix coordinate enclosures

For each M, impose |b_j|<=r_j for 1<=j<=M and the exact measured
equations C(x,y) for x+y<=M. Minimize and maximize every requested
coordinate up to M by finite linear programming. Each interval contains
the actual coordinate and is nested as M increases. If one interval
does not shrink to a point, choose endpoints of feasible boxes and
extend by arbitrary admissible tail coordinates. A diagonal subsequence
converges coordinate by coordinate in the compact product of fixed
intervals. Each fixed C row passes to the limit (it uses three
coordinates), giving a second compatible infinite kernel, a
contradiction. This construction does not claim a uniform rate in M,
finite exact stopping, or reliable inversion of noisy inputs.

## 3. No uniform stability over the whole infinite-support class

For j>=2 let r_j=delta*2^(-(j-1)) and r_1=1, with 0<delta<=1.
Compare two kernels with biases b_1=+1 and b_1=-1 respectively,
and b_j=0 for j>=2. The total rates and all pair first jets match.
The bias difference at index 1 is 2. The largest possible absolute
difference among all C rows is at most 2 delta: z=x+y cannot be 1;
when exactly one of x,y is 1, the relevant coefficient is a
difference of two tail rates, and when both are 1 their coefficients
cancel. Thus even the sup error over *all* measured third triple
coordinates can converge to zero at fixed directed separation.
This is a negative statement about a uniform inverse in a jet-data
metric, not a finite-time sampling lower bound. There are positive
rates at infinitely many indices for each delta>0.

## Sign convention safeguard

The row in Section 1 is written using the oriented identity evaluated
directly. To check it, the source at x contributes
(r_x+r_y)(-b_x+b_y), while the source at z contributes
(r_y+r_z)(-b_z-b_y), and at 0 contributes
(r_x+r_z)(b_x+b_z). These three products also provide an independent
short arithmetic check, including the antisymmetry when x and y are
interchanged.
