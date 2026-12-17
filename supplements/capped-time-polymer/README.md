# Directional bias first appears at order eight in short-time pressure

There is a convergent small-time power series for log(r_T/T), where r_T
is the true spatial exponential root of extinction by time T in the
abstract line process with any summable jump rates. A connected-arrow
expansion proves coefficient locality for nearest-neighbor jumps.

For nearest-neighbor directional rates a,b with L=a+b, compared with
the one-sided rates L,0, the first difference is
-a*b*L^4*T^8/170270100 in log(r_T/T), with error O_L(T^9).
The first seven coefficients are bias-independent. At fixed L>0 and
sufficiently small T this proves strict increase in bias magnitude,
uniformly for all biases including arbitrarily close comparisons.
The result is about the capped-time root, not the eventual root or
a critical-rate comparison.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~
