# Every vacant site between two runs costs exactly one order

For two occupied intervals separated by g≥1 vacant sites in the
abstract nearest-neighbor line, the high-rate interaction of their
extinction probabilities vanishes below normalized order g and
has a **strictly positive** coefficient at order g. We compute
that coefficient by an exact positive recurrence. This sharpens
the general upper gap-locality restriction in the two-run case,
and holds for any fixed directional bias, including one-sided.
All lengths and the gap are fixed before the high-rate limit.

[Proof](proof.md) and [exact checks](audit.py):

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~
