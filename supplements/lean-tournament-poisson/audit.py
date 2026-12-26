"""Exact seven-site checks and an outward-rounded cap-conditional example.

Standard library only. All assertions use integers or fractions. Run Python 3.10+
without -O. Convention: m is the FIRST omitted tick number.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run with assertions enabled")

n, D, N = 7, 3, 2
C = [(s, p) for s in range(n + 1) for p in range(s + 1)]
V = range(n)
rate = lambda s: D * (s * (n - s) // 2) + N * s
U = max(map(rate, range(n + 1)))
assert U == 26
x = F(U, D) * F(3, 2)
assert x == 13


def block(s, p):
    row = Counter()
    for c, w in [((s, p), U - rate(s)), ((s + 1, p), D * (s * (n - s) // 2)),
                 ((s - 1, p), N * (s - p)), ((s - 1, p - 1), N * p)]:
        assert w >= 0
        if w:
            assert c in C
            row[c] += w
    assert row.total() == U
    return row


Q = {c: block(*c) for c in C}


def check_graph(diff):
    arcs = [(i, j) for i in V for j in V if (j - i) % n in diff]
    assert len(arcs) == 21
    assert all(sum(i == u for u, v in arcs) == 3 for i in V)
    assert all(((i, j) in arcs) ^ ((j, i) in arcs) for i in V for j in V if i != j)
    # Per-site states: 0 vacant, 1 occupied after an earlier removal, 2 pending.
    states = list(product(range(3), repeat=n))
    count = {z: (sum(bool(a) for a in z), z.count(2)) for z in states}
    for z in states:
        moves = Counter()
        for i, j in arcs:
            if z[i] and not z[j]:
                moves[z[:j] + (1,) + z[j+1:]] += D
        for i in V:
            if z[i]:
                moves[z[:i] + (0,) + z[i+1:]] += N
        assert moves.total() <= U
        moves[z] = U - moves.total()
        row = Counter()
        for y, w in moves.items():
            assert w >= 0
            row[count[y]] += w
        assert row == Q[count[z]], (diff, z, row, Q[count[z]])
    return len(states)


def power_tables(limit):
    # Forward integer vector and backward vacancy test; denominator U^k.
    f = [{c: int(c == (n, n)) for c in C}]
    b = [{c: int(c == (0, 0)) for c in C}]
    for k in range(1, limit + 1):
        nxt = Counter()
        for c, row in Q.items():
            for d, w in row.items():
                nxt[d] += w * f[-1][c]
        f.append(nxt)
        b.append({c: sum(w * b[-1][d] for d, w in row.items()) for c, row in Q.items()})
        assert sum(nxt.values()) == U**k
        assert f[k][0, 0] == b[k][n, n]
        if k < n:
            assert f[k][0, 0] == 0
        if k == n:
            assert f[k][0, 0] == factorial(n) * N**n
        assert sum(nxt[s, p] for s, p in C if p == n) == (U - n * N)**k
        assert all(0 <= v <= U**k for v in b[k].values())
    return f, b


def head(a, m):
    return sum((F(a)**k / factorial(k) for k in range(m)), F(0))


def upper_remainder(a, m):
    assert 0 <= a < m+1
    return F(a)**m / factorial(m) / (1 - F(a, m+1))


def exp_minus_bounds(a, m=192):
    # Taylor series for exp(+a) is positive. Invert its rational enclosure.
    s = head(a, m)
    return 1 / (s + upper_remainder(a, m)), 1 / s


def interval(lo, hi, digits=17):
    assert 0 <= lo <= hi
    scale = 10**digits
    def display(u):
        return f"{u // scale}.{u % scale:0{digits}d}"
    return "[" + display((lo * scale).__floor__()) + ", " + display((hi * scale).__ceil__()) + "]"


def upper_decimal(q, digits=21):
    a = (q * 10**digits).__ceil__()
    return f"{a // 10**digits}.{a % 10**digits:0{digits}d}"


def run():
    print("Exact rational audit (all displayed endpoints rounded outwards)")
    for d in ((1, 2, 4), (1, 2, 3)):
        print("arc differences", d, "micro rows =", check_graph(d))
    assert Q[2, 0][3, 0] > 0  # p=0 alone does not imply vacancy
    assert Q[0, 0] == {(0, 0): U}
    # A nonregular tournament fails strong lumpability on two singleton sets.
    transitive = [(0, 1), (0, 2), (1, 2)]
    assert [sum(i == u for u, v in transitive) for i in [0, 2]] == [2, 0]
    print("blocks =", len(C), "D =", D, "N =", N, "U_min =", U, "lambda = 26/3")
    print("cap T = 3/2, check time t = 1/2, x = lambda*T = 13")
    print("B = vacancy at T, A = at least 3 first removals by t (p(t) <= 4)")
    f, b = power_tables(90)
    el, eu = exp_minus_bounds(x)
    target = F(1, 10**12)
    vacancy = joint = survival = F(0)
    first_ok = {}
    for k in range(91):
        # At k ticks by T, the number before T/3 is Binomial(k,1/3).
        # Include j=0 and j=k and both holding and true transitions.
        a_num = sum(comb(k, j) * 2**(k-j) *
                    sum(f[j][c] * b[k-j][c] for c in C if c[1] <= 4)
                    for j in range(k+1))
        assert 0 <= a_num <= f[k][0, 0] * 3**k
        coefficient = x**k / (factorial(k) * U**k)
        vacancy += coefficient * f[k][0, 0]
        joint += coefficient * F(a_num, 3**k)
        survival += coefficient * (U-n*N)**k
        m = k + 1
        if m <= x or not vacancy:
            continue
        error = eu * upper_remainder(x, m)
        lower_B = el * vacancy
        for tag, err in (("absolute", error), ("conditional", error/lower_B)):
            if err <= target and tag not in first_ok:
                first_ok[tag] = m
                print(f"first certified {tag} cutoff m = {m} (keep 0..{m-1}), bound <= {upper_decimal(err)}")
        if len(first_ok) == 2 and m >= 60:
            break
    assert len(first_ok) == 2
    al, au = exp_minus_bounds(7)
    assert el * survival <= au and eu * survival + error >= al
    assert error/lower_B < target
    # Outward conditional enclosures from 0 <= missing(A & B) <= missing(B).
    print("reported intervals use m =", m)
    print("Poisson tail bound <=", upper_decimal(error, 24))
    print("Pr(B) in", interval(lower_B, eu*vacancy + error))
    print("Pr(A and B) in", interval(el*joint, eu*joint + error))
    print("Pr(A | B) in", interval(el*joint/(eu*vacancy + error),
                                    (eu*joint + error)/(el*vacancy + error)))
    print("Pr(first pending removal > T) in", interval(al, au), "(agrees with exp(-7))")
    print("OK")


if __name__ == "__main__":
    run()
