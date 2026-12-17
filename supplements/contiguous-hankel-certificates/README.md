# 连续区间的灭绝表：局部、可复验的秩证据

在存活区，最小的 2×2 连续区间 Hankel 表严格正定。感染率足够大时，其归一化首项是 Catalan 数，因此任给阶数都有显式充分阈值。另有八个具体率的有理外包复算：例如 λ=3 的 4×4、λ=5 的 5×5、λ=20 的 8×8、λ=200 的 9×9 均验得正定。它们只用连续区间灭绝概率，不靠任意图形的全局非存在证明。

- [推导、误差界与结果表](proof.md)

~~~sh
sha256sum -c SHA256SUMS
sh replay.sh | diff -u checks.txt -
~~~

Replay uses only Python's standard library and a C++17 compiler with unsigned 128-bit integers. The numbers certify those ranks, not failure or maximality at higher ranks, and do not estimate the critical infection rate.
