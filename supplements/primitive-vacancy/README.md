# 不需要正项差矩阵：原始空位矩阵下的完整非负排除

[上一阶段](../beyond-two-states/README.md)排除了 \(0\le M\le C\) 的有限概率矩阵。这一版删掉 **\(M\le C\)**：若两个矩阵逐项非负、边界非负，而且空位矩阵 \(C\) 有某个幂逐项为正，则有限维矩阵乘积不能给出非平凡的存活证书。允许占用矩阵 \(M\) 奇异、有零行或零列，也不要求函数随感染集单调。

**证明关键。** 如果某个有限字的值比全零字低，在它两侧放足够多的零，便能让它替换同长度的全零块，而且不管左右是什么字都会降低总值。现在挑长度 \(n\) 内字值最小的构型，运行一段固定时间。次调和要求对数值的期望不升。可是有常数比例的互不重叠格块，会靠各自的恢复钟和无入射箭头事件被清空。依次替换这些空块，仍在长度 \(n\) 内，却能把最小值再降低与 \(n\) 成正比的一截；把跑出区间的点逐个恢复，代价的期望至多 \(O(\log n)\)。矛盾。无需取无限体系平衡态，也不假设实际占用点独立。

[完整推导](proof.md)还适用于共用真锥、边界在内点、且 \(C^k\) 收敛到相应秩一投影的带符号矩阵，并给出寻找一个坏构型的有限窗口上界。它**没有**排除不保同一真锥的任意带符号三维矩阵，或一般非原始的 \(C\)。

## Reproduce

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py | diff -u checks.txt -
~~~

The exact rational checks include 961 pairs of flanks for a certifying local edit, independent comparison-interval and reset-ratio tests, and a three-state example where \(M\not\le C\). In this example at \(\lambda=2\), the theorem's deliberately coarse bound allows \(10^{21}+32\) sites; direct enumeration already finds a strictly positive \(Lg=5/24\) on three consecutive sites. Neither the example nor these finite checks replace the proof of the obstruction.
