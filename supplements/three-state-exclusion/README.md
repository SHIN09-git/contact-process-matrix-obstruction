# 三维存活证书排除定理

**结论：一维最近邻接触过程中，任意实三维矩阵乘积都不能给出原稿所定义的非平凡存活证书。** 允许矩阵奇异、带符号、非原始，允许空集字值为任意实数。不要求证书本身非负，只要求有统一上界、空集取零、所有非空有限构型漂移非负，并至少一处取正。原稿留下的「三维能不能做到」在这个定义下答案为否；若这类证书存在，至少四维。**这里没有证明四维存在，不改变临界感染率。**

本轮最后处理 [前一阶段](../expansion-and-compression/compression.md) 尚余的两种空位谱：

1. **正膨胀 Jordan 块**：在接近字值下确界的构型两端隔离取样，抽出一个共同固定投影；非零可商掉，零则给出趋零的字矩阵。这先把问题化成严格正的最小字函数。再由空位幂的归一化极限迫使不可约的平均转移原始，而[原始平均转移已排除](../primitive-average/proof.md)。
2. **两个固定方向与一个正衰减方向**：在可达锥找到共不变的一条射线，沿射线的值是 \(m^{|A|}\)，商空间的值是二维字函数 \(q(A)\)。把许多小构型拉开，谁的对角值较大，谁的漂移受约束。将这些约束组合起来，两个函数的加权几何均值就会是正的超鞅；然而在固定的短字内可以找到替换，同时严格降低两项。最小构型演化后可同时隔离越来越多格块，批量替换产生矛盾。

- [近下确界投影、原始性与共不变射线](near-minimum.md)
- [最后的正衰减方向及二维商空间证明](last-decaying-direction.md)
- [原始二维问题和定义](../../two_state_obstruction.tex)

这是自然语言数学证明与精确算术复查，不是 Lean 形式化或同行评议，也不声称解决所有高维矩阵乘积模型。复核时请特别区分几何均值的**标量超鞅**和二维 \(q\) 的**矩阵表示**，证明没有把前者当成有限矩阵表示。

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

Exact checks cover the near-minimum fixed projection and Jordan scaling examples, plane quotient and face drifts, the repeated-island path inequality, and the deterministic two-factor edit. They do not substitute for the unbounded-size argument.
