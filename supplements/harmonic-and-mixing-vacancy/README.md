# 任意带符号矩阵：空位矩阵会忘掉边界时，三维也不够

本阶段推进了两个结论，均不要求矩阵实坐标逐项非负：

1. **调和等式** \(LG=0\)：只要是有限矩阵乘积，函数就是感染位的有限次多项式，次数至多为最小表示维数减一。有界时它只能是常数；**三维或更低维时，即使不要求有界也只能是常数**。证明先从线上的调和等式导出局部抵消，再用圆环上的吸收态约束矩阵迹。
2. **存活不等式** \(LG\le0\)：只要空位矩阵 \(C\) 只有一个固定方向，其他特征值都严格在单位圆内，所有有限维的带符号方案均不可能给出存活证书。无需人为指定公共正锥或假设 \(G\) 随感染集单调。

第二个结论比「找到一个能降低字值的零块替换」要细：原来的边界方向可能靠在锥的边上，直接用全零块不能保证比较。这里让有感染的隔离格块以固定的正概率产生**几种来源字的混合**，平均矩阵才有足够的正性。用这个来源混合和目标混合可比较任意左右上下文；从最小值构型开始，能同时利用线性多的隔离块推出矛盾。

- [调和、局部抵消、迹与次数界](harmonic.md)
- [混合空位矩阵的带符号排除](mixing-vacancy.md)

带单位圆上额外特征值、膨胀方向或多个固定方向的空位矩阵尚未由这份证明统一排除。结果不改变接触过程本身的临界感染率，也不是同行评议或 Lean 形式化。

## Reproduce

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The audit uses the sibling [first stage's](../beyond-two-states/check.py) elementary exact arithmetic and literal generator evaluation. It checks local split identities even for a single intervening vacancy, ring cancellation, the cubic coefficient and parity formulas, and the matched-length mixture comparison (including multiple cells and the same word series in signed coordinates). The optional small-eigenvalue example is an exact finite sanity test, not an extra spectral assumption in the theorem.
