# 四维进展：最大模谱半单时已排除

原稿固定边界的线接触过程存活证书，在至多四维的最小实表示中，只要空位矩阵 \(C\) 的最大模特征值都没有非平凡 Jordan 块，就不可能成立。等价条件是 \((C/\rho(C))^n\) 有界。**原来的 \(C^n\) 可以振荡，也可以膨胀**；固定特征值 \(1\) 可以有多重方向。

把远岛的间距按共同模长平均，再递归分出能承载谱半径的正锥相位块。同一个长度的来源和目标字能同时比较这些块，关闭这一谱类。

- [证明](proof.md)

剩下的四维情形要求固定特征值 \(1\) 多重、且最大模圆上有非半单块。这里没有宣称四维全排除、临界感染率新界、Lean 或外部同行评议。

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The exact rational replay covers shifted gap averages, overlapping cone fibers, and relative phase scalars of an automorphism terminal.
