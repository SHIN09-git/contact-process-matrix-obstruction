# 四维进展：只有一个空位固定方向的情形已排除

在原稿的线接触过程、固定边界矩阵积和存活证书约定下：如果最小实表示至多四维，且空位矩阵 \(C\) 的特征值 \(1\) 是代数单根，那么**得不到非平凡存活证书**。不必预设 \(C^n\) 有界或矩阵非负；允许旋转、振荡、增长模态和 Jordan 块。

关键是把平均转移 \(S=C+M\) 的外围锥分成循环相位。若外围锥是单纯锥，同一长度类的来源词可在每个相位上统一压过小目标；若外围空间只缺一维，非单纯外围锥会迫使一个共同不变子空间，与最小单固定线矛盾。碰到膨胀情形，用有界幂结论补齐原先的前沿论证。

这不是四维全排除：**多重固定特征值**的其余情况仍开着。也不是新的临界感染率界或已同行评议、Lean 形式化的结果。

- [证明与完整四维谱分类](proof.md)

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The exact rational replay tests canonical phase-line reduction, cyclic source domination, and spectral support; it is not an exhaustive cone or certificate search.
