# 三维的单位圆边界也可排除：只需一个固定方向

[上一阶段](../harmonic-and-mixing-vacancy/README.md)要求空位矩阵 \(C\) 的其他特征值严格在单位圆内。这一版在三维及以下删掉「严格在内」：只要 \(1\) 是单根，且 \(C\) 的幂始终有界，**即使其他方向存在无衰减的周期或旋转，任意带符号矩阵也不能给出存活证书**。

证明先对空隙长度做 Cesàro 平均，再研究 \(C+M\) 在标量字值自然生成的锥上会怎样。平均转移能强混合时，允许用长度较短的目标字即可建立严格比较。不混合时，三维的边缘谱只剩两个分支：两相交换可归约到二态或给出精确的零块替换；三维锥自同构则归约成计数或有限相位循环。

这仍未排除**多个固定方向**，也未排除**空位矩阵有膨胀方向、字值只单侧有界**的情况。若标量字值双侧有界，则最小表示里的 \(C\) 已自动幂有界。这不是对临界感染率的结论。

[证明](proof.md)

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The rational audit checks shorter source/target averages for a periodic vacancy transfer, both plane/ray parity edits, and exact three-phase cyclic values. The exhaustive case split is in the proof, not in these finite examples.
