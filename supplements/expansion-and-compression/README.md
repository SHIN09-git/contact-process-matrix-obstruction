# 把三维剩余问题缩到两种空位矩阵

同一接触过程、同一存活证书定义。这里加上两类谱外证据：

- **简单正膨胀主根**：若最大模特征值 \(t>1\) 是单的正实根，且 \(C/t\) 幂有界，三维也排除。把两个构型以长空隙隔开，抽取主根模式，得到两种方向相反的位置指数权重。其中至少一个必须是非负超鞅。但存活时有正概率在相应方向任意远处感染，权重又有统一的位置增长下界，冲突。允许同模的半单 \(-t\)。
- **可压短空隙**：如果任何太长的空隙都可以缩短且不提高 \(G\)，便构造一个比原要求更强的压缩过程证书。该过程在固定时间内会以正概率丢掉受保护格块中的跨度，损失随粒子数线性增长，而增跨度的外侧出生总速率始终至多 \(2\lambda\)。因此压缩过程最终灭绝，证书不可能成立。最终周期的 \(C\) 包含在内。

加上前阶段，并先对字函数做最小表示，尚未统一排除的三维 \(C\) 只剩：

1. **两个固定方向，加一个正的衰减方向**：\(C=P+tQ\)，\(0<t<1\)，\(\operatorname{rank}P=2\)。
2. **正膨胀方向的二阶 Jordan 块**：谱为 \(1,t,t\)，\(t>1\)，后两个不是两个独立特征向量。

这不是说两类中一定有解，仍不能称全三维已解决。没有新的临界率估算。

- [长空隙提取和超鞅证明](expanding.md)
- [压缩过程与三维分类](compression.md)

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The rational audit compares direct and Cesàro-leading drift for signed matrices with a tied negative mode, and checks convex gap choices against the original literal generator. The extinction and spectral exclusions are the proofs, not the finite audits.
