# 不假设空位谱：原始平均转移也不可能给出三维证书

前三阶段主要限制空位矩阵 \(C\)。这份结果从另一侧限制**平均转移**：将字函数加常数（如有必要）并归一化为严格正值，在最小表示中由可达列生成闭锥。若 \(C+M\) 的某个幂把该锥的所有非零向量送进内点，则任何原本至多三维的模型都不能给出存活证书。它不要求 \(C\) 本身有谱隙、幂有界或只有一个固定方向。

证明把全体字矩阵的乘积有界性、平均矩阵的 Perron 归一化，以及最左或最右的单个隔离格块组合起来。遇到固定边界时，格块要么使期望严格高于下确界，要么允许商掉一个方向；没有共同固定边界时，三维的秩一配对限制又迫使空位矩阵落入已经排除的简单固定方向情形。

[证明及适用条件](proof.md)。这里的「平均转移原始」是关于实际字函数生成的锥，不是「矩阵元看起来全正」的代称，也没有排除可约的平均转移。

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The audit checks a shorter-target domination for an expanding transfer, a shared-boundary uniform gap, and the rank-one pairing and Jordan controls with rational matrices. These are local checks; the unlimited-size obstruction follows from the written proof.
