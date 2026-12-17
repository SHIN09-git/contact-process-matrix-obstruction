# 空位幂只要收敛，任何有限维数都不够

同一固定边界矩阵积约定下，只要空位矩阵 \(C\) 的幂 \(C^n\) 收敛，**不论极限秩是几、矩阵是否带符号、平均转移是否可约，任意有限实维都不能给出非平凡存活证书**。这覆盖此前未解决的四维秩三空位极限。

相隔很远的感染团给出固定时间的矩阵谱比较；可约锥只保留能承载正 Perron 向量的可见块；对全部可见块同时实现隔离小格替换，得到矛盾。非线性的谱半径通过维数因子 \(\mathbb E\rho(X)\le d\,\rho(\mathbb E X)\) 控制，并不把它当成凸函数。

- [证明](proof.md)

这还不排除不收敛的幂，也不声称新的临界感染率或外部同行评议、Lean 验证。

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The rational replay covers sharp mean-radius factors, hidden directions in a PSD cone, common source floors and isolation flags. The finite checks do not constitute the theorem on their own.
