# 固定边界有限维证书：任意维数都不行

对于最近邻线接触过程，只要坚持原稿的**固定填充边界、空位/占据两个固定矩阵、全配置有界下超调和**证书形式，任意有限实维都不能证明存活。四维结果的维数限制可以去掉。

新一步：平均转移的外围分块即使不是单纯锥，也可把远处词的矩阵压缩拆成「固定相位旋转 × 标量有限记忆」。复相位不会压过相位为一的正记忆谱半径。这样递归降维到原始正锥，就能沿用四维的接缝隔离和非空随机替换矛盾。

- [证明](proof.md)

只是对这一类证书的非存在定理，不否定其他接触过程存活证明，不给临界率新界，不是 Lean 形式化或同行评议。

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The exact rational replay includes a six-dimensional proper nonsimplicial peripheral cone, block-Hankel factorization and unequal-length complex phase domination.
