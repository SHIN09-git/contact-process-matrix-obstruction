# 四维完整排除：加入膨胀、振荡或 Jordan 块也不够

在原稿的线接触过程和**固定边界矩阵积**约定下，任意至多四维的实矩阵表示都不能给出非平凡存活证书。不要求矩阵非负，不假设空位矩阵幂收敛、有界或最大模谱半单。此前剩下的多重固定根和最大模 Jordan 块也包含在内。

相邻感染团在固定时间内各自封闭，谱比较只损失一个固定因子。再把任意长的空白间距仅在可见锥块中取平均，处理可以长成多项式甚至指数的矩阵幂；在非空词上做同长度随机替换，即使领先极限是幂零矩阵也能构造矛盾。

- [完整证明](proof.md)

范围仍是这个固定边界证书形式。不是所有高维情形的排除，不是临界感染率新界，也不是 Lean 形式化或同行评议。

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The rational replay stresses tied Jordan leading phases, full-space unbounded gaps with hidden directions, the reflecting seam factorization, and the nonempty zero-flag correction.
