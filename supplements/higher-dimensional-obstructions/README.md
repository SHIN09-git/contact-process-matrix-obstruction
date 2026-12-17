# 四维进展：秩二空位极限仍不够

本期有两项严格的延伸：

* **四维的秩二空位极限**：若最小表示中的 \(C^n\) 收敛到秩二投影，则即使四维矩阵也不能给出原稿的存活证书。稳定的两个方向不必有相同特征值，也允许一个衰减 Jordan 块。把二维射线商方法推广到两个至多二维的对角字函数，再用确定性共同探针或混合来源替换，得到矛盾。
* **不限维数的原始平均排除**：把字函数适当归一化为正值后，若 \(C+M\) 在最小表示的可达锥上有严格正幂，则任何有限维数都不行。近下确界引理迫使零矩阵进入字半群闭包，但有界原始平均的 Perron 配对在每个字上恒等于一，冲突。由此也排除任意维的简单固定线、且某个正归一化后的空位矩阵幂序列收敛到非零极限的情形。

- [四维秩二极限的证明](rank-two-limit.md)
- [任意维的原始平均排除](primitive-any-dimension.md)

**四维一般情形仍未解决。** 特别是秩三空位极限和某些非收敛外围相位不在此结论内。文章仍是自然语言证明与精确算术复查，不主张同行评议、Lean 形式化或临界感染率新界。

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | diff -u checks.txt -
~~~

The rational checks cover a five-dimensional stationary word pairing, source/target inequalities for square-root means, and shared fixed probes in examples with positive, negative and zero secondary eigenvalues.
