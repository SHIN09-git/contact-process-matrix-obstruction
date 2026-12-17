# 一维接触过程：二维之外，哪些矩阵方案仍然不可能？

接着仓库的[二维排除定理](../../two_state_obstruction.tex)。原稿问三维矩阵能否给出存活证书。这里**没有**解决任意三维实矩阵，但排除了五个能延伸到任意有限维数的方案：

1. **占用矩阵秩至多一**：无论空位矩阵怎样，均不可能。
2. **空位矩阵秩至多一**：无论占用矩阵怎样，均不可能。把极长的重复构型绕成小圆环，并结合有理生成函数，排除只给各段连续占用点分别赋权的所有有限矩阵方案。
3. **两个矩阵在同一正定内积下自伴，且左右边界配对**：有正或负归一化都不可能。空位矩阵的特征值 1 若为单根，边界配对自动满足。
4. **有限状态的概率矩阵**：只要 \(0\le M\le C\) 逐项成立、左右边界非负，就无法把相关隐马尔可夫场的空集概率变成非平凡证书。允许周期状态和可约转移。
5. **差矩阵 \(C-M\) 秩至多一，且单点证书值非负**：也不可能。特别是以有限状态模拟经典更新过程时，不能靠把空隙分布换成有限矩阵来保留所需漂移不等式。

第 4 条不是「接触过程不存活」，而是说这种有限状态静态概率模型不能**精确**满足所有待检验构型的漂移不等式。第 5 条没有排除单点值为负的带符号差矩阵。第 3 条的「配对」指左向量与右向量在同一个使两矩阵自伴的内积下互为对偶（允许非零比例），不等于所有可对角化的矩阵。它们都是独立限制，不能一并丢掉假设。

## Proof map

- [Occupied rank at most one, and self-adjoint pairs](low-rank-and-symmetry.md). A repeated pair of distances gives a scalar recurrence; a Bernoulli average gives a decisive signed spectral term for self-adjoint pairs.
- [Vacant rank at most one](vacant-rank-one.md). The finite-circle comparison constrains the doubled indices. A positive rational series and a compact-group argument eliminate the possibility of oscillating leading poles before the final strict drift test.
- [Hidden Markov and rank-one detection](probabilistic-models.md). The hidden Markov expectation bounds are uniform over the configuration length, and require no Perron spectral gap. Rank-one detection reduces the interval inequalities to a quadratic convolution.

The proofs use the nearest-neighbor generator with recovery rate one and rate \(\lambda\) **per oriented infected-to-vacant edge**. They extend the original repository note's restrictions, do not claim priority over all literature, are not Lean-formalized, and are not a new critical-rate bound.

## Replay the exact checks

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py | diff -u checks.txt -
~~~

The standard-library checks compare literal recovery and infection moves with the gap, ring, renewal and Bernoulli formulas, including the two oriented moves to a single intervening vacancy, a vanishing spectral radius of the active component, and a periodic three-state hidden chain with \(D^2=0\). The proofs, not the finite tests, establish the unlimited-size conclusions.
