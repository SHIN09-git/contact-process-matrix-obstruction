# 一维接触过程：矩阵乘积存活证书的排除结果

[原论文（PDF）](two_state_obstruction.pdf) · [XeLaTeX 源码](two_state_obstruction.tex)

本仓研究的是**一类指定形式的存活证书**：用固定有限矩阵与固定填充表示一维接触过程的词函数，并要求满足相应生成元条件。原论文处理二维矩阵乘积证书。不把排除某种证书解释为证明接触过程灭绝、求得临界感染率，或排除所有可能的证明方法。

[公开成果总索引 / Selected public projects](PUBLIC-PROJECTS.md)

## 阅读路线

| 想了解什么 | 入口 | 证据边界 |
| --- | --- | --- |
| 二维排除的原始命题、定义和证明 | [原论文](two_state_obstruction.pdf) | 自然语言数学稿 |
| 续研：更高维的固定填充矩阵与上不变律的有限表示 | [研究补篇快照](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/8fc9e20251b3e9a0122b3dd2c4482e7fb1f20636/supplements) | 分主题阅读，各自的假设和证明范围以原文为准；不是原论文的替换版 |
| 另一条线：有限抽象图的排序首次恢复观察 | [正则锦标赛反例](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/f451fff7a7dd7b4e18bd396c50bc59b69b876e46/supplements/capped-sorted-first-event-tournament-obstruction) · [十一阶分离例](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/af0bc48411696242302279b72896fdbb7ef82aab/supplements/capped-sorted-first-event-eleven-connected) | 有限模型，不是一维无限过程的存活判据 |

## Lean 证书从哪看

- [正则锦标赛的割计数与离散计数路径](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/02c47fbbe53657664a6eec270b664ff4a314d2e9/supplements/lean-tournament-count-path)：一般割计数、两个七点图非同构，以及整数共同移除率下的离散路径等式。
- [正有理共同移除率与有限混合](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/8fc9e20251b3e9a0122b3dd2c4482e7fb1f20636/supplements/lean-tournament-rational-skeleton)：扩展到任意共同正有理移除率；相同的有限有理步数混合保持等式。**未形式化 Poisson 随机化或连续时间路径同律。**
- [十一阶图结构前置](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/1b7f6378fdf94d24cb6a61b034f03f6ce0f72558/supplements/lean-eleventh-order-graph-foundations)、[全深度差分前置](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/e6d7530ae75c15c36c9cc9a429a554f71014fe2d/supplements/lean-depth-contrast-foundations)及 [Atlas 轨道前置](https://github.com/SHIN09-git/contact-process-matrix-obstruction/tree/43b3d204c33aeba59da8086e905ae2eff4853625/supplements/lean-atlas-orbit-foundations)只验证各自列出的引理。未将十一阶相消、全深度观测定理或约 154 万条轨道的 C++ 枚举全部搬进内核。

复跑命令和公理依赖在各证书目录；正有理钟证书用官方 Lean 4.24.0 执行 `sh verify.sh`。原论文从 TeX 源码用 XeLaTeX 编译两遍（需要 ctex 与 AMS 宏包）。精确数值、可复跑有限检查与正式化证明不是同一证据等级，也不代表外部同行评审。

## 授权 / License

本版采用 [SHIN09 Research License 1.0](LICENSE)。符合条件的独立用户可以借助 Claude 开展研究，也可以自行评测 Claude 并发表结果。Anthropic 及代其行事者不得使用许可覆盖的材料训练或评测 AI 模型或系统。[基础条款](MITNC-1.1.txt)和[适用范围](LICENSING.md)列出具体条件和例外。

This release uses the [SHIN09 Research License 1.0](LICENSE). Eligible independent users can use Claude for research and publish their own evaluations of Claude. Anthropic and those acting for it may not use covered material to train or evaluate AI models or systems. See the [Base Terms](MITNC-1.1.txt) and [scope and exceptions](LICENSING.md).
