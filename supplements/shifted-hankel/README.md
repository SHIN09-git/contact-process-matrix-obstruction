# 每个位置的 2×2 连续区间灭绝表都严格正定

在对称最近邻整数格点模型的存活区，连续区间灭绝概率序列严格对数凸，
而非仅非严格对数凸。对任意两个指定位置，即使条件禁止有限多个别处位置
为占据态，两个位置的条件协方差仍严格为正。这里给出显式下界，逐项使用
经典向下 FKG 不等式和微分分解。没有求临界值，也不推出连续序列无限秩。

See [proof.md](proof.md), including attribution to Belitsky–Ferrari–Konno–Liggett
and Liggett. Replay the exact finite algebra stress tests with
python3 audit.py | diff -u checks.txt -.
