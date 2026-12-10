# 单位正方形四角有理距离

这个仓库记录对以下问题的研究和复算：单位正方形内是否有一点，到四个顶点的距离均为有理数？主要方法是按四角公因子的平方自由核 $n$ 分类，将距离条件写成同一条同余数椭圆曲线 $E_n:y^2=x^3-n^2x$ 上的点对问题。

## 研究进展

- 将素数核和合数核的两个有理迹写成 $R_\pm=R+(n,0)\pm D$。给定四角平方类，通过高斯 Kummer 提升检验后，范数条件等价于 $x(D)+x(R)\in 2d_2\mathbb Q^{\times2}$，其中 $d_2$ 是 $x(D)-n$ 的平方类。 [半迹和归约](notes/rational-distance-midpoint.md)
- 对 $25\,000\le p\le75\,000$ 内通过初筛的 146 个素数核，排除 110 个秩零核和 25 个秩二核。另有 11 个秩二核尚缺完整的显式基。区间外的 $p=1249$ 也被独立排除。这里的整核筛覆盖任意高度。 [计算记录与名单](notes/rational-distance-sieve-trial.md)
- 用迹对生成子群的指数 $I$ 约束原始整数边长的惰性素因子。任意核的筛终止性可表述为不存在通过所有局部检验的相容剩余类，目前仍待证明。 [终止性与指数界](notes/rational-distance-sieve-termination.md)
- 原始整数模型中，已排除偶数段为 $4p^e$ 或 $8p^e$、$p\equiv3,5\pmod8$ 的子分支。这里的 $p$ 与四角平方自由核属于不同的分类。 [原始整数模型](notes/integer-model.md)

整个秩二分支与原始问题均未解决。

## 复算

使用 SageMath 10.9，从仓库根目录运行：

```sh
sage -python scripts/check-trace-descent.py
sage -python scripts/check-rank-two-elliptic-decomposition.py
sage -python scripts/rank-two-trace-sieve.py
```

默认筛运行八个已有证书。区间扫描、异源曲线找点和模 $720$ 的单核复验命令见[筛选实验](notes/rational-distance-sieve-trial.md)。整数四次曲线的复算使用 Magma 2.30-1，命令见[原始整数模型](notes/integer-model.md)。

## 笔记与文献

- [计算与推导索引](notes/rational-distance-progress.md)
- [有理迹下降](notes/prime-kernel-trace-descent.md)
- [固定半迹差的下降](notes/prime-kernel-fixed-d-descent.md)
- [亏格五曲线的椭圆分解](notes/rank-two-elliptic-decomposition.md)
- [边长的四次互反条件](notes/prime-kernel-quartic-reciprocity.md)
- [参考文献](REFERENCES.md)
