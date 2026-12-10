# 单位正方形四角有理距离问题进度笔记

2026 年 12 月 10 日

## 当前状态

目标是证明单位正方形内部没有一点到四个顶点的距离全为有理数。原交接中的 $A=4p^e$、$A=8p^e$ 两支均已排除，其中 $p\equiv3,5\pmod8$。当前主线按四角公因子的平方自由核 $n$ 分类，集中处理 $n=p\equiv1\pmod{16}$、$\operatorname{rank}E_p(\mathbf Q)=2$ 的分支。

素数核秩二分支已有统一的点对归约。半迹和恒等式也适用于合数核，给定四角分解时另有显式高斯 Kummer 提升检验。区间实验在 $25\,000\le p\le75\,000$ 内排除了 25 个秩二核，另独立排除了 $p=1249$。对任意核和任意高度的点对，仍缺统一的排除论证。 [半迹和归约](rational-distance-midpoint.md) · [区间实验](rational-distance-sieve-trial.md) · [筛终止性](rational-distance-sieve-termination.md)

## 从这里接续

记 $E_p:y^2=x(x-p)(x+p)$，用 $\delta_2$ 按 $(x,x-p,x+p)$ 的次序记录有理平方类。任何素数核为 $p$ 的原始解都给出两个点 $D,R\in E_p(\mathbf Q)$ 和 $\delta\in\{1,p\}$，满足

$$
\begin{gathered}
x(D),x(R)>p,\qquad
\delta_2(D)=(1,\delta,\delta),\qquad
\delta_2(R)=(p,\delta,p\delta),\\
x(D)+x(R)\in 2\delta\,\mathbf Q^{\times2}.
\end{gathered}
$$

其中 $D$ 是从两个有理迹选出的半差。割线换元给出的 $R$ 可取为 $R_-+D+(p,0)$，故 $R_\pm=R+(p,0)\pm D$。对原始解，$v_2(x(D))=v_2(x(R))=2-2v_2(N)\le-6$。若 $\delta=1$，进一步有 $480\mid N$。若 $p\equiv2\bmod3$，只可能有 $\delta=p$。

满足这组平方类和平方和条件的点对，可唯一提升指定的迹对至高斯 Kummer 类，并反解出四距离全为有理数的平面点。内部问题另需位置检验。模 $4$ 迹判据在点对坐标里自动成立。要统一收口，需要得到随 $p,D$ 一致的矛盾，或能穷尽剩余点对的有效界。[点对归约与换元](rank-two-elliptic-decomposition.md)

## 原始整数模型与已关分支

统一分母并约去公因子后可写 $A+B=u+v=N$，$\gcd(A,B,u,v)=1$，四个角的直角边平方和均为整数平方。交换坐标轴后可取 $A,B$ 为 $4$ 的倍数，$u,v$ 为奇数，且 $24\mid N$。若奇素数整除一个角的两条直角边，则模该素数考察对角，得到该素数只能是 $1,7\bmod8$。

当 $A=2^kp^e$、$p\equiv3,5\bmod8$ 时，两个 $A$ 角均本原。令 $s=2^{k-1}$、$q=p^e$，可取 $q>s$，并写
$$
u=s^2q^2-1,\qquad v=q^2-s^2,\qquad B=(s^2+1)(q^2-1)-2sq.
$$

- $s=2$ 时，两条四次方程的完整整数横坐标集合只交于 $\pm1$。详情见[原交接文档](integer-model.md)。
- $s=4$ 时，只需 $Y^2=B^2+(q^2-16)^2=290q^4-272q^3-546q^2+272q+545$。Magma 2.30-1 返回的整数横坐标为 $-10,-4,-1,1,2,4$，六点均已代入核对，与 $q>4$ 矛盾。复算使用 `IntegralQuarticPoints([290,-272,-546,272,545],[1,17])`。

这里的 $A$ 是一条横向整数段。后续的核 $n$ 是四角公因子平方自由部分之积，属于另一种分类。

## 素数核路线

设 $g_j$ 为第 $j$ 个角的两条直角边的公因子，$m_j=\operatorname{sf}(g_j)$，$n=\prod_jm_j$。四个 $m_j$ 两两互素。素数核可通过对称性取 $(m_0,m_1,m_2,m_3)=(p,1,1,1)$。若 $K=\mathbf Q(i)$，高斯角位移 $U_j$ 可写成 $U_j=m_jw_j^2$。定义 $Q\in E_p(K)$ 的横坐标为 $piU_0/U_3$，并记 $R_+=Q+\bar Q$、$R_-=[i](Q-\bar Q)$。

- **初筛。** 素数核 $p\equiv7\bmod8$ 由秩上界与迹的 $2$ 进不等式排除。剩余素数核须满足 $p\equiv1\bmod16$、$(p/5)=1$、$2^{(p-1)/4}\equiv1\bmod p$。对 $p\equiv1\bmod16$，后两个条件也足以使固定角的高斯平方方程在每个完备化上分别可解。
- **模 $4$ 迹判据。** 两迹均落在 $\delta_2=(1,2,2)$ 的有理陪集。取 $2D=R_+-R_-$，这对迹能提升到指定高斯 Kummer 类，当且仅当 $v_p(x(D))+v_2(x(D)-p)\equiv0\bmod2$。满足判据时提升唯一。全局还须检验 $\operatorname{Norm}_{K/\mathbf Q}(x(Q)-pi)/2$ 为平方。 [迹下降](prime-kernel-trace-descent.md)
- **边长与指数。** 对 $q\equiv3\bmod8$、$q\mid N$，有 $v_q(x(R_+-R_-))=-2v_q(N)$。在秩二基 $P,B$ 与模 $4$ 判据相容时，两迹独立。设 $I$ 为它们在自由群中生成的子群指数，则 $v_2(I)=v_2(N)-v_2(\log_2 B)$。模 $4$ 判据与 $2$ 进对数赋值差允许任意大的 $v_2(I)$。 [指数与剩余类筛](rank-two-index-and-sieve.md)
- **四次互反。** 写 $\ell=\operatorname{sf}(N)$。当有理圆锥曲线 $pA^2-B^2=\ell C^2$ 可解时，校正后的四次互反律用斜边单位比值记录 $\pi_p$ 在分裂边长素位为非平方的贡献。圆锥曲线不可解时仍有一条含惰性素位符号的乘积恒等式。详见[四次互反笔记](prime-kernel-quartic-reciprocity.md)。
- **固定 $D$ 下降。** 取 $t=x(D)>p$、$e=y(D)/t$，割线判别式分解后有 $4t-(z-e)^2=2u^2$、$(z+e)^2+4p^2/t=2v^2$。再加范数平方式得到亏格五曲线，其 Jacobian 在 $\mathbf Q$ 上同源于五个椭圆因子的乘积。固定因子 $y^2=x^3+4p^2x$ 与 $E_p$ 二同源，两者秩相同。其余四个因子随 $t$ 变化。 [平方类下降](prime-kernel-fixed-d-descent.md) · [椭圆分解](rank-two-elliptic-decomposition.md)

## 计算记录

| 检验 | 结果 | 范围 |
|---|---|---|
| 有限域与显式点 | $p=1249$ 的一个候选通过 $2,3,5,7,1249$ 处的平方检验，在 $13$ 处失败 | 单个点 |
| 秩二剩余类筛，模 $4$ 排空 | $25409,25601,35089,37201,40961$ | 每个列出核的全部候选迹对 |
| 秩二剩余类筛，模 $120$ 排空 | $1249,34721,43441$ | 每个列出核的全部候选迹对 |

八个素数的证书均已重跑。$p=1249$ 使用生成元倍点分母的公因子补入好素位，本地有理迹筛在模 $120$ 排空。Yuan Si 的预印本 v24.0.0 第 28 节报告用高斯基模 $24$ 排空，并报告排除所有 $n\le25\,000$ 的可接受核。文献 DOI 为 `10.5281/zenodo.24987945`。

## 复算入口

从仓库根目录用 SageMath 运行下列脚本。

| 脚本 | 检查内容 |
|---|---|
| [check-prime-kernel.py](../scripts/check-prime-kernel.py) | 小分裂素数枚举和 $p=1249$ 显式点 |
| [check-trace-descent.py](../scripts/check-trace-descent.py) | 从两个迹恢复 $Q$，并在 $13$ 处排除样本 |
| [check-fixed-d-descent.py](../scripts/check-fixed-d-descent.py) | 判别式、三个结式及固定 $D$ 的平方类 |
| [check-rank-two-elliptic-decomposition.py](../scripts/check-rank-two-elliptic-decomposition.py) | 椭圆商、坐标代换和 $E_p$ 上的点对 |
| [rank-two-trace-sieve.py](../scripts/rank-two-trace-sieve.py) | 默认复算八个素数，也可指定素数或区间 |

```sh
sage -python scripts/check-rank-two-elliptic-decomposition.py
sage -python scripts/rank-two-trace-sieve.py
```
