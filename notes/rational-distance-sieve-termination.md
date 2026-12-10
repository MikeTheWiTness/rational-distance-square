# 秩二核筛的终止问题

2026 年 12 月 10 日

## 有限排空的判据

固定平方自由核 $n>1$ 和四角分解 $(m_0,m_1,m_2,m_3)$。记 $K=\mathbf Q(i)$、$E=E_n$、$A=\operatorname{Res}_{K/\mathbf Q}E$。范数条件定义 $A$ 的二重覆盖 $W\to A$，其中 $W$ 取为在函数域扩张

$$
\mathbf Q(A)\left(\sqrt{f}\right),\qquad
f(Q)=\frac{\operatorname{Norm}_{K/\mathbf Q}(x(Q)-ni)}2
$$

中的正规化。越过 $K$ 后，$A_K=E\times E$，且 $f=(x_1-ni)(x_2+ni)/2$。因 $ni$ 与 $-ni$ 均不是二阶挠点的横坐标，这两个因子在各自的零点有简单零。故 $W$ 几何整，且覆盖分歧。

设 $\Gamma=E(\mathbf Q)+[i]E(\mathbf Q)$。迹恒等式表明 $2A(\mathbf Q)\subseteq\Gamma$。分别对 $\Gamma$ 的有限个陪集讨论。在秩二时，每个陪集扣除挠点后用四个整数参数表示。在完成群 $\widehat{\Gamma}$ 的有限个平移中固定高斯 Kummer 类，再把每一项有限精度局部检验的通过集合记为 $C_j$。每个 $C_j$ 都是闭开集。于是

$$
\text{存在有限排空证书}\quad\Longleftrightarrow\quad
\bigcap_j C_j=\varnothing .
$$

右向左是紧性。若交非空，其中的元素给出在所有有限商中相容的剩余类。这样的元素可以没有整数系数代表。这里的判据适用于允许纳入所有好素数和任意有限精度的筛。脚本中预设的有限模数链只使用其中一部分检验。

## 任意同余类中存在可排除的子类

若 $E(\mathbf Q)$ 有正秩，则 $\Gamma$ 在 $A$ 中 Zariski 稠密。事实上 $E(\mathbf Q)\times E(\mathbf Q)$ 在 $E^2$ 中稠密，而映射 $(U,V)\mapsto U+[i]V$ 经基变换到 $K$ 后是同源 $(U,V)\mapsto(U+[i]V,U-[i]V)$。任意有限指数子群也稠密。

给定任意同余类 $C=Q_0+\Gamma_0$，把 $W\to A$ 平移到 $\Gamma_0$。Corvaja、Demeio、Javanpeykar、Lombardo、Zannier 的定理 1.3 给出一个有限指数子陪集 $C'\subset C$，其上所有有理点的覆盖纤维都没有有理点。取 $Q_*\in C'$ 避开 $f$ 的零、极点。这是可能的，因为 $C'$ 稠密。于是 $f(Q_*)$ 是非零有理非平方。取一个在 $\mathbf Q(\sqrt{f(Q_*)})$ 中惰性的好素数 $q$，避开 $2n$、分子分母以及 $Q_*$ 的极点约化。这样的素数有无穷多个。$f(Q_*)\bmod q$ 为非平方。固定 $Q_*$ 的约化即可把这个排除扩展到 $C$ 的一个同余子类。该子类由单个好素数排除，也适用于原来的四距离筛，因为第四个距离已要求 $f$ 为平方。

因此，对每个正秩核，**通过所有好素数约化检验的集合在完成群中闭且无处稠密**。定理给出 $\forall C\,\exists C'\subset C$ 可排除。有限排空则要求 $\forall c\in\widehat\Gamma\,\exists j$ 排除 $c$。一个单点就可能构成闭的无处稠密集合，并在每一层留下一个相容剩余类。

文献为 *On the distribution of rational points on ramified covers of abelian varieties*, Compositio Mathematica 158 (2022), DOI `10.1112/S0010437X22007746`。有限局部信息的筛框架参见 Bruin–Stoll, DOI `10.1112/S1461157009000187`。

## 惰性边长与迹指数

假设有一个秩二核的实际内部解。取 $P,B$ 为饱和自由基，写两迹在自由群中的坐标为 $(a,b),(c,d)$。设 $I=|ad-bc|$。两个迹都落在 Kummer 类 $(1,2,2)$，且该类在自由群模 $2$ 上非零。若两行线性相关，则两行是同一个原始向量的奇数倍，因而它们的 $2$ 进对数具有相同赋值。由迹的 $2$ 进赋值差可知 $I>0$。

对任意 $q\equiv3\bmod4$ 且 $q\mid N$，写 $j=v_q(N)$。因 $n,N$ 互素，$q$ 是好素数。高斯位移 $U_3$ 是 $q$ 进单位。否则 $X,Y,N$ 都被 $q$ 整除。故 $x(Q)-ni=ni(1+i)N/U_3$ 的赋值恰为 $j$。在 $K_q$ 中取与 $Q$ 同约化的四阶点 $S$，其横坐标为 $ni$。在 $S$ 附近，$x-ni$ 关于形式参数的一阶系数为单位，所以 $Q-S$ 属于形式群第 $j$ 层。又 $\bar S=\pm[i]S$，且 $2S=2\bar S=(0,0)$。因此 $S+\bar S=[i](S-\bar S)=T_q$，其中 $T_q$ 是同一个有理二阶挠点。于是 $R_\pm-T_q\in E_j(\mathbf Q_q)$。

两个迹的差为全局倍点，所以两行系数同奇偶，且两迹的全局挠点偏移相同。这里 $E_n(\mathbf Q)_{\mathrm{tors}}=E_n[2]$，例如在 $3$ 处好约化且 $\#E_n(\mathbf F_3)=4$，即可锁定素于 $3$ 的挠子群。在另一好惰性素位 $q\equiv1\bmod3$ 有 $\#E_n(\mathbf F_q)=q+1$，从而排除 $3$ 阶挠点。对两行系数矩阵取伴随矩阵时，由于 $d-b,a-c$ 都为偶数，公共挠点偏移和 $T_q$ 消去。得到 $IP,IB\in E_j(\mathbf Q_q)$。记 $B_U=\sqrt{\operatorname{den}x(U)}$，得

$$
N_{\mathrm{inert}}:=\prod_{\substack{q\mid N\\q\equiv3\bmod4}}q^{v_q(N)}
\ \mid\ \gcd(B_{IP},B_{IB}).
$$

特别地，$q\mid N_{\mathrm{inert}}$ 时，饱和基约化像的指数整除 $I$。这把边长的惰性部分放进两个固定生成元的倍点分母中，适用于素数核和合数核。

## 指数的高度界

取 $2\hat h(U)=h(x(U))+O_n(1)$ 的标准高度归一化，记饱和基的调节子为 $\operatorname{Reg}(E)$。共轭与 $[i]$ 保持典范高度，所以平行四边形恒等式给出

$$
\hat h(R_+)+\hat h(R_-)=4\hat h(Q),
\qquad
I^2\operatorname{Reg}(E)\le \hat h(R_+)\hat h(R_-).
$$

内部位置保证 $|U_j|\le\sqrt 2\,N$，从 $x(Q)=niU_0/U_3$ 得 $h(x(Q))\le\log(\sqrt2\,nN)$。因此

$$
I\le \frac{\log(\sqrt2\,nN)+C_n}{\sqrt{\operatorname{Reg}(E)}}.
$$

若选择 $P$ 对应迹陪集的非零模二类，记 $\beta=\log_2 B$，则 $a,c$ 为奇数。对 $\log_2$ 应用伴随关系，$a\log_2R_- - c\log_2R_+=(ad-bc)\beta$。真实解的两个对数赋值不同，其最小值为 $v_2(N)$，故 $v_2(I)=v_2(N)-v_2(\beta)$。

对任意好惰性素数 $q$，取 $c_q=\min\{v_q(\log_q P),v_q(\log_q B)\}$。该对数可用 $(q+1)P,(q+1)B$ 的形式参数计算赋值，因为 $\#E_n(\mathbf F_q)=q+1$，且 $q+1$ 是 $q$ 进单位。若 $q\mid N$，由 $IP,IB\in E_{v_q(N)}(\mathbf Q_q)$ 得 $v_q(N)\le v_q(I)+c_q$。若 $q\nmid N$，同一不等式自动成立。故对任意预设有限集合 $S$ 的好惰性素数，

$$
2^{v_2(N)}\prod_{q\in S}q^{v_q(N)}
\le 2^{v_2(\beta)}\biggl(\prod_{q\in S}q^{c_q}\biggr)
\frac{\log(\sqrt2\,nN)+C_n}{\sqrt{\operatorname{Reg}(E)}}.
$$

若固定 $n,S$，且 $N$ 的素因子均在 $\{2\}\cup S$，左边就是 $N$，给出有效上界。一般 $N$ 仍可含有分裂素因子或 $S$ 以外的惰性素因子。典范高度与朴素高度之差的有界性参见 Silverman, DOI `10.1090/S0025-5718-1990-1035944-5`。

迹的 Kummer 类、精确 $2$ 进赋值和边长等式沿用 Yuan Si v24.0.0 定理 1.1、1.3 及第 4 节。[预印本](../REFERENCES.md) · [素数核的指数推导](rank-two-index-and-sieve.md)

## 局部条件尚未闭合之处

已知 $2$ 进判据排除迹对数赋值恒定的核。在余下情形，若 $\alpha=\log_2 P$ 且 $v_2(\alpha)>v_2(\beta)$，取两迹的行向量为 $(1,b),(1,d)$，可用偶数 $b,d$ 令 $v_2(\alpha+b\beta)=m$、$v_2(\alpha+d\beta)=m+2$，其中 $m$ 可以任意大。素数核时还可取 $b\equiv d\bmod4$，使半迹差的自由系数均为偶数，从而符合模 $4$ 迹提升条件和 $\delta=1$ 的奇偶性。随着 $m\to\infty$，这两行的第二个系数都趋向 $-\alpha/\beta\in\mathbf Z_2$，两个对数同时趋于零。仅用更高精度的赋值差筛，仍允许这个 $2$ 进极限。该构造只在 $2$ 处分配系数。

目前缺少的是一个跨素位的约束，用它证明每套相容的系数剩余类中必有一处无法提升。上面的高度和分母整除式对实际整数系数及其原始边长成立。把它们用于排除完成群中相容的剩余类，还需能在有限精度下检测的额外关系。
