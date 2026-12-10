# 秩二下降曲线的椭圆分解

沿用固定半迹差笔记的 $p,t,e,z,F,H,G$，其中
$$
t=x(D)>p,\qquad e=y(D)/t,\qquad e^2=t-p^2/t,
$$
$$
F=(z-e)^2-4t,\qquad H=t(z+e)^2+4p^2,
$$
并令 $G_D$ 为第三个范数平方式的左边。定义 $G=8tG_D$。在关系
$te^2=t^2-p^2$ 下，精确恒等式为
$$
\boxed{G=p(t-p)F+(t+p)H.}
$$
因此 $F,H,G$ 三个二次式的系数矩阵秩为 $2$。

## 五个椭圆因子

将前一份笔记中的 $v$ 乘以 $\sqrt t$，则实际有理点满足 $u^2=-F/2,\ v^2=H/2,\ y^2=G_D$。相应的 $(\mathbf Z/2)^3$ 覆盖曲线的三条属一商可取
$$
C_{FH}:Y^2=-FH,\qquad
C_{FG}:Y^2=-2FG_D,\qquad
C_{HG}:Y^2=2HG_D.
$$
三平方根的乘积给出属二商
$$
C_2:Y^2=-FHG_D.
$$
由符号翻转群的字符分解，
$$
\operatorname{Jac}(C_5)\sim
\operatorname{Jac}(C_{FH})\times
\operatorname{Jac}(C_{FG})\times
\operatorname{Jac}(C_{HG})\times
\operatorname{Jac}(C_2).
$$
该同源分解定义在 $\mathbf Q$ 上。各字符对应商曲线的微分拉回到不同特征子空间，维数之和为 $1+1+1+2=5$。

对前三条属一商的二元四次式计算二元四次不变量，得到
$$
j(C_{FH})=1728,
$$
$$
j(C_{FG})=-\frac{16(t^2-14tp+p^2)^3}{pt(t+p)^4},\qquad
j(C_{HG})=\frac{16(t^2+14tp+p^2)^3}{pt(t-p)^4}.
$$
曲线 $C_2$ 另有一个显式椭圆分解。定义
$$
r=\frac{t-p}{t+p},\qquad r=\rho^2,\qquad
\lambda=\frac pt=\frac{1-r}{1+r}.
$$
因为 $t$ 是平方且 $t-p,t+p$ 同平方类，$r$ 确为正有理平方。令
$\delta=[t-p]\in\mathbf Q^\times/\mathbf Q^{\times2}$，由局部下降知 $\delta=1$ 或 $p$。
取
$$
r_1=-e\,r,\qquad r_2=-e/r,\qquad
s=\frac{z-r_1}{z-r_2}.
$$
令 $S=s/\rho$、$k=8tp/(t-p)$。代入 $z=(r_1-r_2s)/(1-s)$ 后，三个二次式分别满足
$$
\begin{aligned}
(1-s)^2F(z)&=kr(S^2-1),\\
(1-s)^2H(z)&=pkr(S^2+1),\\
(1-s)^2G_D(z)&=\tfrac14 pkr(S^2+\lambda).
\end{aligned}
$$
由于 $t$ 为平方，$kr/2=4tp/(t+p)$ 具有平方类 $p\delta$。因此整个下降系统可写成
$$
1-S^2=p\delta\,a^2,\qquad
1+S^2=\delta\,b^2,\qquad
S^2+\lambda=2\delta\,c^2.
$$
在实际解中 $F<0$，而 $F(r_2)=k>0$，故 $S$ 有限。三个式子相乘再作纵坐标缩放，得到 $C_2$ 的模型
$$
Y^2=\chi(S^2-1)(S^2+1)(S^2+\lambda),\qquad \chi=-2p\delta.
$$
这个属二曲线有对合 $(S,Y)\mapsto(-S,Y)$，以及其与双曲对合的乘积。两个商是椭圆曲线
$$
E_{\rm even}:V^2=\chi(X-1)(X+1)(X+\lambda),
$$
$$
E_{\rm odd}:V^2=\chi X(X-1)(X+1)(X+\lambda).
$$
两商的拉回分别给出双曲曲线上 $S\,dS/Y$ 和 $dS/Y$ 的方向，故 $\operatorname{Jac}(C_2)\sim E_{\rm even}\times E_{\rm odd}$。因此整个属五 Jacobian 在 $\mathbf Q$ 上同源于五条椭圆曲线的乘积。

## 固定因子与变动因子

$C_{FH}$ 对所有允许的 $D$ 都有四个显式有理点
$$
(z,Y)=(e,\pm4t\sqrt{t}),\qquad
(z,Y)=(-e,\pm4p^2/\sqrt{t}).
$$
它的 Jacobian 由四次不变量给出模型
$$
y^2=x^3+5184t^2p^2x.
$$
写 $t=a^2$，作有理坐标缩放后，此模型就是
$$
\boxed{E^{+}:y^2=x^3+4p^2x.}
$$
曲线 $E^+$ 正是 $E_p:y^2=x^3-p^2x$ 对 $\langle(0,0)\rangle$ 取商所得的二同源曲线。显式同源的横坐标为 $x-p^2/x$。因此两条曲线的有理秩相等。曾考虑用 $E^+$ 的秩零来排除秩二素数核。由于同源，这一筛法只会再次排除原来已经是秩零的曲线。

其余四个因子的 $j$ 随 $\lambda=p/t$ 变化。将上面的 $j(C_{FG})$ 和 $j(C_{HG})$ 用 $\lambda$ 表示，并直接计算两个新椭圆商的 $j$，得到
$$
\begin{aligned}
j_{FG}&=-16(1-14\lambda+\lambda^2)^3/(\lambda(1+\lambda)^4),\\
j_{HG}&=16(1+14\lambda+\lambda^2)^3/(\lambda(1-\lambda)^4),\\
j_{\rm even}&=64(\lambda^2+3)^3/(1-\lambda^2)^2,\\
j_{\rm odd}&=64(1+3\lambda^2)^3/(\lambda^2(1-\lambda^2)^2).
\end{aligned}
$$
它们的极点集合依次为 $\{0,-1,\infty\}$、$\{0,1,\infty\}$、$\{-1,1,\infty\}$、$\{0,-1,1\}$。同源保持各处潜在好约化，故这四个因子在参数域上两两不同源。逐个特化后可能出现额外的同源关系。

## 回到同一条椭圆曲线

前两式强制 $S\ne0$。否则第二式给出 $\delta=1$，第一式就要求 $p$ 是平方。又 $0<S^2<1$。令 $r_0=p/S^2$。有理数 $r_0,r_0-p,r_0+p$ 的平方类分别为 $(p,\delta,p\delta)$，因为
$$
r_0=p/S^2,\qquad
r_0-p=p(1-S^2)/S^2,\qquad
r_0+p=p(1+S^2)/S^2.
$$
其乘积为平方，所以 $r_0=x(R)$ 对应于 $R\in E_p(\mathbf Q)$。反过来，任一具有该平方类且满足 $x(R)>p$ 的 $R$ 都可取 $S=\pm\sqrt{p/x(R)}$，使前两式成立。

由于
$$
S^2+\lambda=\frac{p}{t r_0}(t+r_0),\qquad \frac{p}{t r_0}\in\mathbf Q^{\times2},
$$
第三式等价于 $x(D)+x(R)\in2\delta\mathbf Q^{\times2}$。这样，三个下降方程等价于在同一条 $E_p$ 上找到满足下列条件的点对
$$
x(D),x(R)>p,\qquad
\delta_2(D)=(1,\delta,\delta),\qquad
\delta_2(R)=(p,\delta,p\delta),\qquad
x(D)+x(R)\in 2\delta\mathbf Q^{\times2}.
$$
回到原始四距离问题仍须保留原来的迹、局部赋值和位置条件。

第三式还迫使 $v_2(x(D))=v_2(x(R))$。因为二者都是奇数乘以有理平方，赋值均偶。若赋值不同，和的赋值也为偶数，与 $x(D)+x(R)\in2\delta\mathbf Q^{\times2}$ 矛盾。等价地，若 $v_2(t)=-2k$，则 $v_2(S)=k$。

## $p=1249$ 复算

对早先的显式点，$\delta=1$。新坐标中的前两项具有要求的平方类，第三项 $(S^2+\lambda)/2$ 在 $13$ 处为非平方，与原范数检验一致。复算脚本核对系数关系、换元、四次不变量和样本。仍需对所有允许的 $D$ 排除三式同时成立。由于前两式不含 $t$，可以将它们视为固定椭圆曲线 $E^+$ 上的覆盖，再与 $t=x(D)$ 的平方类和第三式联立。
