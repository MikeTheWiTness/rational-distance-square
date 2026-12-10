# 素数核与边长平方自由部分的四次互反

设 $K=\mathbf Q(i)$，$n=p\equiv1\pmod{16}$ 为素数核。用正方形反射将 $p$ 移到原点，维持 $X$ 奇、$4\mid Y$ 的归一化。记 $U_j=X+iY-Nc_j$，其中 $c_0=0,c_1=1,c_2=i,c_3=1+i$。写
$$
U_0=pw_0^2,\quad U_j=w_j^2\ (j=1,2,3),\qquad
N=\ell k^2,\quad \ell=\operatorname{sf}(N).
$$
令正整数 $H_j=|U_j|$ 为四条斜边。以下延伸 Yuan Si 的 v24.0.0 定理 11.1，DOI `10.5281/zenodo.24987945`。保留定理中的有理圆锥曲线条件，允许 $\pi_p$ 在分裂的边长素因子处为非平方。

## 校正后的互反律

假设有理圆锥曲线 $pA^2-B^2=\ell C^2$ 有点。固定 $\pi=\pi_p=a+bi$ 为 $p$ 的一个高斯素因子，取 $a\equiv1\bmod8,\ 8\mid b$。这种分解由素数核条件 $p=a^2+64b_0^2$ 给出。令 $S$ 为满足以下条件的有理素数集合：
$$
q\mid\ell,\qquad q\equiv1\bmod4,\qquad
\left(\frac{\pi}{\mathfrak q}\right)_2=-1
\quad(\mathfrak q\mid q).
$$
两个分裂分量的特征相同，故 $S$ 与 $\mathfrak q$ 的选择无关。设
$\sigma(p)=\bigl(\frac{\zeta-1}{p}\bigr)$，其中 $\zeta^2=i\bmod\pi$。
对 $j=2,3$，都有
$$
\boxed{\quad
\left(\frac{\ell}{p}\right)_4
 =\sigma(p)\prod_{q\in S}\varepsilon_{q,j},\qquad
\varepsilon_{q,j}=\frac{H_0}{H_j}\pmod q\in\{1,-1\}.
\quad}
$$
式中的比值先在 $\mathbf Q_q$ 中约去公共素数幂，再取单位的约化。
相除得到 $\prod_{q\in S}(H_2/H_3\bmod q)=1$。$S$ 为空时恢复定理 11.1 的素数核等式。

在原始解假设下，上述有理圆锥曲线条件等价于每个奇素数 $q\mid\ell$ 均满足 $(p/q)=1$。在 $q\mid\ell$ 处，若 $p$ 为非平方单位，则圆锥曲线的方程模 $q$ 迫使 $q\mid A,B$，再由 $v_q(\ell)=1$ 迫使 $q\mid C$，与原始性矛盾。若 $p$ 是平方，取 $C=0$ 即给出局部点。其余局部点来自 $(\ell/p)=1$、$p\equiv1\bmod8$、实处的 $p>0$，以及奇数好约化处的非奇异有限域圆锥曲线。由 Hasse–Minkowski 定理得到等价性。对分裂的 $q\mid\ell$，在不整除 $U_0$ 的那个高斯素因子处比较 $U_0$ 与 $U_1$，已经给出 $(p/q)=1$。所以圆锥曲线条件只新增对惰性素因子的要求。

## 证明

选取原始整数圆锥曲线点 $(A,B,C)$，并令 $s=pw_0/k,\ t=w_1/k,\ u_j=w_j/k$。则
$$
s^2-pt^2=p\ell,\qquad u_2^2-t^2=(1-i)\ell,\qquad
u_3^2-t^2=-i\ell.
$$
置 $L=As-Bt-\ell C$，$L'=As+Bt-\ell C$，$\widetilde L=-As-Bt-\ell C$。有
$$
LL'=\frac{\ell}{p}(Cs-pA)^2,\qquad
L\widetilde L=-\ell(Ct-B)^2.
$$
圆锥曲线有无穷多个有理点，可以避开使上述线性因子为零的有限集合，也可以同时为 $t$ 的两个符号避开该集合。对 $((u_j-t)L,\pi)$ 用 Hilbert 符号乘积公式。除 $\pi$ 外，第二项是单位。在奇数剩余特征处，若该单位为非平方，符号等于 $(-1)^{v((u_j-t)L)}$。

在 $2$ 上方，$\pi\equiv1\bmod8$ 是局部平方。在 $\bar\pi$ 处，$\pi\equiv2a\bmod\bar\pi$ 是平方，因为 $(2/p)=1$，而二次互反和 $p\equiv b^2\bmod |a|$ 给出 $(a/p)=1$。复处的符号为 $+1$。

设 $\mathfrak q\nmid2p\ell$。若 $s,t,u_j$ 整，则 $u_j-t$ 为单位。若 $L$ 非单位，$L',\widetilde L$ 至少有一个为单位，否则三个线性式同时消失会给出 $C=As=Bt=0$ 于剩余域。此时圆锥曲线方程和原始性迫使 $A,B$ 都是单位，继而 $s=t=0$，与 $s^2-pt^2=p\ell$ 矛盾。因此 $v(L)$ 为偶数。若有一个坐标有极点，则三者有共同负赋值 $r$。由 $(u_j-t)(u_j+t)$ 为单位，两因子的赋值均与 $r$ 同奇偶。若 $C$ 是单位，$As$ 与 $Bt$ 的最低次项不会相消，否则平方后得到 $pA^2\equiv B^2$，与 $pA^2-B^2=\ell C^2$ 矛盾。若 $C$ 非单位，则 $A,B$ 是单位，$L,L'$ 至少一项赋值为 $r$，且两项赋值同奇偶。两种情况下 $v((u_j-t)L)$ 都是偶数。

设 $q\mid\ell$ 为奇素数。因 $v_{\mathfrak q}(\ell)=1$，$s,t,u_j$ 有共同赋值 $r\le0$，且 $A,B$ 都是单位。$v_{\mathfrak q}(u_j-t)\equiv r\pmod2$ 当 $u_j/t\equiv-1$，另一个符号使奇偶翻转。同理，$v_{\mathfrak q}(L)\equiv r\pmod2$ 当 $As/(Bt)\equiv-1$，另一个符号使奇偶翻转。这里分别用 $(u_j-t)(u_j+t)$ 和 $LL'$ 的赋值为奇数。因此若 $\pi$ 为非平方单位，局部符号恰为
$$
\frac{u_j}{t}\frac{As}{Bt}\pmod{\mathfrak q}\in\{1,-1\}.
$$
对惰性 $q\mid\ell$，圆锥曲线条件使 $\pi$ 的剩余域范数 $p$ 为平方，故无贡献。若 $q$ 分裂，两处的二次特征之积为 $(p/q)=1$。二者均为 $-1$ 时，对上式取两处分量的乘积得到
$$
\frac{A^2}{B^2}\frac{pH_0 H_j}{H_1^2}\equiv\frac{H_0}{H_j}\pmod q.
$$
这里 $pA^2/B^2\equiv1$，且 $H_j/H_1\equiv\pm1$ 由两处分量的 $u_j/t\equiv\pm1$ 得出。

在 $\pi$ 处，$s\equiv0,\ t^2\equiv-\ell$，而 $B,C$ 均为单位。选取 $t$ 的符号使 $Bt\equiv\ell C$，于是 $L\equiv-2\ell C$。由圆锥曲线方程和二次互反可知 $(C/p)=1$。具体而言，每个奇素数 $r\mid C$ 满足 $p\equiv(B/A)^2\bmod r$，且 $2$ 在模 $p$ 下为平方。故 $\bigl(\frac{L}{\pi}\bigr)_2=1$。又 $\bigl(\frac{t}{\pi}\bigr)_2=(\ell/p)_4$，所以还需计算 $u_j/t-1$ 的二次特征。对 $j=2$，它给出 $\sigma(p)$。对 $j=3$，令 $\rho=u_3/t\bmod\pi$，则 $\rho^2=1+i$。取 $h^2=-\zeta\rho^2/2$，这是模 $p$ 的非零平方，因为 $\zeta,\ -1,\ 2$ 都是平方。直接展开得到
$$
\left(h+\frac{(\zeta-1)\rho}{2h}\right)^2
 =(\zeta-1)(\rho-1).
$$
因此两处的二次特征相等。根号的换号不影响特征，因为 $(\zeta-1)(\zeta+1)=i-1$ 和 $(\rho-1)(\rho+1)=i$ 都是模 $p$ 的平方。乘以所有地方的符号即得公式。

## 无圆锥曲线条件的乘积约束

令 $T=\{q\mid\ell:\ q\equiv3\bmod4,\ (p/q)=-1\}$。即使有理圆锥曲线不可解，也有
$$
\prod_{q\in S} \left(\frac{H_2}{H_3}\bmod q\right)
\prod_{q\in T}\left(\frac{w_2w_3}{w_1^2}\bmod q\mathbf Z[i]\right)=1.
$$
第二项的每个因子位于 $\{1,-1\}\subset\mathbf F_{q^2}^{\times}$，约化前同样约去公共赋值。由 $(\ell/p)=1$、$(2/p)=1$ 和二次互反，$T$ 有偶数个元素，因此全式与高斯平方根的整体换号无关。

对 $\big((u_2-t)/(u_3-t),\pi\big)$ 使用 Hilbert 互反即可。在 $\pi$ 处，刚证明两个因子的二次特征相等。在 $2$ 和 $\bar\pi$ 处，$\pi$ 是平方。在奇素位 $\mathfrak q\nmid p\ell$ 处，两个因子的赋值同奇偶。在 $\mathfrak q\mid\ell$ 处，若 $\pi$ 是非平方单位，局部符号为 $u_2u_3/t^2\bmod\mathfrak q$。对每对分裂素位相乘就得到 $H_2/H_3\bmod q$。在惰性素位，$\pi$ 的二次特征正是 $(p/q)$。

## 代入椭圆曲线点

平方自由边长的奇素因子由
$$
\lambda(Q)=\frac{x(Q)-pi}{pi(1+i)}=\frac{N}{w_3^2}
$$
确定。对任意奇素数 $q$，候选 $Q$ 若来自原始解，则每一个 $\mathfrak q\mid q$ 都满足 $v_{\mathfrak q}(\lambda(Q))\equiv v_q(N)\pmod2$。因此，分裂素数两处的奇偶性必须一致，且两处都为奇数恰好意味着 $q\mid\ell$。

对 $x=x(Q)=piU_0/U_3$ 及高斯范数 $\mathcal N$，正的全局比值满足
$$
\left(\frac{H_0}{H_2}\right)^2
=\frac{2\mathcal N(x)}{\mathcal N(x-p)},\qquad
\left(\frac{H_0}{H_3}\right)^2
=\frac{\mathcal N(x)}{p^2}.
$$
在筛选全局 $Q$ 时，可以从这两个有理平方取正根，继而求取公式里的模 $q$ 符号。若 $Q$ 仅代表局部解，符号需要保留在对应的局部提升中。
惰性素位所用的比值也可从同一 $Q$ 恢复，因为
$$
\left(\frac{w_2w_3}{w_1^2}\right)^2
=\frac{p(1-i)(x-p)}{(x+p)^2}.
$$
全局任选一个高斯平方根即可，换号对全体 $T$ 的乘积没有影响。

例如 $p=1249,\ \ell=17$。圆锥曲线有原始点 $(3,83,16)$。取 $\pi=-15+32i$，其在 $i=\pm4\bmod17$ 的两处均为非平方，故 $S=\{17\}$。直接计算给出
$$
\sigma(1249)=-1,\qquad (17/1249)_4=+1,\qquad
H_0/H_2\equiv H_0/H_3\equiv-1\pmod{17}.
$$
上轮 `check-prime-kernel.py` 中通过 $2,3,5,7,1249$ 处检验的点，计算得 $\lambda(Q)$ 在 $13$ 的两处分裂素位赋值均为 $1$，而在 $17$ 的两处赋值均为 $0$。因此，若从这个点恢复边长，它会要求 $13\mid\ell$ 且 $17\nmid\ell$。
