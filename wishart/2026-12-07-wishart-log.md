# Wishart 逐步拆分研究日志｜2026-12-07

研究目标是 [Wang 的问题 6.2–6.3](https://arxiv.org/html/2611.40994v1#S6) 的实高斯整数行数情形。以下不是对整体乘积不等式的新证明，也不对文献优先权作声明。

## 一块行列式取单位幂时的精确结论

设 $`a`$ 是行数，块宽为 $`(k,l,1)`$，标量列白化后令 $`X=\|Z\|^2`$。两个矩阵行列式分别取 $`p>0`$ 与 1 次幂。对于任意正定行协方差，标量条件下的矩阵块乘积矩随 $`X`$ 不减，当且仅当 $`a\ge\max(k,l)`$ 且 $`a>\min(k,l)`$（只考虑各边缘行列式非退化的整数行数）。标量与矩阵块确有耦合时严格递增。由一维关联，对任意标量正幂 $`h`$ 可先拆出该块，然后使用两块不等式。这包含原目标 $`(3,2,1)`$ 的三行、任一矩阵块取单位幂、另一矩阵块和标量可取任意正实幂。两块同为方阵时，每个给定 $`p,h>0`$ 都有标量首步反例；只是这个首步失败，不是否定所有可能次序。

证明要点：白化两端块后的中心联合矩关于平方典型相关系数是对称多重仿射函数。用共有 $`t`$ 列的角点值 $`\prod_{j=0}^{t-1}(1+2p/(a-j))`$ 插值，系数化为加权交叉子式平方。令 $`v=(1+2t)^{-1}`$ 为标量指数倾斜后的方差比例，$`c,d`$ 为两白化加载的平方范数。倾斜后的端块联合矩，除去固定正常数，为

```math
(1+cv)^{p-1}\bigl[A+(cU+dV+2\sqrt{cd}S)v+cdWv^2\bigr].
```

这里 $`U,V,E`$ 是平方子式表达分别删去活动行、活动列、活动行及列的值，$`W=E+L`$，$`L`$ 是由删去行及列后的子式向上一阶用原系数加权得到的和；$`S`$ 来自每个活动子式和其余子式的叉乘。Cauchy–Schwarz 给 $`S^2\le(A-U)L`$。奇异值交错把 $`R=(A-U)/U`$ 与 $`T=L/E`$ 均控制在 $`p`$ 以内。关键是当较窄端块仍非方阵，角点比率至多为 $`1+2p/(a-\min(k,l)+1)\le1+p`$。

反倾斜使用三项非中心 $`\chi^2`$ 矩。设 $`b=a/2`$、$`\alpha=b+p-1`$，由 Kummer 变换，消去公因子后的第 $`n`$ 项导数符号归结为

```math
 [1+(1+R)r_0][1+(1+T)r_2]\ge RT,\quad
 r_0=\frac{(p-1)\alpha}{\alpha+pn},\qquad
 r_2=\frac{n[(p+1)n+2b+p-1]}{(b+p)(\alpha+pn)}.
```

对 $`R,T`$ 的单调比率允许直接检查 $`R=T=p`$；清去正分母后，常数项为零，$`n,n^2,n^3`$ 三项系数均正。逐项检查不能直接要求每个非中心矩自己递增，因为 $`p<1`$ 时首项会下降；合并导数才保正。两方阵的反向条件则由协方差关于反向加载的负方向导数构造。精确复算覆盖了分数 $`p<1`$；已核对的两方阵 $`p=3,h=1`$ 反例给分组协方差 $`-4184775/32768`$。

## 两个矩阵块都取平方：三行下的下一步

现在也证明了 $`(3,2,1)`$ 三行、两矩阵端幂都取 2 的情形，在任意正定行协方差下，**标量首步**对 $`0<h\le1`$ 成立。这一段不声称对全部 $`h>1`$ 的条件单调。

把两个端块的协方差白化，记平方典型相关为 $`x,y`$。未除以独立时的常数的中心端块矩 $`F(x,y)`$，其 $`x^i y^j`$ 系数表为

```math
\begin{pmatrix}
43200&115200&23040\\[0pt]
115200&495360&115200\\[0pt]
23040&115200&43200
\end{pmatrix}.
```

理由：被配对的列在各自的平方行列式中至多四次，Gaussian Wick 配对至多给四次典型相关；列翻转对称提供偶性。于是每个平方典型相关至多二次，九点精确整数 Wick 插值给出完整多项式。非正定插值点只是形式多项式代值；另一个正定点用于独立核对。

固定 $`y`$，写 $`F=A+Bx+Cx^2`$。白化坐标下，协方差的任一秩一正方向导数分解成匹配列对的二乘二块和未匹配项。每一匹配对块的最小特征值，除去固定正因子，是

```math
2F-(x+\sqrt{x})F_x
=2A-Br+Br^2-2Cr^3,\qquad r=\sqrt{x}.
```

从精确系数表得到 $`A-C=20160(1-y^2)>0`$ 且 $`B\le6C`$。上式在 $`0\le r\le1`$ 不增，因为 $`2r-1\le r^2`$；其最小值 $`2(A-C)`$ 严格为正。另一个匹配对同理，未配对列只有正的边缘尺度贡献。于是真正的中心端块矩对任何非零正半定行协方差增量严格增加。

标量指数倾斜 $`e^{-tX}`$ 只把端块尺度从 $`R+gg^\top`$ 改成 $`R+vgg^\top`$，此时 $`v\le1`$。所以上述增长性给 $`\operatorname{Cov}(e^{-tX},\det(A^\top A)^2\det(B^\top B)^2)\le0`$，经正 Bernstein 混合得到 $`0<h<1`$，取导数得到 $`h=1`$。严格性在非零加载下保持，有限的负标量幂反向。此路径本身不能进入 $`h>1`$。

复现：`python3 ../reproduce/2026-12-07-check-double-unit.py` 列举两个行列式的 5,040 个非零单项式，重现系数表，再验证一个非对齐正定协方差。后者的完整条件四次多项式恰好所有系数为正；另用 100,000 个随机收缩矩阵和加载检查二、三阶倾斜系数，没有发现负值。两项都不能替代统一证明。下一步是用正定收缩的结构证明二、三阶系数非负，或找到不能使用该系数法的案例。两个矩阵幂同时任意非单位、一般协方差的完整问题仍未解决。


### Extra check: the cubic tilt coefficient is also universally nonnegative

For future proof of full scalar conditional monotonicity, expand $`F/2880=15+40T+8T^2+156D+40TD+15D^2`$, $`T=x+y,D=xy`$. Write $`P=(1+cv)(1+dv)`$, so the raw normalized tilt (using the fixed constant 2880) is
$`15P^2+40P T_*+8T_*^2+156P D_*+40T_*D_*+15D_*^2`$, with $`T_*=PT,D_*=PD`$. Here each is quadratic; the first entry of the whitened cross block has a shift $`v\sqrt{cd}`$ before whitening. Write the original cross block as $`\left(\begin{smallmatrix}r&u\\ z&w\end{smallmatrix}\right)`$, $`e=\|w\|^2,f=\|z\|^2,\eta=z^\top w`$. Their coefficients obey

```math
 (T_*)_1=c f+d u^2+(c+d)e+2\sqrt{cd}\,r,\quad (T_*)_2=cd(1+e),
```

```math
 (D_*)_1=c(fe-\eta^2)+2\sqrt{cd}(re-u\eta),\quad (D_*)_2=cd e .
```

The cubic coefficient divided by $`cd`$ when $`cd>0`$ is

```math
c[L+K_T f+K_D(fe-\eta^2)]+d[L+K_Tu^2]+2\sqrt{cd}(Jr-K_Du\eta),
```

where $`L=70+252e+56e^2,\ K_T=56+56e,\ K_D=196+70e,\ J=K_T+K_De`$. If $`cd=0`$ the cubic coefficient is zero.

To bound the cross term, $`R=(r,u)^\top`$ obeys $`RR^\top\preceq I-K`$ with $`K=\left(\begin{smallmatrix}f&\eta\\\eta&e\end{smallmatrix}\right)`$ the Gram of inactive rows. Put $`\zeta=(J,-K_D\eta)^\top`$. Generalized Cauchy–Schwarz on this ellipsoid, then Sherman–Morrison, gives

```math
\frac{(R^\top\zeta)^2}{L+K_Tu^2}
\le \frac1L\left((1-f)J^2+\eta^2[2K_DK_T+K_D^2(1+e)]
-\frac{K_T\eta^2(K_T+K_D)^2}{L+K_T(1-e)}\right).
```

Indeed $`L+K_Tu^2\ge R^\top[L(I-K)^{-1}+K_T e_2e_2^\top]R`$ for SPD contraction; boundary by continuity. Compare the RHS to $`L+K_T f+K_D(fe-\eta^2)`$. After clearing $`L`$, the difference is affine in $`f,\eta^2`$ at fixed $`e`$. The feasible region $`0\le f\le1,\ 0\le\eta^2\le \min(fe,(1-f)(1-e))`$ is a triangle with vertices $`(0,0),(1-e,e(1-e)),(1,0)`$. At the first vertex positivity follows from $`L-J=14(1-e^2)`$; the last vertex is immediate. At the middle vertex set $`M=L+K_T(1-e)=126(1+2e)`$, while $`K_T+K_D=126(2+e)`$. The test reduces to $`M^2-e(K_T+K_D)^2=126^2(1-e^3)\ge0`$. This proves positivity of the relevant quadratic form and hence nonnegativity of the cubic tilt coefficient for arbitrary covariance. The quartic coefficient is nonnegative as the raw leading determinant-square product under replacement by the shared update column. The second-degree coefficient is the remaining unproved sign; no claim for all scalar exponents.
