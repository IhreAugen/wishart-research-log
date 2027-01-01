# Wishart 半幂主定理的独立审查

2027-01-02 · 审查对象为 [半幂主证明，固定提交 b0d48a9](https://github.com/IhreAugen/wishart-research-log/blob/b0d48a95af2248ab9a9ca9a649231b54dbc45c12/wishart/2027-01-01/half_power_general.md)。本文由 ChatGPT 对 Dot 的推导重新复核，尚待独立人工审阅。下文的 $`N`$ 总指样本行数，$`k,\ell`$ 为两个目标宽度。文献里的 $`p`$ 有时指总维数，这里只用作宽端幂。

**结论。** 在各行独立同分布、中心实高斯、共同行协方差严格正定的模型下，主定理成立。审查未发现影响结论的漏洞。原稿应明写各行具有同一协方差，并将局部判据失效的范围限定为 $`0<r<1`$，下面用统一的极坐标恒等式处理端点。没有核验小于半幂的所有邻域定理，也没有对整个项目作优先权认证。

## 1. 定理与最小非平凡例子

设 $`[X,B,C]`$ 的 $`N`$ 个行向量独立同分布于 $`\mathcal N(0,\Sigma)`$，$`\Sigma\succ0`$，列宽为 $`(1,k,\ell)`$，$`k>\ell\ge1`$。记 $`D_A=\det(A^\top A)`$。若 $`N\ge k,\ p\ge1/2,\ q>0`$，则

```math
\Psi(x)=\mathbb E[D_B^pD_C^q\mid\|X\|^2=x]
```

在 $`[0,\infty)`$ 上有连续不减版本。只要至少一个目标对 $`X`$ 的回归系数不为零，实际上对所有 $`x>0`$ 都有 $`\Psi'(x)>0`$，证明见第 5 节。若两个系数都为零，$`\Psi`$ 为常数。

$`N=k`$ 是最少非退化行数，所称最小只在 Wang 问题规定的 $`N\ge\max(k,\ell)`$ 内讨论。$`N<k`$ 时宽端行列式恒为零。最值得用来检验增量的是 $`N=k=3,\ell=2,p=1/2,q=2/3`$，并保留一般相关与任意回归系数。此时 $`D_B^{1/2}=|\det B|`$。这个例子避开了项目先前的整数宽幂、单位窄幂、单标量窄块和宽度差至少二的四类结果。

## 2. 临界行数下的条件分解

取 $`N=k`$。将 $`X`$ 的单行方差归一，对两个目标的回归残差分别做列白化。前者仅重标 $`x`$，后者仅给行列式乘上正数。白化后残差的行协方差具有单位对角块，交叉块为 $`R\in\mathbb R^{N\times\ell}`$。因为 $`\ell<N`$，可把 $`\ker R^\top`$ 的一个单位向量旋到宽端末列。高斯性使这列与其他残差全体独立。给定 $`X=y`$ 后，有

```math
 B=[E+yu^\top,\ Z+cy],\qquad C=F+yv^\top .
```

这里 $`E`$ 有 $`N-1`$ 列，$`Z\sim\mathcal N(0,I_N)`$ 与 $`(E,F)`$ 独立，残差与 $`X`$ 独立。给定 $`E`$，$`F=EA+U_0`$，$`A`$ 是固定回归矩阵，$`U_0`$ 的各行独立同分布、中心高斯且与 $`E`$ 独立。因此给定 $`E`$ 后两目标幂的期望可拆成两因子 $`W(y)G(y)`$。若未选交叉零方向就直接相乘，这一步会错。这里选取合法，且不要求 $`c=0`$。

固定满列秩的 $`E`$。设 $`H=\mathrm{col}(E)`$，单位法向量为 $`n`$，$`y=z+tn`$，$`z\in H`$，$`D_0=\det(E^\top E)`$。多线性给出 $`\det[E+yu^\top,y]=\det[E,y]=\pm\sqrt{D_0}\,t`$。给定 $`E`$ 及固定 $`y`$，$`\det B`$ 为一维高斯，均值为后式乘以 $`c`$，方差等于 $`\det((E+yu^\top)^\top(E+yu^\top))`$，这来自末列余子式向量的平方范数。

当 $`u\ne0`$，对前 $`N-1`$ 列做旋转使 $`u=(\|u\|,0,\dots,0)^\top`$。写 $`E=[e,E_*]`$，$`e`$ 表示旋转后的第一列。取 $`m\in H`$ 为垂直于 $`E_*`$ 的单位向量，投影到 $`\mathrm{span}(m,n)`$ 后，方差为 $`a(b^2+t^2)`$，其中

```math
 a=\|u\|^2\det(E_*^\top E_*),\qquad
 b=m^\top e/\|u\|+m^\top z .
```

空 Gram 行列式取 1。故令 $`r=2p,\ \mu=c\sqrt{D_0/a}`$，可得

```math
 W=a^p J(b,t),\qquad
 J(b,t)=\mathbb E|bU+t(V+\mu)|^r,
```

$`U,V`$ 为独立标准正态。法向选择产生的均值符号不影响绝对矩。$`u=0`$ 时单独用 $`W=D_0^p\mathbb E|U+ct|^r`$，无需除以 $`\|u\|`$。

## 3. 独立推导核心不等式，直接包含半幂

令 $`f(s)=\mathbb E|U+s|^r`$。定义 $`h(v,m)=\mathbb E|m+\sqrt v\,U|^r`$，$`v>0`$。直接对高斯密度求导给出 $`2h_v=h_{mm}`$，多项式增长保证微分合法。用齐次性 $`h(v,m)=v^{r/2}f(m/\sqrt v)`$ 得

```math
 f''(s)=rf(s)-sf'(s).
```

$`r\ge1`$ 时，$`f`$ 光滑、正、偶且凸。因此 $`sf'(s)\ge0`$ 且 $`0\le K=f''(s)/f(s)\le r`$。这里的 $`K`$ 是原稿第 3 节所用 $`K`$ 的 $`r`$ 倍。$`r=1`$ 时甚至有 $`f''(s)=2\varphi(s)>0`$，$`\varphi`$ 为标准正态密度。整个推导没有使用发散的负一阶绝对矩。

在 $`S=b^2+t^2>0`$ 处，设 $`b=\sqrt S\cos\theta,\ t=\sqrt S\sin\theta`$，$`s=\mu\sin\theta`$，$`\lambda=b^2/S`$。由 $`J=S^{r/2}f(s)`$ 得

```math
 J_b=bS^{r/2-1}(rf-sf'),\qquad
 \Delta J=S^{r/2-1}(r^2f-sf'+\mu^2\lambda f'').
```

第一式是直角坐标求导，第二式用二维极坐标 Laplacian。代入上面的热方程恒等式并整理，

```math
\begin{aligned}
 S\left(\frac{\Delta J}{J}-\frac{J_b^2}{J^2}\right)
 &=r(r-1)+(1+\mu^2\lambda)K-\lambda K^2\\
 &=(r-K)(r+K-1)+(1-\lambda)K^2+\mu^2\lambda K\ge0 .
\end{aligned}
```

这三项在 $`r\ge1`$ 时分别非负。$`tJ_t\ge0`$ 也成立，因为给定 $`V`$ 后对 $`U`$ 平均的函数关于 $`t`$ 偶且凸。$`b=0`$ 也适用。

**对原稿的判定。** 原稿 $`r>1`$ 的分部积分系数、旋转后均值和凹二次式均正确。主稿第 3 节把 $`0<r\le1`$ 与第一条不等式一般失效放在同一句，容易误读。准确的失效范围是 $`0<r<1`$。第 4 节通过从上取极限处理 $`r=1`$ 是合法的，仓库的[端点补充证明](https://github.com/IhreAugen/wishart-research-log/blob/b0d48a95af2248ab9a9ca9a649231b54dbc45c12/wishart/2027-01-01/half_boundary_uniform_stability.md)也单独算过该点。

**反向检查。** 在 $`b=0,t=1`$ 时，上式等于 $`r(r-1)+f''(\mu)/f(\mu)`$。当 $`0<r<1`$，若它对所有 $`\mu`$ 非负，则 $`f''\ge r(1-r)f`$。由 $`f\ge f(0)>0`$ 会推出至少二次增长，与 $`f(\mu)=O(1+|\mu|^r)`$ 矛盾。因此每个这样的 $`r`$ 都有局部判据失败点。例 $`r=1/2,\mu=3`$ 的数值为 $`-0.2846018501941`$。这个例子不否定球平均的单调性。

## 4. 窄端和非对称配方

令 $`G_\varepsilon(y)=\mathbb E[(D_C+\varepsilon)^q\mid E,X=y]`$，$`\varepsilon>0`$。对固定 $`F`$ 将 $`v`$ 沿第一列旋转，并投影到其余 $`\ell-1`$ 列的正交补。若 $`v\ne0`$ 且其余列满秩，则 $`D_C=A_0\|w\|^2`$，其中 $`w`$ 是 $`y`$ 在 $`d=N-\ell+1\ge2`$ 维子空间上的投影加固定平移，$`A_0>0`$ 为常数。若其余列降秩，行列式恒零。若 $`v=0`$，行列式与 $`y`$ 无关。非平凡情形下

```math
 \Delta\log(\varepsilon+A_0\|w\|^2)
 =\frac{2 A_0[d\varepsilon+(d-2)A_0\|w\|^2]}
 {(\varepsilon+A_0\|w\|^2)^2}\ge0 .
```

乘上任意 $`q>0`$ 保号。令 $`h=(D_C+\varepsilon)^q`$，则 $`\Delta h\ge\|\nabla h\|^2/h`$。固定 $`\varepsilon`$ 后，在 $`y`$ 的紧集上各导数有可积的高斯多项式控制。条件积分后用带权 Cauchy–Schwarz 得 $`\Delta G_\varepsilon/G_\varepsilon\ge\|\nabla\log G_\varepsilon\|^2`$。

第二个性质依赖于先固定 $`E`$。在 $`H\oplus\mathbb R n`$ 的坐标中，$`F`$ 的末行 $`g^\top`$ 独立于水平部分且均值为零，因为 $`n^\top E=0`$、条件残差的行协方差相同且行间独立。固定水平部分后，$`D_C`$ 等于

```math
 \det M+(g+tv)^\top\mathrm{adj}(M)(g+tv),\qquad M\succeq0.
```

即使 $`M`$ 奇异，$`\mathrm{adj}(M)\succeq0`$ 也由连续性成立。二次型的次水平集中心对称且凸，Anderson 不等式给出 $`G_\varepsilon(z,t)`$ 关于 $`t`$ 偶且随 $`|t|`$ 不减。这个论证没有对固定的非中心样本假定逐点单调。

在 $`W>0`$ 处令 $`A=\nabla_H\log W`$，$`B_*=\nabla_H\log G_\varepsilon`$，$`\alpha=\partial_t\log W`$，$`\beta=\partial_t\log G_\varepsilon`$。注意 $`\alpha\beta\ge0`$。保留所有交叉项有

```math
 \frac{\Delta(WG_\varepsilon)}{WG_\varepsilon}
 \ge \left(\frac{\Delta W}{W}-\|A\|^2\right)
 +\|A+B_*\|^2+\beta^2+2\alpha\beta\ge0.
```

第一个括号正是第 3 节的不等式，因为 $`b`$ 在 $`H`$ 上是单位方向的仿射坐标。$`u=0`$ 时该括号由一维凸性非负。若误把 $`\alpha^2`$ 也扣掉，就要求了不必要的全对数次调和性。

## 5. 奇异集、平均和严格性

当 $`u\ne0`$，固定 $`E`$，零点集 $`b=t=0`$ 是余维二仿射平面。在紧集内去掉半径 $`\delta`$ 的管状邻域，其侧面积为 $`O(\delta)`$。$`J`$ 的角向因子光滑，故 $`W=O(\delta^r)`$，$`\nabla W=O(\delta^{r-1})`$。对紧支撑光滑测试函数用 Green 公式，两项边界误差分别为 $`O(\delta^{r+1})`$ 与 $`O(\delta^r)`$。在 $`r=1`$ 同样消失。由此 $`WG_\varepsilon`$ 全局分布次调和。

不要先对 $`E`$ 平均关于 $`a^{-1}`$ 或 $`\mu`$ 的导数界。先在每个固定 $`E`$ 上完成分布证明，再用原始行列式的局部多项式增长界对函数值积分。对非负测试函数 $`\eta`$，积分 $`\int WG_\varepsilon\Delta\eta`$ 可用 Fubini，$`0<\varepsilon\le1`$ 的控制也独立于 $`\varepsilon`$。取极限后

```math
 H(y)=\mathbb E[D_B^p D_C^q\mid X=y]
```

在整个 $`\mathbb R^N`$ 分布次调和。残差的行旋转不变性使 $`H(y)=\Psi(\|y\|^2)`$。这里的径向性一般只在对 $`E`$ 平均之后成立。原始联合残差协方差严格正定，故 $`H`$ 是多项式增长函数的非退化高斯卷积限制在回归均值子空间上，因而实解析。可对复平移的高斯核在紧集上用一个可积的高斯包络来证明这一点。

**一个附加推论。** 对 $`x>0`$，有

```math
 0\le\Delta H=4x\Psi''(x)+2N\Psi'(x),\qquad
 \frac{d}{dx}\left[x^{N/2}\Psi'(x)\right]
    =\frac14 x^{N/2-1}\Delta H\ge0 .
```

径向光滑性给 $`x^{N/2}\Psi'(x)\to0`$ 当 $`x\downarrow0`$。这给出了所需单调性。若某正点导数为零，则它之前的整段导数都为零，解析性迫使 $`H`$ 恒定。若至少一个回归系数非零，固定单位向量 $`e`$，把该目标的加载旋到首列。在 $`y=Re`$ 上，行列式关于 $`R`$ 的二次项是非零加载长度平方乘以 $`e`$ 和其余列的 Gram 行列式，几乎处处为正。未加载目标几乎处处恒正，Fatou 引理给出乘积期望趋于无穷。故非零加载下 $`\Psi'(x)>0`$ 对每个 $`x>0`$ 成立。这个结论利用了次调和性，仅凭严格递增和解析性不能推出。这里不声称奇异残差的统一导数下界。

当 $`N>k`$ 时两个投影维数都至少为二。固定全部残差后，两个正则化因子都对数次调和，乘积也对数次调和，无需残差独立，其余平均和极限同上。对 $`T=\|X\|^2`$，取独立副本 $`T'`$，有

```math
 2\,\mathrm{Cov}(T^a,\Psi(T))
 =\mathbb E[(T^a-T'^a)(\Psi(T)-\Psi(T'))]\ge0,\quad a>0.
```

因此首标量可先分离，余下两块可用 Wang 的两块定理。此处给出 Q6.3 的具体顺序，未声称其他顺序都成立。

## 6. 文献对照与可主张范围

截至 2027-01-02，使用网页及 arXiv 全文检索，分别查了 Wishart product inequality、conditional monotonicity、successive separation、discrete shapes、noncentral Wishart determinant moments、Gaussian absolute moments 与 subharmonicity，以及 Wang、Zhao 的题名和 arXiv 编号。重点对照以下工作。检索未覆盖未公开稿件，也未完成所有语言和付费数据库的引文追踪。

| 来源 | 适用条件和本题的区别 |
|---|---|
| [H. Wang, arXiv:2611.40994](https://arxiv.org/abs/2611.40994)，Lemmas 5.2–5.4、Questions 6.2–6.3 | 问题本身与单目标比较、球平均方法都已有出处。实情形通用充分条件是总宽度减一，即本题 $`N\ge k+\ell`$。正文 Lemma 5.3 的直接假设为复或四元数情形。三块实模型的 $`N=k`$ 不由这些结论直接给出。 |
| [G. Zhao, arXiv:2612.13579v1](https://arxiv.org/abs/2612.13579v1)，Corollaries 3.1–3.2 | 比较固定边缘的协方差路径。秩一条件下相关混合对数行列式测试的充分形状为 $`\alpha\ge d+1`$，最大观测宽度 $`d=k`$，本题 $`\alpha=N=k`$。其全形状分组下尾事件比较也不等价于条件期望逐点递增。整数 $`N=k`$ 可以是 full-admissible，不能笼统说它不合法。 |
| [G. Zhao, v2](https://arxiv.org/abs/2612.13579v2)，Corollary 4.1 | 修订版给出带平移的行列式乘积界。三块满秩、宽度为 $`(1,k,\ell)`$ 时，该推论的行数假设为 $`N\ge k+1`$。其结论为无条件比较。第 4 节还归引 [C. Folkerts 的早期工作](https://doi.org/10.5281/zenodo.24366419)，这里按 Zhao 的说明记录，尚未独立取得 Folkerts 全文。 |
| [C. Genest, F. Ouimet, D. Richards, arXiv:2409.14512](https://arxiv.org/abs/2409.14512)，Theorem 3.1 | 两不相交主子式的联合矩公式，要求自由度大于两块总宽度减一。即便只看 $`B,C`$，也要 $`N>k+\ell-1`$。得出联合矩与得到给定标量的逐点序是两件事。 |
| [T. W. Anderson (1955)](https://doi.org/10.1090/S0002-9939-1955-0069229-1) 与 [A. Winkelbauer, arXiv:1209.4340](https://arxiv.org/abs/1209.4340) | 高斯平移的凸集比较与一维高斯绝对矩是既有基础工具。本文的数值检查用绝对矩的合流超几何表示，解析证明仅用热方程。 |

**范围。** 这次检索没有找到在相同量词下覆盖本命题的更早外部定理。最值得主张的增量是相邻宽度 $`(1,k,k-1)`$、$`N=k\ge3`$ 下，对任意正定协方差、非整数宽端幂 $`p\ge1/2`$ 与任意窄端幂 $`q>0`$ 的统一条件单调性。项目自身已记录 [宽差至少二](https://github.com/IhreAugen/wishart-research-log/blob/b0d48a95af2248ab9a9ca9a649231b54dbc45c12/wishart/2026-12-14-width-threshold.md)、[整数宽端](https://github.com/IhreAugen/wishart-research-log/blob/b0d48a95af2248ab9a9ca9a649231b54dbc45c12/wishart/2026-12-25-gram-tilt-lift.md)、[窄端为标量](https://github.com/IhreAugen/wishart-research-log/blob/b0d48a95af2248ab9a9ca9a649231b54dbc45c12/wishart/2026-12-27/elementary_theorem.md) 和 [单位窄端幂](https://github.com/IhreAugen/wishart-research-log/blob/b0d48a95af2248ab9a9ca9a649231b54dbc45c12/wishart/2026-12-31/scalar_first_unit_smaller_wide.md)。与这些结果取差时再排除 $`q=1`$。建议把技术贡献定位在交叉零方向、非对称微分界与条件法向单调的组合。不能据此宣称一维矩公式首创、半幂是最优指数，或已解决全部 Q6.2。

## 7. 可复算部分

运行[配套脚本](../../reproduce/2027-01-02/wishart_half_power_checks.py)，依赖 Python 3、SymPy 与 mpmath。脚本从直角坐标独立求导，检查两条链式恒等式和非负分解，再将 10 个直接积分与绝对矩公式比较，对包含 $`r=1`$ 的 100 组参数进行 55 位精度微分检验。此次最大绝对偏差约 $`1.31\times10^{-54}`$。反向测试使用第 3 节的 $`p=1/4`$。数值用于发现代数或实现错误，普遍性由上文证明给出。
