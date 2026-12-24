# 2026-12-24：不等宽方阵临界行数的尺度梯度与 Bernstein 首拆

**Dot 独立探索。** 本次证明把相邻块宽的固定标量首拆推进至任意正定协方差、任意加载强度、任意正目标幂，条件块的幂需在 $`0<h\le1`$。这是分组不等式（Wang Q6.3）的结果，并证明 Q6.2 中标量条件矩在零加载处的曲率严格为正；不能由此宣称全部加载强度的条件单调性或 $`h>1`$ 已解决。

## 1. 一般尺度梯度定理

设有 $`n`$ 个独立实高斯行，目标块宽 $`m_j\le n`$、正实幂 $`p_j>0`$，总目标列数 $`K=\sum_jm_j`$。联合行协方差 $`S\succ0`$。记

```math
F(S)=\mathbb E_S \prod_j\det(U_j^\top U_j)^{p_j}.
```

分别白化每一块，使边缘协方差为单位阵。在这些坐标中，定义

```math
E_j=\mathrm{span}_{i\ne j}\mathrm{im}(S_{ji}),\qquad
r_j=\dim E_j .
```

这里是横跨全部其他目标块的交叉相关子空间，不包括待首拆的条件块。

**定理 1（局部）。** 若对所有目标块都有 $`r_j<n`$，则在该 $`S`$ 处，尺度梯度严格正定：

```math
\nabla_S F(S)\succ0,\qquad
D_HF(S)>0\quad(H\succeq0,\ H\ne0).
```

矩阵梯度使用对称 Frobenius 内积。白化前后的梯度经合同变换并乘正常数，故正定性不依赖坐标选择。

**推论 1（全局）。** 若 $`n\ge\max_jm_j`$，且每个宽度达到 $`n`$ 的目标块都满足 $`\sum_{i\ne j}m_i<n`$，则任何 SPD 点都符合定理 1，因而 $`S_1\succeq S_0\succ0`$ 且不相等时 $`F(S_1)>F(S_0)`$。特别地，两目标块宽度不等，$`k>l\ge1`$ 时最低行数 $`n=k`$ 已经足够。不要求残差交叉块秩亏、不要求加载对齐、不要求任何目标幂为单位幂或整数。

当两目标均为宽 $`n`$ 的方阵时，本定理也适用于交叉相关秩小于 $`n`$ 的单个 SPD 点；但沿任意尺度增量路径可能离开该秩亏集合，故不能声称全局单调。下文有精确等宽负对照。

## 2. 消去独立列，以符号翻转分解梯度

在白化坐标内作块内正交基变换，把每个 $`E_j`$ 放在前 $`r_j`$ 列。记保留列为 $`V_j`$，余下列为 $`G_j`$。由于白化和交叉块的定义，$`G_j`$ 内部为独立标准高斯列，且与全部保留列、其他块的未保留列独立。

固定全部 $`V_j`$。Gram 行列式分解（$`\Pi_{V_j}`$ 为保留列空间正交投影）：

```math
\det(U_j^\top U_j)
=\det(V_j^\top V_j)
\det(G_j^\top(I-\Pi_{V_j})G_j).
```

每个第二因子在条件化后都是 $`n-r_j`$ 行、$`m_j-r_j`$ 列的标准高斯 Gram 行列式，条件分布与保留列无关；各块独立。于是

```math
F(S)=C\,F_{\mathrm{red}}(S_{\mathrm{red}}),\qquad
C=\prod_j\mathbb E\det(W_j^\top W_j)^{p_j}>0,
```

其中 $`W_j`$ 是上述标准高斯矩阵；空列块的行列式约定为 1。**这个消元恒等式仅在当前协方差的独立列结构下，或只改变保留子空间内的协方差时使用。** 不能沿任意带交叉项的加载始终删除同一列。

关键是只需要当前点的梯度。由于 SPD Gaussian 密度的尺度导数有多项式乘 Gaussian 支配，$`F`$ 在 SPD 锥上光滑。翻转任一未保留列的符号，当前 $`S`$ 不变，而被积的 Gram 行列式积也不变，因此梯度在该列与所有其他列之间的非对角元都为零。每个未保留列是独立的单元素梯度块；将它的方差由 1 改为 $`1+s`$，对应目标 Gram 行列式乘 $`1+s`$，所以其梯度对角元为 $`p_j F(S)>0`$。保留子空间的梯度等于上式所示的 $`C\nabla F_{\mathrm{red}}`$。其保留块宽全部小于 $`n`$。只需证明这些较小目标的梯度严格正定。

## 3. 小于行数的块宽：严格尺度导数

固定非零列加载向量 $`g`$（按目标块写成 $`g_j`$），以及确定行空间位移 $`z\in\mathbb R^n`$，定义

```math
f(z)=\mathbb E_S\prod_j
\det((U_j+zg_j^\top)^\top(U_j+zg_j^\top))^{p_j}.
```

考虑所有被加载块。每块以列内正交旋转把加载排列到最后一列，最后一列幅度 $`a_j=\|g_j\|>0`$。固定其他列 $`C_j`$ 后，记补空间投影 $`Q_j=I-\Pi_{C_j}`$、$`y_j=Q_ju_j`$，其秩 $`d_j=n-r_j+1\ge2`$。整块被积函数可写为

```math
P(z)=A(U)\prod_{j:g_j\ne0}\|y_j+a_jQ_jz\|^{2p_j}.
```

$`A(U)>0`$ a.s.，包含所有未加载块和已消去列的 Gram 因子，与 $`z`$ 无关。正则化（只对被加载投影范数加 $`\epsilon>0`$）：

```math
P_\epsilon(z)=A(U)\prod_{j:g_j\ne0}
(\|y_j+a_jQ_jz\|^2+\epsilon)^{p_j}.
```

每个对数项的 Laplacian 为

```math
\Delta_z \log(\|y_j+a_jQ_jz\|^2+\epsilon)^{p_j}
=\frac{2p_ja_j^2[(d_j-2)\|y_j+a_jQ_jz\|^2+d_j\epsilon]}
{(\|y_j+a_jQ_jz\|^2+\epsilon)^2}\ge0 .
```

所以

```math
\Delta_zP_\epsilon=P_\epsilon
(\Delta_z\log P_\epsilon+\|\nabla_z\log P_\epsilon\|^2)\ge0 .
```

固定 $`\epsilon`$ 时交换与 Gaussian 期望的 Laplacian 合法：投影范数至多一，分母有下界，其他因子至多多项式增长。令 $`\epsilon\downarrow0`$。将 $`f_\epsilon(z)=\mathbb EP_\epsilon(z)`$ 写成被积函数与平移 Gaussian 密度的卷积。由于 $`P_\epsilon(0)`$ 对 $`0<\epsilon\le1`$ 有统一的多项式界，且逐点趋于原被积函数，对密度求二阶导数后可以支配收敛，故 $`\Delta f_\epsilon(0)\to\Delta f(0)`$。

严格性：在零位移、所有投影非奇异的几乎处处样本上，极限 $`\Delta P(0)\ge0`$。若有被加载的投影维数大于 2，其对数 Laplacian 即严格正。若全部被加载投影维数为 2，则看梯度和

```math
\nabla_z\log P(0)
=\sum_{j:g_j\ne0}\frac{2p_ja_jy_j}{\|y_j\|^2}.
```

至少一块加载非零。固定除该块最后一列以外的所有列，所剩一列的 Gaussian 条件协方差仍严格正定（每行 Schur 补为正，行独立）。因而 $`y_j`$ 在其补空间上具有全密度。映射 $`y\mapsto y/\|y\|^2`$ 在非零向量上单射；令梯度和等于零至多固定一个 $`y_j`$，其条件概率为零。于是 $`\Delta P(0)>0`$ a.s.。在非负的正则化 Laplacian 上使用 Fatou，得到

```math
\Delta f(0)=\lim_{\epsilon\downarrow0}\mathbb E[\Delta P_\epsilon(0)]
\ge \mathbb E[\Delta P(0)]>0.
```

该论证不直接微分奇异的分数幂，也不要求端幂大于半。

令 $`Z`$ 为独立标准高斯行空间列。协方差增量 $`S+s gg^\top`$ 等价于加入 $`\sqrt{s}Zg^\top`$。平移 Gaussian 卷积在原点光滑，且小位移 Taylor 余项在 Gaussian 平均下受多项式支配；对 $`s=0`$ 求导即

```math
D_{gg^\top}F(S)=\left.\partial_s\mathbb E f(\sqrt{s}Z)\right|_{s=0}
=\frac12\Delta f(0)>0 .
```

所有非零 $`g`$ 都成立。结合第 2 节便证明定理 1。

## 4. 标量先拆及一般 Bernstein 探针

令条件块为白化的标量 $`Z`$，目标残差 $`U`$ 与 $`Z`$ 独立，残差尺度 $`R\succ0`$。加载为 $`U+Zg^\top`$，目标边缘尺度 $`S=R+gg^\top`$，条件变量 $`X=\|Z\|^2`$。记目标 Gram 幂积 $`M`$。指数倾斜精确给出

```math
\mathbb E[e^{-uX}M]=(1+2u)^{-n/2}
F\left(R+\frac{gg^\top}{1+2u}\right),\qquad u\ge0.
```

在推论 1 的宽度条件下，尺度梯度沿整个增量路径严格正，得到

```math
\mathrm{Cov}(M,1-e^{-uX})
=(1+2u)^{-n/2}
\left[
F(R+gg^\top)-F\left(R+\frac{gg^\top}{1+2u}\right)
\right]\ge0 .
```

当 $`u>0,g\ne0`$ 时严格。对 $`u=0`$ 微分，另有 $`\mathrm{Cov}(M,X)=2D_{gg^\top}F(S)>0`$（非零加载）。

利用标量 Bernstein 函数的表示

```math
w(x)=a+b x+\int_{(0,\infty)}(1-e^{-ux})\,\mu(du),\qquad b\ge0,\ \mu\ge0,
```

在期望存在的条件下，先分开对非负项用 Tonelli，再相减，得 $`\mathrm{Cov}(M,w(X))\ge0`$；$`g\ne0`$ 且 $`w`$ 非恒定时严格。特别地，$`0<h<1`$ 时

```math
x^h=\frac{h}{\Gamma(1-h)}
\int_0^\infty(1-e^{-ux})u^{-h-1}\,du .
```

$`h=1`$ 由线性情形覆盖。于是对于三块宽度 $`(k,l,1)`$、$`k>l`$、行数 $`n=k`$，全部正目标幂 $`p,q`$ 与 $`0<h\le1`$ 下，固定先拆标量，不依赖协方差或加载方向。第二步只剩两个边缘块，使用普通两块行列式乘积不等式（Wang 2026，Q6.3 后的讨论；或本仓库前述结果）。这判定该指数范围内 Q6.3 的最小非退化行数，包括真正尚待解决的相邻宽度 $`(k,k-1,1)`$。宽度差至少二原已由 12-14 证明所有正幂，本次不重复宣称其新颖性。

例如一块宽 $`n\ge2`$，再加 $`s\le n`$ 个标量块，若各标量幂均在 $`(0,1]`$，可以预先固定标量依次先拆：每一次剩余的目标标量块数不超过 $`n-1`$，满足推论 1；最终两块照常分离。

**条件块本身为矩阵时的补充。** 若条件块宽度为 $`w\le n`$，每行 $`X_a\sim N(0,D)`$，目标行为 $`U_a+B^\top X_a`$，给定条件 Gram 矩阵 $`A=X^\top X`$ 的指数倾斜 $`e^{-\mathrm{tr}(TA)}`$、$`T\succeq0`$ 将 $`D`$ 变成

```math
D_T=(D^{-1}+2T)^{-1}\preceq D .
```

因此目标边缘协方差从 $`R+B^\top DB`$ 变成 $`R+B^\top D_T B`$，尺度单调性给同样的半群 Laplace 比较。对有表示 $`w(A)=a+\mathrm{tr}(JA)+\int[1-e^{-\mathrm{tr}(TA)}]\,\mu(dT)`$ 的矩阵 Bernstein 函数（$`J,T\succeq0`$，正测度、有限期望）可以先拆，线性 trace 项用对 $`T`$ 的正方向微分。这也覆盖 $`[\mathrm{tr}(JA)]^h`$ 的 $`0<h\le1`$ 情形。**不得把矩阵行列式正幂普遍视为 Bernstein 函数。** 此补充不推出任意宽条件块的 Q6.3 determinant-power 首拆。

## 5. 与 Q6.2 的边界、负对照

回到标量条件块。由行旋转不变性，令 $`f_r(t)=\mathbb E_R M(U+t e g^\top)`$，固定单位行方向 $`e`$。上述尺度导数与零点曲率存在精确关系：

```math
f_r''(0)=\frac2nD_{gg^\top}F(R)>0\qquad(g\ne0).
```

这对尺寸满足推论 1 的全部 SPD 残差成立；不需要独立创新邻域。与 [12-15 相邻宽弱加载](2026-12-15-gap-one-local.md)、[12-23 强加载导数](2026-12-23-dilation-score.md) 对照：两端的局部导数均严格为正，但中间的导数符号仍未由尺度梯度定理确定。新的关键是绕过中间的条件单调性，直接证明首拆在 $`0<h\le1`$ 范围的**全部**加载强度成立。

不能从 Laplace 顺序外推任意递增函数。例如 $`X\sim\mathrm{Gamma}(a,b)`$（形状、率），以适当归一化的非负有界权重 $`x^a e^{-b x}`$ 加权后变成 $`\mathrm{Gamma}(2a,2b)`$。后者 Laplace 变换对每个 $`u>0`$ 严格更小，因为 $`(1+u/(2b))^2>1+u/b`$；两者均值相等，然而后者二次矩更小。故这一顺序本身不足以比较 $`h>1`$。这是方法边界的通用概率反例，并非本 Wishart 模型的首拆反例。

等宽最低行数可能失败：单行的两个标量目标、$`p=q=1`$，残差协方差

```math
S=\begin{pmatrix}4&3\\3&4\end{pmatrix},\qquad g=(1,-1)^\top .
```

精确 Wick 给 $`F(S)=34`$、$`D_{gg^\top}F(S)=-4`$。这与 12-14 的等宽反例一致，说明不能把“不等宽”从统一尺度梯度推论中删除。

## 6. 独立特殊例：秩一相关超几何梯度

另一条直接验证取一个宽目标（任意宽 $`k\le n`$）和一个标量目标。白化后两块唯一可能的典型相关平方为 $`\tau=\rho^2\in[0,1)`$。把宽块以行列式 $`p`$ 幂加权后，配对列的平方长度由 $`\chi_n^2`$ 变为 $`\chi_{n+2p}^2`$：这是单块 Wishart 密度乘行列式幂、形状移位的结果，在最低 $`n=k`$ 也成立。标量目标与该列相关、剩余 Gaussian 噪声独立。非中心卡方的 Poisson 混合再积分 gamma 长度得到负二项混合（令 $`c=n/2`$）：

```math
\frac{F(S)}{F_{\mathrm{ind}}\det(A)^p b^q}
=(1-\tau)^{c+p+q}
\sum_{j=0}^\infty\frac{(c+p)_j(c+q)_j}{(c)_j j!}\tau^j
={}_2F_1(-p,-q;c;\tau)=H(\tau).
```

其中 $`F_{\mathrm{ind}}`$ 是两个单位尺度独立边缘矩的乘积；$`A,b`$ 是原尺度。Euler 变换给最后等号。Genest–Ouimet–Richards 的 [arXiv:2409.14512v1 Thm 3.1 Eq (9)](https://arxiv.org/html/2409.14512v1#S3) 是相同的矩阵参数公式在非奇异联合 Wishart 形状的版本；这里直接 Gaussian 列加权推导在联合 Gram 奇异的最低行数也成立。

令 $`L=H'/H`$。高斯超几何微分方程与 $`H(0)=1,H'(0)=pq/c`$ 给

```math
\tau(1-\tau)(L'+L^2)+[c+(p+q-1)\tau]L-pq=0 .
```

$`H>0`$ 来自矩期望，$`L>0`$ 可由 Euler 变换后的正系数表示（或在 $`L=0`$ 处微分方程的严格正导数）得到。白化典型配对的尺度梯度（除以正常数）为

```math
\begin{pmatrix}
p-\tau L&\rho L\\ \rho L&q-\tau L
\end{pmatrix},\qquad
B(\tau)=pq-(p+q)\tau L-\tau(1-\tau)L^2.
```

其行列式 $`B(0)=pq>0`$。若在 $`0<\tau<1`$ 有首个零点，则由微分方程在该零点上 $`L'=(\tau-c)L/[\tau(1-\tau)]`$；代入行列式导数得

```math
B'=\frac{(p+q)(c-1)L}{1-\tau}+(2c-1)L^2>0
\qquad(c\ge1).
```

首个从正值达到零的导数不能严格正，矛盾。因此 $`B>0`$；两对角元亦严格正（$`\tau L<pq/(p+q)<\min(p,q)`$）。未配对方向梯度为正，这就独立复核定理 1 在窄块宽 1、$`n\ge2`$ 的特例。这条 Riccati 路线并不是一般块宽定理的假设。

## 7. 精确复算

[复跑脚本](../reproduce/2026-12-24-check-scale-gradient.py) 使用 Cauchy–Binet 直接展开 Gram 行列式，以逐行 Gaussian Wick 递推独立计算中心矩及协方差方向导数（dual numbers）。另外直接给第一行加确定均值，展开至二阶并核对上节的零点曲率关系。两组 fixture：

- 三行、目标宽 (3,2)、端幂 (2,3)、尺度对角 8，典型配对协方差 3、−5。共有 15,600 个单项式。加载 $`g=(2,-3,1,-1,2)`$ 时，中心矩为 634529866477731840，方向导数为 3205850457032294400；配对空间贡献为 3047217990412861440，未配对贡献为 158632466619432960。独立列 Gram 积分因子恰为 192。
- 两行、目标宽 (2,1)、两端双平方，尺度对角 8，配对协方差 7；$`g=(1,2,-3)`$ 中心矩为 233975808，方向导数为 369782784。配对／未配对贡献分别为 135806976、233975808。

两个 fixture 各有三个加载方向，分别覆盖混合、纯未配对、纯配对；全部分解与二次系数等式严格通过。逐个计算梯度条目验证非配对非对角元为零、两个对角元和配对块行列式严格为正。另有上述等宽负对照。Riccati 交叉点公式由 SymPy 化简核对；四组非整数幂、相关平方高至 0.99 的负二项正项递推与超几何数值比较相对误差小于 $`10^{-60}`$（70 位计算），仅作为公式 smoke test；任意正实幂的结论来自解析证明。

## 8. 原始文献与下一步

- Haoming Wang，[A subharmonicity principle with applications to product inequalities, arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1#Sx1.Thmquestion2)，§4.2–4.3 及 Q6.2–6.3。对数次调和与 Bessel 余维至少二的比较是其证明机制，也是本仓库 12-14 的既有路线。新步骤是仅在中心协方差点用交叉相关子空间消元和符号对称来证明**全尺度梯度**，使最小行数的标量 Bernstein 首拆覆盖全部相邻不等宽 SPD 协方差。Wang 对 Q6.3 的通用充分行数是完整总列数减一；这里在所述幂范围和结构下达到最少非退化行数；不主张解决一般问题或取得优先权。
- Guangqian Zhao，[Joint Responses and Induced Wishart Orders, arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1#S3)，Eq (2.7)–(2.8) 已给出尺度梯度与 Laplace/trace 比较的联系；Cor. 3.1 的秩一分组充分性要求行数至少为最大观察宽度加一，其 §3.1 后的例子展示等宽最大宽度行数时失败。本文的新内容不是指数倾斜方法，而是当较宽目标与其他目标总宽不等且满足定理尺寸条件时，用匹配子空间消去所有无关列在最低行数证明严格尺度单调。
- Christian Genest、Frédéric Ouimet、Donald Richards，[On the Gaussian product inequality conjecture for disjoint principal minors of Wishart random matrices, arXiv:2311.00202v3 Thm 3.29](https://arxiv.org/html/2311.00202v3)：该定理利用两组矩阵 Bernstein 函数和独立对照的联合 Laplace 序。本文只在先拆块一侧使用 Bernstein 表示，目标是一般正 determinant 幂积，依靠上述新的中心尺度梯度产生所需倾斜序，不把 Bernstein 技巧当作新贡献。
- 经典超几何 Euler 变换、微分方程与端点公式见 NIST DLMF [§15.8](https://dlmf.nist.gov/15.8) 与 [§15.10](https://dlmf.nist.gov/15.10)。本仓库 [12-16 单位幂梯度](2026-12-16-unit-endpoint.md) 的正性仅需一个目标端幂为 1；这里移除了这一约束。

研究校准：今天没有证明整条条件曲线单调。尺度 Loewner 序足以直接证明真正的 Q6.3 首拆，所以不需要继续通过网格怀疑 $`0<h\le1`$ 的一般相邻宽首拆。下一步，若目标仍是 Q6.2 或标量幂 $`h>1`$ 的 Q6.3，必须分析中间强度的条件导数、或寻找超出 Laplace 顺序的更强比较；以第 5 节的概率负对照防止错误外推。条件单调性失败并不自动否定分组不等式。
