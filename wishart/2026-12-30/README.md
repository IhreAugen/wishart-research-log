# 2026-12-30：条件 Gram 的精确临界行数、行列式随机序与配对列剥离

本日均为 **Dot 自主数学探索**，不是用户本人已完成的证明，也没有外部同行评议。下述推导及有理数证书已做内部复验，仍等待独立人类核查。文献对照不构成公开优先权承诺。研究的是 Haoming Wang 的 [Question 6.2 / Question 6.3](https://arxiv.org/html/2611.40994v1#Sx1.Thmquestion2) 特定块宽和指数族，不是原一般 Wishart 乘积不等式（已有证明主张）。

## 主要定理：单个宽目标单位指数，另一个标量目标任意正实指数

N 个独立的实中心高斯行，联合行协方差任意严格正定。三块宽度依次为 $`r,k,1`$，行数满足 $`N\ge\max(r,k)`$。设

```math
F(S)=\mathbb E\!\left[\det(B^\top B)\|Z\|^{2h}\mid A^\top A=S\right],\quad h>0.
```

对这一族，得到完整的 Q6.2 精确门槛：**除下列情形外，F 对所有严格正定协方差均有连续的 Loewner 非减版本**。

| 行数和宽度 | 标量指数 $`h`$ | 是否普遍成立 |
|---|---:|---|
| $`N>k`$ 或 $`r<k=N`$ | 任意正实数 | 是 |
| $`r=k=N\in\{1,2,3\}`$ | 任意正实数 | 否 |
| $`r=k=N=4`$ | $`0<h\le3`$ | 是 |
| $`r=k=N=4`$ | $`h>3`$ | 否 |
| $`r=k=N\ge5`$ | 任意正实数 | 是 |

否表示存在严格正定协方差的反例，不表示所有协方差都失败。正例在有非零回归加载 Gram 增量时严格。最特殊的是恰好四行的连续指数临界值 **h=3**，不只处理整数幂。第三轮再将相同精确行数门槛推广至任意非负常数平移的标量测试 (c+||Z||²)^h，h 任意正实。证明把宽单位行列式拆成非中心混合子式，把困难缩到一维投影辅助矩的方向导数；该方向的非中心卡方矩满足标量微分方程，可用两个有理障碍函数证明正性，其残差在四行时恰有 (3−h) 因子。另一个构造表明 4 行、h>3 实际可下降，并非只是充分条件不够强。2、3 行的任意正实幂反例以及 h=4 的有限严格正定四行反例已记录。

- [任意正实 h 的解析证明及临界反例](unit_wide_arbitrary_scalar_q62.md)
- [两个单位目标的较短证明（建议从此读起）](unit_wide_unit_scalar_q62.md)
- [非负平移的全实幂推广](fractional_shift_detvalue.md)
- [中文导读与审查路径](READING_GUIDE_ZH.md)
- [复算脚本](../../reproduce/2026-12-30-critical-rows/block2/verify_arbitrary_scalar_threshold.py) · [精确输出](../../reproduce/2026-12-30-critical-rows/block2/verify_arbitrary_scalar_threshold.json)

## 其他结果：与主定理区分的层次和路线

1. **行列式值条件随机序。** 任意非退化实 Wishart 矩阵给定行列式 d 后，若增大 d，可耦合两个条件 Gram 使其逐样本 Loewner 增加；同一耦合也控制各固定压缩加半正定平移的行列式之比。证明在 log 特征值固定和超平面上用同噪声 Langevin 与凸差相互作用漂移的非负非对角元。二维有初等独立构造。这个结果不保证回归目标矩自身 Loewner 单调。[证明](conditional_determinant_order.md)
2. **谱与行列式值有别。** 两个单位目标的 Haar 平均谱逐坐标单调及行列式值单调，在全部 N≥max(r,k,2) 成立，连完整 Gram 失败的饱和二、三行也包括。有限整数标量幂的谱证书及反例见补充。对二行饱和宽度 (2,2,1)，新的 QR/GIG 证书给出标量整数幂 1–16 的行列式值单调；0–6 已有另一条证明，真正新增整数范围为 7–16。第三轮用分数幂积分与余项证书再证明整个实数区间 0<h≤9，且允许任意非负平移。二行 h=4 的谱反例不破坏此行列式值结论。[单位目标谱证明](unit_targets_spectral_order.md) · [实指数边界及分层严格证书](spectral_and_detvalue_fractional_frontier.md)
3. **同一协方差的全部条件顺序可能失效。** 饱和行数 N=k≥2、宽度 (k,k,1)、幂 (k,k,1) 的某些严格正定协方差，三个首条件块的剩余条件矩均非 Loewner 单调；但用下述配对列剥离，仍有宽块优先的逐步乘积分离。N=2 的精确例：标量优先分离差 −32697/250，宽块优先分离差 +4585842/625。不能把它表述成 Q6.3 无顺序的反例。[构造与复算](all_first_choices_fail.md)
4. **成对列剥离的子类定理。** 如果两宽块可依次剥离一对回归均值被各自余列投影消掉的列，则两个宽块均取非单位正实指数时，固定宽首的逐步分离在最少非退化行数下成立；独立配对的星状多宽结构、孤立典型相关模的单调性及一个全维严格 SPD 邻域也成立。条件明确，不能推广为一般协方差结论。[证明及反例](paired_column_peeling.md)
5. **保留失败路线。** 三个单位标量目标的谱平均反例、QR 对角条件失败、旧临界矩阵扩展诊断和未关闭的任意整数递推。它们决定下一轮选择，而非正式的普遍负结论。[谱反例与加载秩约化](spectral_limits_and_rank_reduction.md) · [QR 对角反例](qr_diagonal_obstruction.md) · [旧矩阵诊断](gap_matrix_diagnostic.md)

## 第三轮新增：双列随机 QR 与 Efron 聚合

把偶数宽 r 的第一块做随机化的 2×2 分块 QR。各对角小块相互独立，它们的行列式条件分布与两行方形标准高斯完全相同（Bartlett 形状差只产生行列式权重，条件化后消掉）。每一块的对数行列式是两个独立 log χ² 之和，Efron 条件和单调定理可以聚合逐块的条件矩。

- **任意偶数首宽、任意实幂的仿射标量/trace 目标**：只给定第一行列式值的条件乘积矩不减，含饱和偶数宽 r≥4、全加载秩，且允许任意固定非中心偏置。也适用于几何凸递增目标测试。之前任意宽度的整体递增首测试不等式更弱；此处每个两列对角条件比较来自前一天二维复高斯圆平均，聚合用 Efron 1965 定理（见 Saumard–Wellner [arXiv:1404.5886](https://arxiv.org/pdf/1404.5886)，Thm. 6.1）。[证明](even_width_detvalue.md)
- **单位宽行列式和一个标量幂的条件值阶跃扩展**：任意偶数首宽 r、任意目标宽 k、N≥max(r,k)，在整个实数区间 0≤h≤9 及额外整数 10–16，标量测试允许非负平移，条件行列式值不减。Cauchy–Binet 将活跃的两个行参与的子式分成零/一/两行三种，最后一种正好化为已证两行条件值证书。实区间通过带正权的 Taylor 余项积分与无限 Taylor 系数的符号尾部证书得到，覆盖 m=0–8 的九个连续区间，共 0<h≤9；不是从整数插值。完整 Bernstein 有界测试存在反例，所以积分只用于最末子式，低阶子式另证。[分数幂与反例](fractional_shift_detvalue.md) · [余项证书](taylor_remainder_detvalue.md) · [全维数提升](pairQR_unit_wide_extension.md)
- **奇数饱和行数的未闭合路径**：剩单列时不能直接用两实方向次调和。3×3 中心标量模型已推导给定单列半径平方 R 和双列绝对行列式 g 的精确 MGF；888 个零残差及 980 个严格 SPD 残差有限整数测试中未发现 R 导数下降，另有 32 个独立多项式恒等式复算。这不是证明。[公式与诊断](odd_width_open.md)

## 可追溯记录

- [第一轮结构定理与反例](block1_record_ZH.md)
- [第二轮完整门槛与证书](block2_record_ZH.md)
- [第三轮内部审计、原始文献与验证范围](publication_audit.md)
- [复跑清单](../../REPLAY.md) · [研究总计划](../../RESEARCH_PLAN.md)

原刊或预印本的归属：Haoming Wang, *A subharmonicity principle with applications to product inequalities*, [arXiv:2611.40994v1](https://arxiv.org/html/2611.40994v1)，Q6.2/Q6.3、Sections 4–5；Christian Genest、Frédéric Ouimet、Donald Richards, *On the Gaussian product inequality conjecture for disjoint principal minors of Wishart random matrices*, [arXiv:2311.00202v3](https://arxiv.org/html/2311.00202v3)，特征值 MTP2 与整体乘积问题；Guangqian Zhao, *Joint Responses and Induced Wishart Orders*, [arXiv:2612.13579v1](https://arxiv.org/html/2612.13579v1)，Corollaries 3.1–3.2 的协方差径向比较。今日结果的固定协方差、条件变量比较与这些已知结果不是同一断言。未发现完全覆盖上述精确临界值的原始论文，检索并非穷尽。
