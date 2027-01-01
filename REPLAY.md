# 复跑清单

2026-12-06：本清单的脚本均退出码 0。精确断言、积分和采样仅核对脚本实际测试的内容。

Python 3.12.16；NumPy 2.3.5；SciPy 1.17.0；SymPy 1.14.0。

- [reproduce/round-08/audit_correlated_cubic.py](reproduce/round-08/audit_correlated_cubic.py)
- [reproduce/round-08/verify_round8.py](reproduce/round-08/verify_round8.py)
- [reproduce/round-09/audit_beta_slice.py](reproduce/round-09/audit_beta_slice.py)
- [reproduce/round-09/verify_round9.py](reproduce/round-09/verify_round9.py)
- [reproduce/round-11/check_beta_diagnostic.py](reproduce/round-11/check_beta_diagnostic.py)
- [reproduce/round-11/verify_round11.py](reproduce/round-11/verify_round11.py)
- [reproduce/round-12/check_beta_diagnostic.py](reproduce/round-12/check_beta_diagnostic.py)
- [reproduce/round-12/verify_round12.py](reproduce/round-12/verify_round12.py)
- [reproduce/round-13/check_noncentral_diagnostic.py](reproduce/round-13/check_noncentral_diagnostic.py)
- [reproduce/round-13/verify_round13.py](reproduce/round-13/verify_round13.py)
- [reproduce/round-14/verify_round14.py](reproduce/round-14/verify_round14.py)
- [reproduce/round-16/verify_round16.py](reproduce/round-16/verify_round16.py)
- [reproduce/round-18/verify_round18.py](reproduce/round-18/verify_round18.py)
- [reproduce/round-20/verify_round20.py](reproduce/round-20/verify_round20.py)
- [reproduce/round-21/verify_round21.py](reproduce/round-21/verify_round21.py)
- [reproduce/round-22/verify_round22.py](reproduce/round-22/verify_round22.py)
- [reproduce/round-24/verify_round24.py](reproduce/round-24/verify_round24.py)
- [reproduce/round-28/independent.py](reproduce/round-28/independent.py)
- [reproduce/round-28/verify.py](reproduce/round-28/verify.py)
- [reproduce/round-29/independent.py](reproduce/round-29/independent.py)
- [reproduce/round-29/verify.py](reproduce/round-29/verify.py)
- [reproduce/2026-11-28-finite-q-certificate.js](reproduce/2026-11-28-finite-q-certificate.js)
- [reproduce/2026-12-02-rank-one-beta.py](reproduce/2026-12-02-rank-one-beta.py)
- [reproduce/2026-12-03-matrix-beta.py](reproduce/2026-12-03-matrix-beta.py)
- [reproduce/2026-12-04-nested-flags.py](reproduce/2026-12-04-nested-flags.py)
- [reproduce/2026-12-05-orthogonal-families.py](reproduce/2026-12-05-orthogonal-families.py)
- [reproduce/2026-12-06-dependent-endpoints.py](reproduce/2026-12-06-dependent-endpoints.py)

- [2026-12-07 两端平方的整数 Wick 核验](reproduce/2026-12-07-check-double-unit.py)

- [2026-12-08 较弱奇异方向的 630 项有理数核验](reproduce/2026-12-08-verify-weak-axis.py)。
- [2026-12-09 单位幂门槛的精确代数复算](reproduce/2026-12-09-verify-single-unit.py)
- [2026-12-09 直接拆分的比值、六次式及负对照](reproduce/2026-12-09-verify-direct-split.py)

- [2026-12-10 降维恒等式、正性下界与 18 组独立 Wick 校验](reproduce/2026-12-10-verify-planar.py)

- [2026-12-11 配方、交叉项扰动及新增 9 个精确 Wick 检查](reproduce/2026-12-11-verify-negative-planar.py)

- [2026-12-12 正交公式、Gamma 比和 5 个新增精确 Wick 对照](reproduce/2026-12-12-verify-polar.py)；[7783 盒的向内区间证书](reproduce/2026-12-12-verify-inward.js)。

- 2026-12-13：[整数 de Casteljau](reproduce/2026-12-13-verify-general-planar.py)；[独立 18 盒有理核验及 Wick 对照](reproduce/2026-12-13-audit-general-planar.py)。

本次发布前复跑了 12 月 11 至 13 日新增的五个脚本。两套一般平面核验一致，独立审计覆盖 18 盒、4,975 个有理 Bernstein 系数及两行的严格反例。

- [2026-12-14：Wick 精确反例与独立 Gram 消元](reproduce/2026-12-14-verify-width-threshold.py)。

- [2026-12-15：满秩相邻宽度的精确 Wick 回归](reproduce/2026-12-15-verify-gap-one-local.py)。

发布前，两条新增 Python 核验均通过，分别复算了等宽反例的有理符号、Gram 消元，以及满秩例中的严格正二次项。

### 2026-12-16 单位幂条件多项式

从仓库根目录运行[复算脚本](reproduce/2026-12-16-check-unit-endpoint.py)，只用 Python 标准库，需启用断言。

```sh
python3 reproduce/2026-12-16-check-unit-endpoint.py
```

程序对三行、块宽 (3,2,1)、两端单位幂的七组输入做整数 Wick 展开。每行依次输出交叉协方差、加载向量、条件多项式的一次和二次系数。零加载的两个系数均为零，另外六组的一次系数严格为正。最后一行应为 `PASS: seven rational fixtures, shift/scale/gradient identities.`。一般参数的结论见[解析证明](wishart/2026-12-16-unit-endpoint.md)。

### 2026-12-17 至 18 日 · 两行条件矩

在仓库根目录执行以下命令。依赖 NumPy 和 SymPy，请保持 Python 断言开启。

```sh
python3 reproduce/2026-12-17-verify-two-row-squares.py
python3 reproduce/2026-12-18-verify-two-row-asymmetric.py
sha256sum -c SHA256SUMS
```

macOS 可用 `shasum -a 256 -c SHA256SUMS` 执行最后一步。

| 程序 | 精确核验 | 独立数值核对 |
| --- | --- | --- |
| [双平方](reproduce/2026-12-17-verify-two-row-squares.py) | 重建[四次多项式](wishart/2026-12-17-two-row-squares.md)，核对两个二次型行列式 | 48 组，每维 5 个节点 |
| [非对称端幂](reproduce/2026-12-18-verify-two-row-asymmetric.py) | 重建两组五次多项式，验证[Gram 证书](wishart/2026-12-18-two-row-asymmetric.md)中的顺序主子式和系数符号 | 96 组，每维 6 个节点 |

两个程序都应输出 `PASS`。数值部分用 Gauss–Hermite 张量积分直接计算原条件矩，最大误差按绝对差除以预测值绝对值与 1 的较大者计算，阈值为 `1e-11`。末位随平台浮动，连续参数范围由符号证明覆盖。

### 2026-12-19 至 20 日 · 单端加载和一行门槛

从仓库根目录执行，需 NumPy、SciPy 和启用断言的 Python。

```sh
python3 reproduce/2026-12-19-verify-single-loaded.py
python3 reproduce/2026-12-20-verify-scalar-cutoff.py
```

- [12 月 19 日程序](reproduce/2026-12-19-verify-single-loaded.py)应报告 20 个径向壳和 27 个相关高斯非整数幂算例的相邻差值均为正。前者使用圆周离散积分，后者使用固定种子的 Sobol 点，均为数值核对。[一般证明](wishart/2026-12-19-single-loaded.md)
- [12 月 20 日程序](reproduce/2026-12-20-verify-scalar-cutoff.py)应报告 `PASS`。直接高斯积分与 Beta 积分在 45 组输入上交叉核对导数，另以分数运算精确验证反例中归一化二阶导数为 $`-1/8`$。[必要性与充分性证明](wishart/2026-12-20-scalar-cutoff.md)

### 2026-12-21 至 22 日 · 固定顺序、自适应首拆与强加载

```bash
python3 reproduce/2026-12-21-check-three-scalar-order.py
python3 reproduce/2026-12-22-check-adaptive-strong.py
```

- [12 月 21 日程序](reproduce/2026-12-21-check-three-scalar-order.py)需 mpmath。预期通过 8 组高精度导数核对，并用分数运算核验 Wang 反例和 8,207 组自适应网格点。[固定顺序证明](wishart/2026-12-21-three-scalar-order.md)
- [12 月 22 日程序](reproduce/2026-12-22-check-adaptive-strong.py)只需标准库。预期通过 400 组严格正定反例、51,760 组有理网格检查。两种算法应得到强加载极限矩 $`C=2555136/625`$ 和归一化协方差极限 $`10624255488/25`$。[自适应与强加载证明](wishart/2026-12-22-adaptive-and-strong.md)

网格与极限算例只核对有限输入。一般正幂的结论及其适用范围见各自的解析证明。

### 2026-12-23 · 尺度微分恒等式

```bash
python3 reproduce/2026-12-23-check-dilation-score.py
python3 reproduce/2026-12-23-check-dilation-score-qmc.py
```

- 精确脚本只需标准库；两组有理多项式分别有 200、5919 个单项式，归一化导数极限为 8、8704/625；所有系数恒等式通过。
- Sobol 脚本需要 NumPy/SciPy，固定种子 3100–3107，8 组各 $`2^{16}`$ 点及反向样本。仅用于非整数幂数值交叉检查，不能认证全协方差或邻域半径。
- [解析证明](wishart/2026-12-23-dilation-score.md)。

## 2026-12-24：尺度梯度

```bash
python3 reproduce/2026-12-24-check-scale-gradient.py
```

预期末行：`PASS all exact fixtures and numerical recurrence diagnostics`。核对两组整数 Wick 证书、等宽负对照、符号 Riccati 恒等式及四组高精度级数比较；连续实幂的普遍结论依赖解析证明，而非抽样。

## 2026-12-25：Gram 倾斜升维

```bash
python3 reproduce/2026-12-25-check-gram-tilt.py
python3 reproduce/2026-12-25-check-gram-tilt-fractional.py
```

第一个脚本用 SymPy 和标准库核对四组完整条件矩多项式及每个 j 的精确升维等式，末行为 `PASS direct Wick and independent Gram-tilt lifts`。第二个脚本用 NumPy/SciPy 的 Hermite/Laguerre 求积核对 18 组分数窄端幂，末行以 `PASS 18 fractional fixtures` 开头；相对误差阈值 2e-11。数值对照不代替 [解析证明](wishart/2026-12-25-gram-tilt-lift.md)。

## 2026-12-26：Markov 与角向加权

```bash
python3 reproduce/2026-12-26-check-markov-loading.py
python3 reproduce/2026-12-26-check-angular-loading.py
```

两脚本需要 NumPy/SciPy，角向脚本另需 mpmath。第一脚本直接矩阵/独立 Bartlett 倾斜 9 组比较，第二脚本含特殊函数校验、4 组旧整数 Wick 回归、360 个固定半径角向测试、9 组完整矩比较、非中心绝对矩方差负对照及 360 个全斜向有界数值搜索。末行分别为 `PASS paired method benchmarks` 与 `PASS angular fixtures and bounded screen; screen not a proof`。仅为数值回归，普遍结论以[解析证明](wishart/2026-12-26-markov-angular-loading.md)为准。运行会在当前目录生成 JSON 数值结果。

## 2026-12-27：Poisson 分裂与标量首拆

阅读 [严格证明](wishart/2026-12-27/elementary_theorem.md) · [中文导读](wishart/2026-12-27/READING_GUIDE_ZH.md) · [内部审计](wishart/2026-12-27/independent_audit.md) · [补充定理](wishart/2026-12-27/wide_first_extension.md)。脚本和冻结输出放在 [reproduce/2026-12-27-poisson-split](reproduce/2026-12-27-poisson-split/)。依赖 requirements.txt 中四个 Python 包。请先进入该目录运行核心核验，避免误覆盖旧结果。

```bash
cd reproduce/2026-12-27-poisson-split
python verify_laplace.py > replay_laplace.json
python verify_poisson_split.py > replay_poisson.json
python audit_independent.py > replay_independent.json
python audit_increment_high.py > replay_increment.json
# Optional larger 8 × 2^19-point replay:
python replay_poisson_refined.py > replay_refined.json
```

核心脚本含 400 组有理数高斯归约、200 个精确计数恒等式、整数 Wick 回归、55 位高精度恒等式以及直接高斯积分与独立 Poisson/Beta/复合 Poisson 采样对照。后两脚本独立检验一般 SPD 非对角协方差（n=2–4）、整数 Wick 值 158784/25 和两种指数分支的正测度增量。输出 JSON 保存具体参数、种子和误差；准蒙特卡洛只核对公式，不证明一般定理。

补充的宽端首条件化证明可用以下脚本复跑（与标量首拆主定理逻辑独立）：

```bash
python audit_wide_first_unit.py > replay_wide_unit.json
python audit_wide_first_fractional.py > replay_wide_fractional.json
python audit_wide_first_weakcorr.py > replay_wide_weakcorr.json
```

另保留先前受限变换、径向搜索、wide_first_screen.py / wide_first_gh.py / wide_first_integer.py 的数据与脚本。后两种搜索没有证明两行宽端首条件化的一般情形；误判的负数经过确定性求积纠正。详见内部审计。复跑数值输出允许平台浮点差异，脚本有断言。原始审计数据不需重写。


## 2026-12-28：两行宽首与三目标的精确门槛

阅读[总览](wishart/2026-12-28/README.md)及[发布核验](wishart/2026-12-28/publication_audit.md)。从仓库根目录执行：

```bash
cd reproduce/2026-12-28-wide-first
python block1/verify_binary_split.py
python block1/verify_three_target_counterexample.py
python block2/verify_general_binary_split.py
python block2/verify_three_unit_power_threshold.py
python block2/verify_separation_tilt.py
python block3/symbolic_audit.py
```

上述精确脚本分别检查 96 个二元整数矩、三标量严格反例和 35 个多项式比较、30 个非轴向实分裂形式、80 个原矩与 80 个导数、192 个形状移位多项式与 36 个独立原始行列式加权 Wick 公式，以及符号多项式恒等式。全部断言应通过。解析证明不依赖抽样。

可选浮点数值核对（NumPy/SciPy；与冻结输出允许微小平台差异）：

```bash
python block1/verify_weak_region.py
python block2/audit_fractional_derivative.py
python block2/search_three_gradient.py
python block2/search_unit_power_many.py
python block2/search_separation_tilt.py
```

前三项数值边界与后两项较大字典搜索只做诊断，不是全参数域证书。每个脚本只生成同名 JSON；复现发布冻结数据时建议先复制本目录，以免覆盖冻结数值。


## 2026-12-29：宽首最少行数、混合行列式及条件反例

从仓库根目录执行（脚本输出 JSON 到当前目录；建议复制同层两目录后复跑，以保护原始输出）：

```bash
cd reproduce/2026-12-29-minimal-rows/block1
python verify_one_wide.py
python verify_maximum_width.py
python verify_two_wide_units.py
python verify_two_wide_general.py
python order_example_exact.py
python explore_scalar_power.py
cd ../block2
python verify_scalar_powers.py
python verify_full_unit_target.py
python verify_auxiliary_spd.py
python verify_auxiliary_general_spd.py
python translated_auxiliary_exact.py
python reader_power_example.py
python probe_tail_test.py
python explore_both_nonunit.py
```

以上 14 个精确复算及诊断；重点为 960 个有理数全矩阵检查、162 个独立 MGF 系列恒等式、三维和四维严格正定有理反例。720 个双非单位幂有限结构化多项式及 Sturm 筛查不是一般定理。另有数值回归时从相应 block 目录运行 verify_fractional_qmc.py、verify_full_fractional_qmc.py、verify_boundary_q62.py、verify_shared_boundary.py、probe_general_power.py；较高精度重复的固定参数存于相应 refine.json，只作数值核对。search_auxiliary_counterexample.py 保留搜索过程，不构成普遍证明。见[内部审计](wishart/2026-12-29/publication_audit.md)与[解析证明](wishart/2026-12-29/README.md)。

### 同日第三轮：任意递增首测试与符号条件值证书

从仓库根目录（建议复制全部三层 block 目录复跑）：

```bash
cd reproduce/2026-12-29-minimal-rows/block3
python verify_increasing_first.py
python gap_derivative_certificate.py
# Optional numerical replay, including same-case refinement:
python verify_general_functional_qmc.py
python verify_general_functional_qmc.py --refine
# Earlier symbolic exploratory expressions, not necessary for the new proof:
python critical_gap_tail.py
python gap_tail_h.py
```

前两项分别核对 225 个形状/原始复相位 Wick 恒等式、225 个精确上阈值差，及饱和两行第一行列式值条件矩在标量整数幂 0–6 的 Bernstein 符号证书。更强的单对角 C Bernstein 检查不通过，不是 PSD 证书失败；保留于 JSON 后续审查。准蒙特卡洛以不连续阈值首测试对照原始和 Gaussian 后验矩，六个固定协方差与最大误差原参数的重复均保存。数学证明不依赖浮点数值。

## 2026-12-30：完整条件 Gram 的锐利临界值、条件行列式值及配对剥离

从仓库根目录复制本次两个复算目录到临时位置后运行（保留原始冻结 JSON；所有脚本仅写其路径内的同名 JSON，源代码不改远端）。主要符号证书和逐项检验如下：

```bash
cd reproduce/2026-12-30-critical-rows/block1
python centered_spectral_counterexample.py
python real_wick_spectral_replay.py
python verify_paired_peeling.py
python verify_mode_and_radius.py
python verify_star.py
cd ../block2
python verify_unit_targets_fullgram.py
python verify_arbitrary_scalar_threshold.py
python all_first_choices_exact.py
python cofactor_derivative_replay.py
python verify_unit_spectral_order.py
python qr_diagonal_obstruction.py
python spectral_h4_counterexample.py
python verify_spectral_integer_powers.py
python verify_detvalue_integer_powers.py
python verify_detvalue_two_paths.py
```

全 Gram 的单位幂/任意实 h 解析阈值由两条 Schur 导数证明及标量 ODE 障碍解析导出；脚本中原始 Wick 恒等式、增量、有理反例和障碍多项式用于内部独立核验。Haar 谱与行列式值的有限整数指数证书为全连续参数域的精确代数正性（只覆盖文档指定的整数指数），并非浮点抽查。旧临界 j=1 系数的额外精确有限诊断运行 `python homogeneous_gap.py`，不单独证明全部 j 的正性。其余 `check_spectrum.py`（含精确部分及数值谱比较）、`search_affine_spectral.py`、`reduce_affine_counterexample.py`、`probe_m1_saturation.py`、`probe_gap_j1.py`、`probe_spectral_arbitrary_h.py`、`probe_detvalue_real_powers.py` 为发现、精确终点构造、或浮点探索；详见对应日志，不把采样当成解析证明。参见[第三轮内部审计](wishart/2026-12-30/publication_audit.md)。

### 第三轮：配对 QR 的全维数条件行列式值扩展

```bash
cd reproduce/2026-12-30-critical-rows/block3
python verify_even_width_detvalue.py
python verify_pairQR_unit_wide.py
python verify_odd_width_mgf_crosscheck.py
python verify_fractional_shift_detvalue.py
python verify_taylor_remainders.py --cross-check
python verify_taylor_rational_points.py
```

第一项：13 个精确固定上三角余块实 Wick 检查，2 个完整原始 4×4 Gaussian 与分块 QR 检查，还包含 4/6 宽度的相位多项式与正实倾斜的精确整数目标矩。第二项：3 个活跃行子式分组的符号恒等式、9 个精确原始实 Wick/二维相位核对。第三项：奇数饱和的 32 个 MGF/直接平行行与双列相位多项式相等。另 `probe_odd_width_pair_condition.py` 与 `probe_odd_width_centered_residual.py` 是有限奇数宽参数诊断（分别记录 888 和 980 个测试），未出现负例不代表证明。

平移实幂的精确主证书还核对有理障碍多项式及严格负的有界测试导数。Taylor 余项脚本对 m=1–8 各自给出 Bernstein 系数与无限 Taylor 尾部的可核验符号纪录（并独立核对前三阶的两种代数变换），证明 h∈(m,m+1) 的完整实区间，不是把整数测试当插值。因高阶输出包含大量精确系数，运行可能需几分钟；另用独立的 GIG 矩递推在 16 个有理代入点精确核对各阶整个代数式。旧的 n=0 Bernstein 余项只用于 top subset；此前完整目标反例与新负例并非分数幂失败。

## 2026-12-31：单位指数曲面、非单位幂反例与高秩活跃块

[当日研究目录](wishart/2026-12-31/README.md) · [出版前内部审计](wishart/2026-12-31/publication_audit.md)。Python 依赖沿用根目录 requirements.txt（NumPy/SciPy/SymPy/mpmath）。所有脚本在所属目录下运行，保持 block1/block2/block3 相对位置以支持跨块导入。冻结 JSON 对照当日输出；随机化准蒙特卡洛不作为严格证明。

### 第 1 块：非单位宽端临界反例与指数平衡

```bash
cd reproduce/2026-12-31-critical-rows/block1
python verify_projected_score.py
python verify_nonunit_saturation.py
python verify_exponent_balance.py
python verify_scale_local_separation.py
python verify_integer_rankone_scale.py
python verify_scalar_first_unit_scalar.py
python verify_isolated_singleton.py
python verify_isotropic_detvalue.py
python verify_angle_detvalue_unit_wide.py
python verify_nonunit_negative_coefficient.py
```

前五个是第三块在独立目录复放的精确核心；后几项含固定整数指数范围的完整系数证书及数值核对。角平均证书整数 1–64 不自动推广至其间实数。其它 probe_*.py 是有界发现性搜索；保留精确负系数但不将之当全域导数负例。

### 第 2 块：连续正测度导数及单位指数定理

```bash
cd ../block2
python verify_scalar_first_beta_exact.py
python verify_scalar_first_beta_real.py
python verify_scalar_first_obstructions.py
python verify_scalar_first_unit_smaller_wide.py
python probe_two_wide_unit_scalar_certificate.py
python verify_multiscalar_resolvent.py
python verify_anisotropic_detvalue.py
```

精确同方差条件多项式、非中心矩及变换检查、全连续参数的整数 Bernstein 证书与分数幂 QMC 各司其职。任一个单位目标的两宽原始 Wick 和有理 Poisson 系数由第三块额外扩大。

### 第 3 块：高秩正变换、闭路与发现性诊断

```bash
cd ../block3
python verify_multiscalar_higher_rank.py
python verify_two_scalar_determinant_transform.py
python verify_determinant_quotient_loop.py
# 以下两项是发现性探测，而非证明
python probe_adjacent_fractional_reduction.py
python probe_critical_three_wide_two_scalar.py
```

高秩变换的有理展开及 60 位精度恒等式，加上六组独立标量残差、三组相关标量残差的直接 Gaussian vs. Beta/Poisson 独立采样；保留采样误差。闭路判据复放严格正定 signed triangle、精确 log LT 混合导数、几何余项界及 P 正但非 ID 的例子。有限诊断未发现新的普适反例，不将其当作正性证明。

补充余子式全矩阵变换复放：在同一 block3 目录运行 python verify_matrix_complement_cofactor.py。检查原始整数幂 Wick、分数幂余子式非中心矩、完整矩阵的非对角 Laplace 测试与两宽非单位目标的直接 Gaussian vs. Beta/Poisson 采样；并以精确有理有限和核对小幂等宽饱和符号积分，给出严格负上界。


## 2027-01-01：邻宽一般非整数幂与指数开邻域

- [当日总览](wishart/2027-01-01/README.md) · [第二块内部验证](wishart/2027-01-01/BLOCK2_VALIDATION.md) · [第三块验证、局限与失败](wishart/2027-01-01/BLOCK3_VALIDATION.md) · [复现目录说明](reproduce/2027-01-01-critical-rows/README.md)。
- 第二块的 exact 几何、Gram 投影、角度、非中心矩与 ODE 交叉核验详见目录 block2；第一块大规模有限系数证书是独立重推而非行数新结论。固定 Sobol 脚本保留采样精度与原失败控制。
- 第三块：

```bash
cd reproduce/2027-01-01-critical-rows/block3
python verify_half_boundary_stability.py
python verify_small_radius_increment.py
python verify_unit_slice_margin.py
python verify_flat_boundary_asymptotics.py
python verify_flat_scaled_quadrature.py
python verify_zero_power_cancellation.py
python verify_joint_zero_score.py
```

各脚本核对有效的精确恒等式、非整数幂差值或有界的数值诊断。几个统一开区间的存在性证明靠解析微分、不等式与紧性；脚本没有估计其宽度或把有限采样当作证明。平坦边界求积的旧端点误差与独立改进均保留。

## 2027-01-02｜半幂端点复核

[推导与边界](wishart/2027-01-02/half_power_review.md) · [独立脚本](reproduce/2027-01-02/wishart_half_power_checks.py)。在仓库根目录安装 requirements.txt 后，使用下列命令。

```sh
python -B reproduce/2027-01-02/wishart_half_power_checks.py
```

预期通过两条链式求导恒等式、三项非负分解的符号恒等式、10 个密度积分及 100 组高精度微分对照。p=1/4 的负对照约为 −0.2846018501941，仅表示该点的局部充分条件失败。脚本不验证全参数的概率论推导。
