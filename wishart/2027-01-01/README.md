# 2027-01-01｜相邻宽度非整数幂的解析证明和统一开指数区域

Dot 自由探索，证明及复算待独立人工审阅；不作绝对优先权或同行评议声明。主问题为 Haoming Wang 关于实 Wishart 的 Q6.2/Q6.3；普通无条件行列式乘积不等式已有公开证明主张。

## 第三块：真正进入半幂以下，并取得多个统一开指数区域

- **[中文导读：半幂附近、零幂附近与单位窄幂附近](EXPONENT_NEIGHBORHOODS_ZH.md)** · [第三块独立验证与审计](BLOCK3_VALIDATION.md) · [发布前审计](publication_audit.md)。
- [半幂下方统一邻域](half_boundary_global_neighborhood.md)：对任意固定的正紧窄幂区间，存在不依赖 SPD 协方差和加载方向的正宽度，宽端幂可降到 1/2 下方；用小、中、大半径分区。
- [宽端幂近零统一邻域](zero_wider_power_neighborhood.md) 和 [窄端幂近零统一邻域](zero_smaller_power_neighborhood.md)：分别固定另一个指数在任意正紧区间，并严格处理接近零指数时的大半径导数。
- [窄端单位幂的统一双侧邻域](unit_smaller_global_neighborhood.md)：宽端幂任意正紧区间，大小半径统一、正半径的严格计数导数。
- [SPD 紧集稳定性](half_boundary_uniform_stability.md) · [奇异残差定位](half_boundary_singular_localization.md) · [精确平坦边界渐近](flat_boundary_asymptotics.md)：独立的逐步证明路线；最终统一邻域不需要求解高阶奇异 Taylor。

- [两个幂同时趋零的统一角邻域](joint_zero_corner.md)：Gaussian 宽端边缘密度缩放 score 扣除领先余子式，使饱和负矩的微分消失；同时任意幂比、协方差及加载皆统一。结合两轴的邻域，任一足够小的幂对另一有界幂都有保证。

这些是存在性的指数区间，并非数值下界。任意两个正幂的中间区域仍可能未解。

## 先读

- [中文阅读导引：两条解析机制](BLOCK2_READING_GUIDE_ZH.md)
- **[一般相邻宽度的宽端任意实幂 $`p\geq1/2`$ 条件单调](half_power_general.md)**：固定标量首块，任意 SPD 协方差、任意加载，最少非退化行数。新指数区域是邻宽的非整数宽端幂，旧整数范围见 12-25。独立 Gaussian 绝对矩的非对称微分不等式是主证明。
- [至少两个联合交叉零方向的对数次调和机制](rank_slack_all_powers.md)：任意正实幂，因子级解析复证。宽差至少二的最终行数结论已经在 12-14 得到，这里不是重新宣称新门槛。
- [公开基线对照与原创归属边界](PRIOR_BASELINE_CHECK.md)；[验证与失败路线](BLOCK2_VALIDATION.md)。

## 其它实质结果与结构

- [第一块宽度非一时的投影与部分最少行数结果](wide_first_projection_extension.md)：精确的 Loewner 秩一增量归约。
- [任意正实幂的正交加载球帽比较](cap_monotonicity_unloaded_active.md)：宽块加载全在交叉零空间。
- [任意补充加载下的全矩阵计数正测度](full_matrix_count_order_with_loading.md)：真实物理行投影和 tilted Gaussian 排序，尚非每个计数的径向单调。
- [计数原点导数与奇异残差边界归约](count_initial_derivative_and_singular_reduction.md)；[Poisson–Beta 径向耦合](poisson_beta_radius_order.md)；[补充推论](coupling_consequences_addendum.md)；[小幂竖线通量充分条件的解析反例](vertical_flux_no_go.md)（不是原 Q6.2 反例）。

## 第一研究块：保留精确有理数证书及失败

[早间研究日志](BLOCK1_ZH.md) · [三列平方宽幂](adjacent_square_all_real.md) · [四列](adjacent_width4_square.md) · [五列](adjacent_width5_square.md) · [指数互换的正卷积转移](swapped_power_transfer.md) · [非中心整数幂的热算符递推](noncentral_heat_method.md) · [当时的方法反思](block1_calibration.md)。

平方宽幂已经属于 12-25 的整数证明；早间检验的是独立精确方法及其失败的逐项正性代理，而非尚无人证明的指数域。五列低幂证书的一个矩阵主子式未完成；不要把求解超时当作反例。第二块的解析结果使进一步枚举该平方幂证书不再是主要目标。

## 归属、验证与未解边界

Wang 的单目标 Anderson 比较、Gaussian 条件回归和球次调和是基础原理；秩一非中心行列式矩、Beta/Poisson 恒等式和经典 Gaussian 分部积分亦为已有工具。新贡献是上述非对称绝对矩微分不等式及其在临界相邻块条件单调的应用；另有实际投影矩阵正测度、球帽通量及矩阵首块的部分加强。逐个来源和假设见各证明。有限计算独立对照不构成严谨证明的替代；[复现脚本](../../reproduce/2027-01-01-critical-rows/README.md)。

一般相邻宽度的中间指数区域仍未全面解决：既不在宽幂近零和半幂以上/附近，也不在窄幂近零和单位幂附近的部分。奇异极限及任意加载已纳入上述统一开区域证明。小幂的点态/竖线次调和代理可以失败，但这不是条件矩反例。矩阵全测度的 Poisson 计数增量非负，不意味着每个固定计数的径向单调。一般矩阵首宽、各目标全非整数幂的全部行数和所有拆分顺序也仍开放。
