# Wishart determinant-product research log

公开整理版：记录由窄参数例、失败的推广、精确证书逐步走向整数行下的逐块拆分。其中由 Dot 完成的推导和复算标为独立探索；引用的外部证明及审计分别注明来源。独立研究记录不构成优先权或同行评议声明。

- **[研究计划与当前结果（Research Plan）](RESEARCH_PLAN.md)**：从这里了解研究动机、数学问题、证明路线、已取得的结果与下一步目标。
- **[2027-01-02：半幂定理复核与严格单调性](wishart/2027-01-02/half_power_review.md)** · [英文证明](wishart/2027-01-01/half_power_general.md) · [符号与高精度检验](reproduce/2027-01-02/wishart_half_power_checks.py)。热方程直接处理半幂端点。任一目标有非零回归加载时，每个正半径处的条件矩导数都严格为正。
- **[2027-01-01：相邻宽度非整数幂的解析证明和半幂以下统一开区域](wishart/2027-01-01/README.md)** · [中文导读](wishart/2027-01-01/EXPONENT_NEIGHBORHOODS_ZH.md) · [半幂证明](wishart/2027-01-01/half_power_general.md) · [半幂下方统一邻域](wishart/2027-01-01/half_boundary_global_neighborhood.md) · [零宽幂邻域](wishart/2027-01-01/zero_wider_power_neighborhood.md) · [双零幂统一角邻域](wishart/2027-01-01/joint_zero_corner.md) · [审计](wishart/2027-01-01/BLOCK3_VALIDATION.md)。
- **[2026-12-31：单位指数新顺序定理、不等宽锐阈值与多标量正变换](wishart/2026-12-31/README.md)** · [中文导读](wishart/2026-12-31/READING_GUIDE_ZH.md) · [两宽一标量新顺序](wishart/2026-12-31/any_wide_first_unit_scalar_power.md) · [不等宽单位目标](wishart/2026-12-31/scalar_first_unit_smaller_wide.md) · [审计](wishart/2026-12-31/publication_audit.md)。
- **[2026-12-30：单位宽目标的精确条件单调临界行数](wishart/2026-12-30/README.md)** · [任意正实标量幂的证明与反例](wishart/2026-12-30/unit_wide_arbitrary_scalar_q62.md) · [中文导读](wishart/2026-12-30/READING_GUIDE_ZH.md) · [行列式条件随机序](wishart/2026-12-30/conditional_determinant_order.md) · [配对列剥离](wishart/2026-12-30/paired_column_peeling.md)。
- **[2026-12-29：最少非退化行数的顺序定理与条件单调反例](wishart/2026-12-29/README.md)** · [单宽与任意标量](wishart/2026-12-29/one_wide_separation.md) · [两宽一标量](wishart/2026-12-29/full_unit_wide_target.md) · [函数型加强](wishart/2026-12-29/increasing_first_test.md) · [中文阅读与审查路线](wishart/2026-12-29/ARTICLE_READING_ORDER_ZH.md)。
- **[2026-12-28：条件单调与逐步分离的分界](wishart/2026-12-28/README.md)** · [两行宽首的精确反例](wishart/2026-12-28/three_scalar_targets_counterexample.md) · [直接分离证明](wishart/2026-12-28/three_target_separation_tilt.md)。
- **[2026-12-27：最少非退化行数的标量首拆定理](wishart/2026-12-27/elementary_theorem.md)** · [从高斯向量读懂证明](wishart/2026-12-27/READING_GUIDE_ZH.md) · [内部审计](wishart/2026-12-27/independent_audit.md)。
- [历史日志](HISTORY.md)：按可核实日期排列，区分整体乘积、分组比较和条件单调。
- [问题起点](2026-12-06-initial-separation.md)与[12 月 6 日标量门槛](2026-12-06-scalar-threshold.md)：逐步拆分的整数行门槛。
- [2026-12-07：一端单位幂的精确结果与两端平方](wishart/2026-12-07-wishart-log.md)。
- [2026-12-08：双平方的奇异方向与精确证书](wishart/2026-12-08-wishart-log.md)。
- 2026-12-09：[一端单位幂的完整门槛证明](wishart/2026-12-09-single-unit-threshold.md)；[双平方的定向六次判定](wishart/2026-12-09-direct-split.md)。
- [2026-12-10：双平方模型的精确降维](wishart/2026-12-10-planar-reduction.md)。
- [2026-12-11：负相关的近三角子类](wishart/2026-12-11-negative-planar.md)。
- [2026-12-12：正交边界附近的拆分与条件单调](wishart/2026-12-12-polar-bands.md)。
- [2026-12-13：三行双平方的一般协方差定理](wishart/2026-12-13-general-planar.md)。
- [2026-12-14：等宽精确门槛与不等宽消元](wishart/2026-12-14-width-threshold.md)。
- [2026-12-15：相邻块宽的弱加载拆分](wishart/2026-12-15-gap-one-local.md)。
- [2026-12-16：不等宽单位幂的尺度梯度证明](wishart/2026-12-16-unit-endpoint.md) · [七组精确复算](reproduce/2026-12-16-check-unit-endpoint.py)。
- [2026-12-17：两行双平方的条件单调性](wishart/2026-12-17-two-row-squares.md) · [符号复算](reproduce/2026-12-17-verify-two-row-squares.py)。
- [2026-12-18：两行非对称端幂的标量首拆](wishart/2026-12-18-two-row-asymmetric.md) · [Gram 证书复算](reproduce/2026-12-18-verify-two-row-asymmetric.py)。
- [2026-12-19：单端秩一加载的条件单调性](wishart/2026-12-19-single-loaded.md) · [数值核对](reproduce/2026-12-19-verify-single-loaded.py)。
- [2026-12-20：一行单端加载的精确相关门槛](wishart/2026-12-20-scalar-cutoff.md) · [反例与积分核对](reproduce/2026-12-20-verify-scalar-cutoff.py)。
- [2026-12-21：三个标量块的固定顺序恰需两行](wishart/2026-12-21-three-scalar-order.md) · [复算](reproduce/2026-12-21-check-three-scalar-order.py)。
- [2026-12-22：三标量自适应首拆的精确门槛与强加载首拆](wishart/2026-12-22-adaptive-and-strong.md) · [复算](reproduce/2026-12-22-check-adaptive-strong.py)。
- [2026-12-23：尺度微分恒等式与全强度条件单调邻域](wishart/2026-12-23-dilation-score.md) · [精确复算](reproduce/2026-12-23-check-dilation-score.py) · [Sobol 核对](reproduce/2026-12-23-check-dilation-score-qmc.py)。
- [2026-12-24：不等宽临界行数的尺度梯度与 Bernstein 首拆](wishart/2026-12-24-scale-gradient.md) · [复算](reproduce/2026-12-24-check-scale-gradient.py)。
- [2026-12-25：宽端整数幂的精确门槛与 Gram 倾斜升维](wishart/2026-12-25-gram-tilt-lift.md) · [整数复算](reproduce/2026-12-25-check-gram-tilt.py) · [分数幂核对](reproduce/2026-12-25-check-gram-tilt-fractional.py)。
- [2026-12-26：非整数幂的 Markov 与正交加载子类](wishart/2026-12-26-markov-angular-loading.md) · [Markov 复算](reproduce/2026-12-26-check-markov-loading.py) · [角向复算](reproduce/2026-12-26-check-angular-loading.py)。
- [复现代码](reproduce/)：保留独立复跑脚本、明确标注的可选发现性探测和失败记录。历史轮次编号不是日期，不同轮采用的参数域可能不同。早期脚本主要核对局部推导，不自动证明文档中的完整命题。
- [复跑清单](REPLAY.md)：验证的脚本名和方法说明。

## 复跑

先执行 `python -m pip install -r requirements.txt`；再执行 `python reproduce/路径.py`。如使用 JavaScript 版本，执行 `node reproduce/路径.js`。部分精确检验在脚本所在目录生成 JSON，不需网络。积分、准蒙特卡洛和抽样结果是数值核对，不当作精确证明。

相关公开文献：[原问题](https://arxiv.org/abs/2311.00202)；[Wang 的预印本与问题 6.2–6.3](https://arxiv.org/html/2611.40994v1#Sx1.Thmquestion2)。

## 反馈与勘误

欢迎在 [GitHub Issues](https://github.com/IhreAugen/wishart-research-log/issues) 提交勘误、复现问题或相关文献。若报告复现差异，请附文件或提交、参数、运行命令和预期/实际结果；请勿贴出私人材料。
