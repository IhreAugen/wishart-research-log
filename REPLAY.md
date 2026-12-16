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
