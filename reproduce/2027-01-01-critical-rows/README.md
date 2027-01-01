# Reproduction scripts for January 1, 2027

See the research [reading guide](../../wishart/2027-01-01/README.md). Morning block1 is independent exact polynomial certificate work; block2 is the analytic proof and targeted checks/proxy failures. The block1 scripts are not required for the block2 analytic theorem.

# Replaying the analytic block 2 checks (January 1)

All theorem proofs are textual analytic arguments; the replays check identities and independent numerical values, never replace proof. Reproduce in the directory `block2/` below this file with Python 3 and `numpy`, `scipy`, `sympy`, `mpmath`. Existing JSON summaries and stdout logs are retained. To rerun, use one CPU thread (`OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1`).

Fast exact / high-precision independent checks:

```bash
python verify_half_power_general.py
python verify_rank_slack.py
python verify_wide_first_projection.py
python verify_initial_and_singular.py
python verify_poisson_beta_radius.py
python audit_vertical_flux_failure.py
```

The following additionally draw fixed Sobol Gaussian samples (minutes, bounded), and are independent numerical cross-checks not proof of universal sign:

```bash
python check_conditional_reduction_qmc.py
python verify_full_matrix_count_order.py
```

Discovery-only optional failure probes (bounded with timeout and single thread; preserve output/failed signs, do not treat optimizer as a mathematical proof): `rank_slack_probe.py`, `cone_flux_probe.py`, `transverse_flux_probe.py`, `adjacent_fractional_open_search.py`, `fixed_count_stress.py`, `two_row_elasticity_probe.py`. In block2 validation note see how each discovery score was independently checked. Main analytic results do not require these scripts.

The normalized half-power proof code handles r=2p>1 then p=1/2 by continuity (do not calculate the unregularized r−2 moment at r=1). For the D-dimensional rank-slack proof, all r>0 and D>=2 ensure D+r−2>0. The D=1 small-r diagnostic is based on derivatives of actual special-function moments, not a divergent unregularized negative moment. All exact sign proofs use analytic inequalities and elementary exact algebra.


## Block 3: open exponent neighborhoods

Run the six `verify_*.py` scripts in block3 (listed in [REPLAY.md](../../REPLAY.md)) with single-threaded BLAS. They reproduce exact identities and finite diagnostics for mean absorption, unit-slice coefficient margins, flat boundary asymptotics, and signed-kernel cancellation. The new proof is in the [day's index](../../wishart/2027-01-01/README.md). Some original quadrature endpoint ratios converge slowly, and the independently rescaled calculation is retained; neither is the proof of the asymptotic formula.

Block1 optional large Bernstein certificate scripts using FLINT need `python -m pip install python-flint==0.8.0` separately. They are not required by the main analytic proofs; one five-width low-power minor attempt timed out, recorded explicitly. The optional near-zero smaller exponent diagnostic is `python verify_zero_smaller_response.py` in block3.

Late third block: run `python verify_joint_zero_score.py` in block3 for exact Gaussian polynomial checks of the marginal-score/leading-minor cancellation, including singular residuals. See [joint-corner proof](../../wishart/2027-01-01/joint_zero_corner.md); the finite polynomial fixtures validate the exact identity, not the limiting fractional-power uniform estimates.
