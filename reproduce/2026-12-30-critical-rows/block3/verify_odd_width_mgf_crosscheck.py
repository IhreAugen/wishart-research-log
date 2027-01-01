"""Independent exact centered no-residual MGF/parallel-row/phase cross-check."""
from probe_odd_width_centered_residual import polynomial
from probe_odd_width_pair_condition import condition_poly
import random,json
from pathlib import Path
rng=random.Random(12930)
ok=0
for n in [2,3,4,5]:
    for _ in range(8):
        L=[[rng.randint(-3,3) for _ in range(n)] for _ in range(3)]
        assert polynomial(L,[[0]*n for _ in range(n)])==condition_poly(L,(1,)*n)
        ok+=1
Path(__file__).with_name('odd_width_mgf_crosscheck.json').write_text(json.dumps({"exact_zero_residual_polynomial_matches":ok,"n_targets":[2,3,4,5],"scope":"MGF versus direct real Wick and pair phase; not a universal proof"},indent=2)+"\n")
print(ok)
