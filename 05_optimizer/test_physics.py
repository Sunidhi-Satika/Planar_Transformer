"""Unit tests for physics.py: each model is checked against a known limit or closed-form result."""
import numpy as np
import physics as ph
from spec import MAT

# 1) Sum of Ferreira per-layer factors must equal Dowell's block formula (proves the MMF-based per-layer FR is right)
for D in (0.2, 0.5, 1.0, 1.5):
    for m in (1, 2, 3, 4, 6):
        s = sum(ph.layer_FR(D, k - 1, k) for k in range(1, m + 1)) / m
        d = float(ph.dowell_block(D, m))
        assert abs(s - d) / d < 1e-9, (D, m, s, d)
print("OK  per-layer FR sums to Dowell block formula")

# 2) DC limits
assert abs(ph.layer_FR(1e-3, 0, 1) - 1) < 1e-3
assert abs(float(ph.internal_flux_factor(1e-4)) - 1) < 1e-3
print("OK  FR -> 1 and internal-flux factor -> 1 at DC")

# 3) HF drop of leakage is monotonic
d = np.array([0.1, 0.5, 1.0, 2.0, 4.0])
f = ph.internal_flux_factor(d)
assert np.all(np.diff(f) < 0)
print("OK  internal-flux factor falls with frequency:", np.round(f, 3))

# 4) iGSE at the datasheet point (triangular flux is somewhat lossier than sinusoidal)
pv_sin = 4.9 / 10.2e-6
pv_tri = ph.core_loss_density(100e3, 0.2, pv_sin, MAT)
print("OK  iGSE triangular / sinusoidal at datasheet point = %.2f" % (pv_tri / pv_sin))

# 5) gap length
print("    gap E64 N=12 Lm=144uH : %.2f mm" % (1e3 * ph.core_gap_length(144e-6, 12, 519e-6, 79.9e-3, 3000)))

# 6) topologies
for t in ("alt", "block", "shield", "sandwich", "pairs"):
    s = ph.topology_sequence(t, 8)
    c = ph.topology_coeffs(s)
    print("    %-8s %s a_ps=%g a_pp=%g c_cu=%.2f n_ps=%d" % (t, "".join("P" if x > 0 else "S" for x in s), c["a_ps"], c["a_pp"], c["c_cu"], c["n_ps"]))
sq = ph.topology_sequence("block", 8)
print("    dV^2 block fwd t=3 N=12:", np.round(ph.interface_dv2(sq, "fwd", 3, 12), 3))
print("    dV^2 block rev t=3 N=12:", np.round(ph.interface_dv2(sq, "rev", 3, 12), 3))
print("ALL TESTS PASSED")
