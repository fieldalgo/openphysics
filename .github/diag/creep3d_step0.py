"""Step-0 residual and internal-force norms of the creep3d B1/B4 bar cases (diagnostic only)."""
import sys, json
import numpy as np
sys.path.insert(0, sys.argv[1])  # tests/galerkin dir
import test_creep3d as T
from galerkin import _creep3d as c3

orig = c3._Model.internal_force
log = []
def internal_force(self, stress):
    f = orig(self, stress)
    log.append((float(np.linalg.norm(f)), float(np.max(np.abs(stress)))))
    return f
c3._Model.internal_force = internal_force

out = {}
for name in ["garofalo", "anand"]:
    for n in [61, 11, 21, 41, 81, 161]:
        t = np.linspace(0.0, 3600.0, n)
        log.clear()
        try:
            h = T.bar_history(name, t, end=T.LENGTH * (T.FREE + 1e-6 * t))
            r0 = h.residual_history[0]
            status = "ok"
        except Exception as e:
            r0 = getattr(e, "history", None); status = type(e).__name__
        k0 = len(r0) if r0 else 0
        out[f"{name}-{n}"] = dict(status=status, step0_residual=list(r0) if r0 else None,
                                  step0_internal_norm_and_max_stress=log[:k0])
        print(name, n, status, "step0 residual", r0, "internal/max|sig|", log[:k0])
print("FREE", T.FREE, "end disp", T.LENGTH * T.FREE)
np.show_config()
