from unsteady import *
from metrics import st, J

fig, ax = plt.subplots(figsize=(5, 4), constrained_layout=True)
for fol, lab in [("run_c0.4_f0", "Lax"), ("run_c0.4_f0.5", "Crocco")]:
    x, t, d = line_history("corner", J, fol, "ro")
    xs = np.array([shock_metrics(x, r, st["ro1"], st["ro2"])["xs"] for r in d])
    ok = np.isfinite(xs) & (t > 0) & (st["Us"] * t < 1.0)   # CHANGE: same XMAX as metrics.py
    ax.plot(t[ok] * 1e3, xs[ok] - st["Us"] * t[ok], label=lab)
ax.set(xlabel="t [ms]", ylabel="shock position error [m]")
ax.legend(); fig.savefig("fig_laxcrocco.png", dpi=200)