from unsteady import *

st = shock_state(1.5)
J = 50                  # CHANGE: tracking line (0-based), on the straight section
XMAX = 1.0              # CHANGE: x where the shock reaches the corner [m]

def summary(folder, case="corner"):
    x, t, d = line_history(case, J, folder, "ro")
    m = [shock_metrics(x, r, st["ro1"], st["ro2"]) for r in d]
    xs = np.array([a["xs"] for a in m])
    w  = np.array([a["width"] for a in m])
    pl = np.array([a["ro_plateau"] for a in m])
    ok = np.isfinite(xs) & np.isfinite(w) & (t > 0) & (st["Us"] * t < XMAX)
    speed = np.polyfit(t[ok], xs[ok], 1)[0]
    return dict(err_speed=100 * (speed / st["Us"] - 1),
                width=np.mean(w[ok]) / np.mean(np.diff(x)),
                err_ro=100 * (np.mean(pl[ok]) / st["ro2"] - 1))

# (label, folder, cfl, sfac, cpu seconds)  CHANGE to your runs
runs = [("Lax",    "run_c0.4_f0",   0.4, 0.5, 0.0),
        ("Crocco", "run_c0.4_f0.5", 0.4, 0.5, 0.0)]

for lab, fol, cfl, sf, cpu in runs:
    r = summary(fol)
    print(f"{lab} & {cfl} & {sf} & {r['err_speed']:+.2f} & "
          f"{r['width']:.1f} & {r['err_ro']:+.2f} & {cpu:.0f} \\\\")