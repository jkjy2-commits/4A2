"""End-wall pressure: facsec = 0 against 0.5, read straight from the snapshots."""
import glob, os
import numpy as np
import matplotlib.pyplot as plt

# label: folder. The FIRST entry is the reference.
runs = {
    "sfac = 0.5": "cfl04",
    "sfac = 0.25": "sf025",
    "sfac = 0.8": "sf08",
}
X_PROBE, Y_PROBE = 0.4, 0.15      # end-wall point (m)
P1, GAM = 100e3, 1.4


def wall_history(folder, case="corner"):
    with open(os.path.join(folder, f"snapmesh_{case}.bin"), "rb") as f:
        ni, nj = np.fromfile(f, "<i4", 2)
        x = np.fromfile(f, "<f8", ni * nj).reshape((ni, nj), order="F")
        y = np.fromfile(f, "<f8", ni * nj).reshape((ni, nj), order="F")
    i, j = np.unravel_index(np.argmin(np.hypot(x - X_PROBE, y - Y_PROBE)), x.shape)
    print(f"{folder}: probe at x = {x[i, j]:.4f}, y = {y[i, j]:.4f} m")

    t, p = [], []
    for fn in sorted(glob.glob(os.path.join(folder, f"snap_{case}_*.bin"))):
        with open(fn, "rb") as f:
            t.append(np.fromfile(f, "<f8", 1)[0] * 1e3)
            q = np.fromfile(f, "<f4", 4 * ni * nj).reshape((ni, nj, 4), order="F")
        ro, roe, rovx, rovy = q[i, j].astype(float)
        p.append((GAM - 1) * (roe - 0.5 * (rovx**2 + rovy**2) / ro) / P1)
    return np.array(t), np.array(p)


fig, (full, zoom) = plt.subplots(1, 2, figsize=(10, 3.8))
ref = None
for (label, folder), style in zip(runs.items(), ["-", "--", ":"]):
    t, p = wall_history(folder)
    ref = p.max() if ref is None else ref
    print(f"  {label}: peak p/p1 = {p.max():.3f} ({100 * (p.max() - ref) / ref:+.2f}%)")
    full.plot(t, p, style, label=label)
    zoom.plot(t, p, style, label=label, marker=".")

zoom.set_xlim(0.7, 1.0)
full.set_title("Whole run")
zoom.set_title("Shock reflection")
for ax in (full, zoom):
    ax.set_xlabel("t (ms)")
    ax.set_ylabel("end-wall p/p1")
full.legend()
fig.tight_layout()
fig.savefig("facsec_comparison.png", dpi=200)