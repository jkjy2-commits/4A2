"""Extension A post-processing: movies, x-t diagrams, shock tracking, probes, conservation."""
import glob, os
import numpy as np
import matplotlib
matplotlib.use("Agg")                 # render to file; no X-window needed
import matplotlib.pyplot as plt

GAM, RGAS = 1.4, 287.5
trapz = getattr(np, "trapezoid", None) or np.trapz


# ----------------------------------------------------------------- theory
def shock_state(Ms, p1=100e3, ro1=1.225, gam=GAM, rgas=RGAS):
    """Rankine-Hugoniot for a normal shock moving into stationary gas.
    Returns states for the input file plus inlet stagnation conditions."""
    a1 = np.sqrt(gam * p1 / ro1)
    Us = Ms * a1
    p2 = p1 * (1 + 2 * gam / (gam + 1) * (Ms**2 - 1))
    ro2 = ro1 * (gam + 1) * Ms**2 / ((gam - 1) * Ms**2 + 2)
    u2 = Us * (1 - ro1 / ro2)
    T2 = p2 / (ro2 * rgas)
    cp = gam * rgas / (gam - 1)
    T0 = T2 + u2**2 / (2 * cp)
    p0 = p2 * (T0 / T2) ** (gam / (gam - 1))
    out = dict(Ms=Ms, Us=Us, a1=a1, ro1=ro1, p1=p1, ro2=ro2, u2=u2, p2=p2,
               T2=T2, pstag=p0, tstag=T0, p_out=p1)
    print(f"Ms={Ms}: Us={Us:.1f} m/s | left (ro,u,p)=({ro2:.4f},{u2:.2f},{p2:.1f}) "
          f"| right=({ro1},0,{p1}) | inlet pstag={p0:.1f} Pa, tstag={T0:.2f} K, p_out={p1}")
    return out


# ----------------------------------------------------------------- I/O
def read_mesh(case, folder="."):
    with open(os.path.join(folder, f"snapmesh_{case}.bin"), "rb") as f:
        ni, nj = np.fromfile(f, "<i4", 2)
        x = np.fromfile(f, "<f8", ni * nj).reshape((ni, nj), order="F")
        y = np.fromfile(f, "<f8", ni * nj).reshape((ni, nj), order="F")
    return x, y

def list_snaps(case, folder="."):
    return sorted(glob.glob(os.path.join(folder, f"snap_{case}_*.bin")))

def read_snap(fn, ni, nj):
    """Returns time and array q[4,ni,nj] = (ro, roe, rovx, rovy)."""
    with open(fn, "rb") as f:
        t = np.fromfile(f, "<f8", 1)[0]
        q = np.stack([np.fromfile(f, "<f4", ni * nj).reshape((ni, nj), order="F")
                      for _ in range(4)]).astype(float)
    return t, q


# ----------------------------------------------------------------- flow quantities
def secondary(q, gam=GAM, rgas=RGAS):
    ro, roe, rovx, rovy = q
    vx, vy = rovx / ro, rovy / ro
    v2 = vx**2 + vy**2
    p = (gam - 1) * (roe - 0.5 * ro * v2)
    T = p / (ro * rgas)
    a = np.sqrt(gam * p / ro)
    return dict(ro=ro, vx=vx, vy=vy, p=p, T=T, a=a, mach=np.sqrt(v2) / a,
                s=np.log(p / ro**gam))        # entropy function (s - s_ref)/cv up to a constant

def grad(f, x, y):
    """Gradient on a structured curvilinear mesh (chain rule through the index-space Jacobian)."""
    fi, fj = np.gradient(f, axis=0), np.gradient(f, axis=1)
    xi, xj = np.gradient(x, axis=0), np.gradient(x, axis=1)
    yi, yj = np.gradient(y, axis=0), np.gradient(y, axis=1)
    J = xi * yj - xj * yi
    return (fi * yj - fj * yi) / J, (xi * fj - xj * fi) / J

def cell_areas(x, y):
    ax, ay = x[1:, 1:] - x[:-1, :-1], y[1:, 1:] - y[:-1, :-1]
    bx, by = x[:-1, 1:] - x[1:, :-1], y[:-1, 1:] - y[1:, :-1]
    return np.abs(0.5 * (ax * by - ay * bx))

def cell_avg(f):
    return 0.25 * (f[:-1, :-1] + f[1:, :-1] + f[:-1, 1:] + f[1:, 1:])

def section_avg(f, x, y, i):
    """Length-weighted (area) average along the i = const grid line."""
    s = np.concatenate([[0], np.cumsum(np.hypot(np.diff(x[i]), np.diff(y[i])))])
    return trapz(f[i], s) / s[-1]


# ----------------------------------------------------------------- movie frames
def make_frames(case, folder=".", outdir="frames", stride=1, p_ref=100e3,
                mach_lim=(0, 1.5), p_lim=(0.5, 3.0), k_schl=10):
    x, y = read_mesh(case, folder); ni, nj = x.shape
    files = list_snaps(case, folder)[::stride]
    gmax = 0.0                                    # fixed schlieren scale for every frame
    for fn in files[::max(1, len(files) // 10)]:
        _, q = read_snap(fn, ni, nj); gx, gy = grad(q[0], x, y)
        gmax = max(gmax, np.hypot(gx, gy).max())
    os.makedirs(outdir, exist_ok=True)
    for n, fn in enumerate(files):
        t, q = read_snap(fn, ni, nj); s = secondary(q)
        gx, gy = grad(q[0], x, y)
        schl = np.exp(-k_schl * np.hypot(gx, gy) / gmax)
        fig = plt.figure(figsize=(15, 4.5), constrained_layout=True)
        axs = fig.subplots(1, 3)
        panels = [(s["mach"], "Mach number", "viridis", mach_lim),
                  (s["p"] / p_ref, r"$p/p_1$", "magma", p_lim),
                  (schl, "Numerical schlieren", "gray", (0, 1))]
        for ax, (f, title, cm, (lo, hi)) in zip(axs, panels):
            m = ax.pcolormesh(x, y, f, shading="gouraud", cmap=cm, vmin=lo, vmax=hi)
            ax.set_aspect("equal"); ax.set_title(title)
            fig.colorbar(m, ax=ax, orientation="horizontal", pad=0.05)
        fig.suptitle(f"t = {t*1e3:.3f} ms")
        fig.savefig(os.path.join(outdir, f"frame_{n:05d}.png"), dpi=100)
        plt.close(fig)
    print("Frames written. Assemble with:\n  ffmpeg -framerate 15 -i "
          f"{outdir}/frame_%05d.png -vf \"pad=ceil(iw/2)*2:ceil(ih/2)*2\" "
          "-c:v libx264 -pix_fmt yuv420p corner.mp4")

def make_gif(outdir="frames", out="corner.gif", fps=12):
    from PIL import Image
    ims = [Image.open(f) for f in sorted(glob.glob(os.path.join(outdir, "frame_*.png")))]
    ims[0].save(out, save_all=True, append_images=ims[1:], duration=int(1000 / fps), loop=0)


# ----------------------------------------------------------------- line histories / x-t
def line_history(case, j, folder=".", var="ro"):
    """Variable along grid line j (0-based) for every snapshot -> x[ni], t[nt], data[nt,ni]."""
    x, y = read_mesh(case, folder); ni, nj = x.shape
    t, d = [], []
    for fn in list_snaps(case, folder):
        tt, q = read_snap(fn, ni, nj); s = secondary(q)
        t.append(tt); d.append(s[var][:, j])
    return x[:, j], np.array(t), np.array(d)

def xt_diagram(case, j, folder=".", var="ro", Us=None, x0=0.0, fname="xt.png", label=r"$\rho$ [kg/m$^3$]"):
    x, t, d = line_history(case, j, folder, var)
    fig, ax = plt.subplots(figsize=(6, 5), constrained_layout=True)
    m = ax.pcolormesh(x, t * 1e3, d, shading="nearest", cmap="viridis")
    if Us is not None:
        ax.plot(x0 + Us * t, t * 1e3, "r--", lw=1, label=f"theory, $U_s$={Us:.0f} m/s"); ax.legend()
    ax.set_xlabel("x [m]"); ax.set_ylabel("t [ms]"); fig.colorbar(m, label=label)
    fig.savefig(fname, dpi=200); plt.close(fig)


# ----------------------------------------------------------------- shock tracking / metrics
def crossing(x, f, level):
    """x where f (high upstream, low downstream) last falls through `level`, scanning from outlet."""
    idx = np.where(f > level)[0]
    if len(idx) == 0 or idx.max() == len(f) - 1:
        return np.nan
    k = idx.max()
    return x[k] + (level - f[k]) * (x[k + 1] - x[k]) / (f[k + 1] - f[k])

def shock_metrics(x, ro, ro_pre, ro_post):
    mid = 0.5 * (ro_pre + ro_post)
    xs = crossing(x, ro, mid)
    x90 = crossing(x, ro, ro_pre + 0.9 * (ro_post - ro_pre))
    x10 = crossing(x, ro, ro_pre + 0.1 * (ro_post - ro_pre))
    width = x10 - x90
    k = np.argmin(np.abs(x - (xs - 5 * width)))          # sample plateau 5 widths behind the shock
    return dict(xs=xs, width=width, ro_plateau=ro[k])

def track_shock(case, j, st, folder=".", x0=0.0, fname="shock_track.png"):
    """Compare numerical shock position and strength with Rankine-Hugoniot."""
    x, t, d = line_history(case, j, folder, "ro")
    m = [shock_metrics(x, row, st["ro1"], st["ro2"]) for row in d]
    xs = np.array([a["xs"] for a in m]); w = np.array([a["width"] for a in m])
    x_th = x0 + st["Us"] * t
    ok = np.isfinite(xs) & (x_th < x[-1] - 0.05 * (x[-1] - x[0]))      # before outlet interference
    fig, ax = plt.subplots(1, 3, figsize=(14, 4), constrained_layout=True)
    ax[0].plot(t * 1e3, xs, "o-", ms=3, label="computed"); ax[0].plot(t * 1e3, x_th, "r--", label="theory")
    ax[0].set(xlabel="t [ms]", ylabel="shock x [m]"); ax[0].legend()
    ax[1].plot(t[ok] * 1e3, (xs - x_th)[ok]); ax[1].set(xlabel="t [ms]", ylabel="position error [m]")
    ax[2].plot(t[ok] * 1e3, w[ok] / np.gradient(x).mean()); ax[2].set(xlabel="t [ms]", ylabel="10-90% width [cells]")
    fig.savefig(fname, dpi=200); plt.close(fig)
    speed = np.polyfit(t[ok], xs[ok], 1)[0]
    print(f"Computed shock speed {speed:.1f} m/s vs theory {st['Us']:.1f} m/s "
          f"({100*(speed/st['Us']-1):+.2f}%), mean width {np.nanmean(w[ok]):.4g} m")
    return t, xs, w


# ----------------------------------------------------------------- probes and conservation
def probe_history(case, ij_list, folder=".", var="p"):
    x, y = read_mesh(case, folder); ni, nj = x.shape
    t, out = [], []
    for fn in list_snaps(case, folder):
        tt, q = read_snap(fn, ni, nj); s = secondary(q)[var]
        t.append(tt); out.append([s[i, j] for i, j in ij_list])
    return np.array(t), np.array(out)

def section_history(case, i, folder=".", var="p"):
    x, y = read_mesh(case, folder); ni, nj = x.shape
    t, out = [], []
    for fn in list_snaps(case, folder):
        tt, q = read_snap(fn, ni, nj); out.append(section_avg(secondary(q)[var], x, y, i)); t.append(tt)
    return np.array(t), np.array(out)

def conservation_history(case, st, folder=".", fname="conservation.png"):
    """Total mass and energy per unit depth vs time. Before the shock reaches the outlet,
    dM/dt should equal the inlet mass flow rho2*u2*H (H = inlet height) - a clean check."""
    x, y = read_mesh(case, folder); ni, nj = x.shape; A = cell_areas(x, y)
    H = np.hypot(np.diff(x[0]), np.diff(y[0])).sum()
    t, M, E = [], [], []
    for fn in list_snaps(case, folder):
        tt, q = read_snap(fn, ni, nj)
        t.append(tt); M.append((cell_avg(q[0]) * A).sum()); E.append((cell_avg(q[1]) * A).sum())
    t, M, E = map(np.array, (t, M, E))
    fig, ax = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    ax[0].plot(t * 1e3, M - M[0], label="computed"); ax[0].plot(t * 1e3, st["ro2"] * st["u2"] * H * t, "r--", label="inflow x t")
    ax[0].set(xlabel="t [ms]", ylabel=r"$M - M_0$ [kg/m]"); ax[0].legend()
    ax[1].plot(t * 1e3, E - E[0]); ax[1].set(xlabel="t [ms]", ylabel=r"$E - E_0$ [J/m]")
    fig.savefig(fname, dpi=200); plt.close(fig)
    return t, M, E


# ----------------------------------------------------------------- example driver
if __name__ == "__main__":
    case = "corner"
    st = shock_state(1.5)                          # prints values for the input file
    make_frames(case, stride=1)                    # then run the ffmpeg command it prints
    xt_diagram(case, j=0, Us=st["Us"], fname="xt_wall.png")
    xt_diagram(case, j=25, Us=st["Us"], var="p", fname="xt_mid_p.png", label="p [Pa]")   # choose j mid-height
    track_shock(case, j=25, st=st)
    conservation_history(case, st)