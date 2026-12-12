from unsteady import *

case = "corner"
IDX = [5, 25, 33, 60]            # CHANGE: snapshot numbers (t = idx*0.05 ms)
P1 = 100e3                       # reference pressure p1 [Pa] (right state)

x, y = read_mesh(case); ni, nj = x.shape
files = list_snaps(case)
data = [read_snap(files[k], ni, nj) for k in IDX]

def panel_figure(field, label, cmap, lim, fname):
    """2x2 contour figure of one quantity at the four chosen times."""
    fig, axs = plt.subplots(2, 2, figsize=(10, 6), constrained_layout=True)
    for ax, (t, q) in zip(axs.flat, data):
        f = field(secondary(q))
        m = ax.pcolormesh(x, y, f, shading="gouraud", cmap=cmap,
                          vmin=lim[0], vmax=lim[1])
        ax.set_aspect("equal")
        ax.set_title(f"t = {t*1e3:.2f} ms")
        ax.set_xlabel("x [m]"); ax.set_ylabel("y [m]")
    fig.colorbar(m, ax=axs, orientation="horizontal", shrink=0.6, label=label)
    fig.savefig(fname, dpi=200)
    plt.close(fig)

panel_figure(lambda s: s["mach"], "Mach number", "viridis", (0, 1.5), "fig_mach.png")
panel_figure(lambda s: s["p"] / P1, r"$p/p_1$", "magma", (0.5, 3.0), "fig_pressure.png")