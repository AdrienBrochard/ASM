import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

# SETTINGS
ROOT_DIR = Path(r"C:\Users\broch\Desktop\MyWork")
ASCII_ROOT = ROOT_DIR / "ASCII"
DATA_PLOTS = ROOT_DIR / "Graphiques" / "HaighWestergaard"
HARDENINGS = ("Kin", "Mixed_NL_L", "Mixed_NL")
SAVE_FIGURES = True
SHOW_FIGURES = True

# Times retained from the original script; adjust to your loading history.
INSTANTS = {
    "tau0": 0.0,
    "tau1": 0.75,
    "tau3": 2.25,
    "tau4": 3.0,
}
FILES = ("time", "Sigma_Yield", "A_XX", "A_YY", "A_ZZ")
plt.rcParams.update({
    "text.usetex": False,
    "mathtext.fontset": "cm",
    "font.family": "serif",
    "font.size": 19,
})


def load_data(folder):
    result = {}
    for name in FILES:
        path = folder / f"{name}.ascii"
        values = np.atleast_1d(np.loadtxt(path))
        if values.ndim != 1 or not values.size or not np.all(np.isfinite(values)):
            raise ValueError(f"Expected a finite, nonempty vector: {path}")
        result[name] = values
    t = result["time"]
    if np.any(np.diff(t) <= 0):
        raise ValueError(f"Time must be strictly increasing: {folder}")
    if any(len(v) != len(t) for v in result.values()):
        raise ValueError(f"Incompatible vector lengths: {folder}")
    if np.any(result["Sigma_Yield"] < 0):
        raise ValueError(f"Negative yield stress: {folder}")
    return result


def discover_data():
    data = {}
    for hardening in HARDENINGS:
        folder = ASCII_ROOT / hardening
        cases = {}
        for path in folder.iterdir():
            match = re.fullmatch(r"eta([+-]?\d+(?:\.\d+)?)", path.name)
            if path.is_dir() and match:
                eta = float(match.group(1))
                if eta in cases:
                    raise ValueError(f"Duplicate eta={eta:g}: {folder}")
                cases[eta] = load_data(path)
        if not cases:
            raise ValueError(f"No eta folders in {folder}")
        data[hardening] = dict(sorted(cases.items()))
    return data


# Orthonormal deviatoric plane projection, as in the original code.
# Assumes zero shear components and von Mises yield criterion.
def project_to_plane(sxx, syy, szz):
    X = (szz - syy) / np.sqrt(2.0)
    Y = np.sqrt(2.0 / 3.0) * (sxx - 0.5 * (syy + szz))
    return X, Y


def get_values(case, t):
    times = case["time"]
    tol = 1e-9 * max(1.0, abs(t), abs(times[-1]))
    if t < times[0] - tol or t > times[-1] + tol:
        raise ValueError(f"Requested time {t:g} outside [{times[0]:g}, {times[-1]:g}]")
    # Interpolate each simulation at the same physical time.
    sigma_y, ax, ay, az = [np.interp(t, times, case[k]) for k in FILES[1:]]
    X, Y = project_to_plane(ax, ay, az)
    return X, Y, np.sqrt(2.0 / 3.0) * sigma_y


def get_circle(x, y, radius):
    theta = np.linspace(0, 2 * np.pi, 721)
    return x + radius * np.cos(theta), y + radius * np.sin(theta)


def plot_yield_surfaces(hardening, snapshots, stage, styles, limit):
    fig, ax = plt.subplots(figsize=(9, 9))
    handles = []
    initial = snapshots["tau0"]
    # Draw initial reference only if identical for every eta; at tau0
    # the colored surfaces themselves already show the initial state.
    if stage != "tau0" and all(np.allclose(v, next(iter(initial.values()))) for v in initial.values()):
        X, Y = get_circle(*next(iter(initial.values())))
        ax.plot(X, Y, color="black", linewidth=1.5, linestyle=":", zorder=2)
        handles.append(Line2D([0], [0], color="black", linestyle=":", label=r"Initial $\sigma_\mathrm{y}$"))

    for eta, (x, y, radius) in snapshots[stage].items():
        color, ls = styles[eta]
        X, Y = get_circle(x, y, radius)
        ax.plot(X, Y, color=color, linestyle=ls, linewidth=2, zorder=3)
        ax.scatter(x, y, color=color, edgecolors="black", linewidths=0.8, s=55, zorder=5)
        handles.append(Line2D([0], [0], color=color, linestyle=ls, linewidth=2,
                              marker="o", markeredgecolor="black", label=rf"$\eta = {eta:g}$"))

    axis_length = limit * 0.83
    for dx, dy, label in [(0, 1, r"$\sigma_{xx}$"),
                           (-np.sqrt(3)/2, -0.5, r"$\sigma_{yy}$"),
                           (np.sqrt(3)/2, -0.5, r"$\sigma_{zz}$")]:
        ax.annotate("", xy=(axis_length*dx, axis_length*dy), xytext=(0, 0),
                    arrowprops=dict(arrowstyle="->", color="black", linewidth=1.4), zorder=1)
        ax.text(axis_length*1.07*dx, axis_length*1.07*dy, label,
                ha="center", va="center", fontsize=25)
    ax.set(xlim=(-limit, limit), ylim=(-limit, limit),
           xlabel=r"$\sigma_{D1}$ [MPa]", ylabel=r"$\sigma_{D2}$ [MPa]")
    ax.set_aspect("equal", adjustable="box")
    ax.legend(handles=handles, fontsize=15, loc="upper right", frameon=True)
    fig.tight_layout()
    if SAVE_FIGURES:
        out = DATA_PLOTS / hardening
        out.mkdir(parents=True, exist_ok=True)
        fig.savefig(out / f"Yield_Surface_{hardening}_{stage}.pdf", bbox_inches="tight")
    if not SHOW_FIGURES:
        plt.close(fig)


def main():
    data = discover_data()
    etas = sorted({eta for cases in data.values() for eta in cases})
    colors = plt.get_cmap("tab10")
    lines = ("-", "--", "-.", ":")
    styles = {eta: (colors(i % 10), lines[i % len(lines)]) for i, eta in enumerate(etas)}
    snapshots = {}
    for hardening, cases in data.items():
        snapshots[hardening] = {}
        for stage, t in INSTANTS.items():
            snapshots[hardening][stage] = {}
            for eta, case in cases.items():
                try:
                    snapshots[hardening][stage][eta] = get_values(case, t)
                except ValueError as exc:
                    raise ValueError(f"{hardening}/eta{eta:g}/{stage}: {exc}") from exc
    # Same scale on all 12 plots for direct comparisons.
    extent = max(np.hypot(x, y) + r for h in snapshots.values()
                 for cases in h.values() for x, y, r in cases.values())
    limit = 1.4 * extent if extent > 0 else 1.0
    for hardening, stages in snapshots.items():
        for stage in INSTANTS:
            plot_yield_surfaces(hardening, stages, stage, styles, limit)
    if SHOW_FIGURES:
        plt.show()


if __name__ == "__main__":
    main()
