import re
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np

# ============================================================
# PLOT SETTINGS
# ============================================================

plt.rcParams.update({
    "text.usetex": False,
    "mathtext.fontset": "cm",
    "font.serif": ["Computer Modern Roman"],
    "font.size": 14,
})

# ============================================================
# SETTINGS
# ============================================================

# Root folder containing the ASCII subfolders and the Graphiques folder
ROOT_DIR = Path(r"C:\Users\broch\Desktop\MyWork")
ASCII_ROOT = ROOT_DIR / "ASCII"
DATA_PLOTS = ROOT_DIR / "Graphiques"

# Save figures automatically
SAVE_FIGURES = True
SHOW_FIGURES = True

# Hardening folder mapping: folder name -> label used in legends/file names
HARDENING_MAP = {
    "Kin": "Kinematic_NL",
    "Mixed_NL": "Mixed_NL",
    "Mixed_NL_L": "Mixed_NL_L",
}

# Files that must exist in every simulation folder
FILES = [
    "Sigma_Yield",
    "Sigma_XX",
    "Sigma_YY",
    "Sigma_ZZ",
    "EPL",
    "A_XX",
    "A_YY",
    "A_ZZ",
]

# Parameters to plot: key -> (y-label, short file token)
PLOT_PARAMETERS = {
    "SigmaVM": (r"$\bar{\sigma}_{VM}$ [MPa]", "VM"),
    "Sigma_Yield": (r"$\sigma_\mathrm{y}$ [MPa]", "yield"),
    "Sigma_Equivalent": (r"$\bar{\sigma}$ [MPa]", "EqStress"),
    "Alpha_Equivalent": (r"$\bar{\alpha}$ [MPa]", "alpha"),
    "EPL": (r"$\bar{\varepsilon}^\mathrm{p}$ [-]", "epsilon"),
}

# ============================================================
# HELPERS
# ============================================================

def sanitize_name(text: str) -> str:
    return re.sub(r"[^A-Za-z0-9_-]+", "_", text)


def eta_sort_key(eta_name: str):
    match = re.search(r"([-+]?\d+(?:\.\d+)?)", eta_name)
    if match:
        return float(match.group(1))
    return eta_name


def eta_label(eta_name: str) -> str:
    return rf"$\eta = {eta_name[3:]}$"


def load_ascii_vector(folder: Path, filename: str) -> np.ndarray:
    filepath = folder / f"{filename}.ascii"
    if not filepath.exists():
        raise FileNotFoundError(f"File not found: {filepath}")

    values = np.atleast_1d(np.loadtxt(filepath))
    return values


def discover_simulation_folders(ascii_root: Path):
    if not ascii_root.exists():
        raise FileNotFoundError(f"ASCII root folder not found: {ascii_root}")

    discovered = {}
    for folder_name, hardening_label in HARDENING_MAP.items():
        hardening_dir = ascii_root / folder_name
        if not hardening_dir.exists():
            raise FileNotFoundError(f"Hardening folder not found: {hardening_dir}")

        eta_dirs = [p for p in hardening_dir.iterdir() if p.is_dir()]
        if not eta_dirs:
            raise FileNotFoundError(f"No eta subfolders found in: {hardening_dir}")

        discovered[hardening_label] = {
            eta_dir.name: eta_dir for eta_dir in sorted(eta_dirs, key=lambda p: eta_sort_key(p.name))
        }
    return discovered


def load_all_data(simulation_folders):
    data = {}

    for hardening, eta_dict in simulation_folders.items():
        data[hardening] = {}

        for eta_name, folder in eta_dict.items():
            sim_data = {}
            sim_data["time"] = load_ascii_vector(folder, "time")

            for filename in FILES:
                values = load_ascii_vector(folder, filename)
                if len(values) != len(sim_data["time"]):
                    raise ValueError(
                        f"{hardening}/{eta_name}/{filename}: {len(values)} values, "
                        f"but time contains {len(sim_data['time'])} values."
                    )
                sim_data[filename] = values

            # Deviatoric stresses
            sx = sim_data["Sigma_XX"]
            sy = sim_data["Sigma_YY"]
            sz = sim_data["Sigma_ZZ"]
            mean_stress = (sx + sy + sz) / 3.0
            sxx = sx - mean_stress
            syy = sy - mean_stress
            szz = sz - mean_stress

            # Backstress components
            ax = sim_data["A_XX"]
            ay = sim_data["A_YY"]
            az = sim_data["A_ZZ"]

            # Computed quantities
            sim_data["SigmaVM"] = np.sqrt(
                1.5 * ((sxx - ax) ** 2 + (syy - ay) ** 2 + (szz - az) ** 2)
            )

            sim_data["Sigma_Equivalent"] = np.sqrt(
                1.5 * (sxx**2 + syy**2 + szz**2)
            )

            sim_data["Alpha_Equivalent"] = np.sqrt(
                1.5 * (ax**2 + ay**2 + az**2)
            )

            data[hardening][eta_name] = sim_data

    return data


def save_figure(fig, output_base: Path):
    output_base.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(output_base.with_suffix(".pdf"), bbox_inches="tight")


def make_plot(title: str, ylabel: str):
    fig, ax = plt.subplots()
    ax.set_xlabel(r"$\tau$ [s]")
    ax.set_ylabel(ylabel)
    ax.grid(True, linewidth=0.5, alpha=0.3)
    return fig, ax

# ============================================================
# PLOT ROUTINES
# ============================================================

def plot_per_hardening_all_eta(data, parameter, ylabel, token):
    outdir = DATA_PLOTS / "Par_hardening"

    for hardening, eta_dict in data.items():
        fig, ax = make_plot(
            f"{parameter} - {hardening} - all eta",
            ylabel,
        )

        for eta_name in sorted(eta_dict, key=eta_sort_key):
            sim_data = eta_dict[eta_name]
            ax.plot(sim_data["time"], sim_data[parameter], linewidth=1.5, label=eta_label(eta_name))

        ax.legend(loc="best", fontsize=10, frameon=True)
        fig.tight_layout()

        if SAVE_FIGURES:
            save_figure(fig, outdir / f"{token}_{sanitize_name(hardening)}_all_eta")


def plot_all_in_one(data, parameter, ylabel, token):
    outdir = DATA_PLOTS / "Cumul_tout"

    fig, ax = make_plot(
        f"{parameter} - all hardenings and all eta",
        ylabel,
    )

    for hardening, eta_dict in data.items():
        for eta_name in sorted(eta_dict, key=eta_sort_key):
            sim_data = eta_dict[eta_name]
            label = f"{hardening} - {eta_label(eta_name)}"
            ax.plot(sim_data["time"], sim_data[parameter], linewidth=1.2, label=label)

    ax.legend(loc="best", fontsize=8, frameon=True, ncol=2)
    fig.tight_layout()

    if SAVE_FIGURES:
        save_figure(fig, outdir / f"{token}_all_hardenings_all_eta")


def plot_compare_hardening_for_each_eta(data, parameter, ylabel, token):
    outdir = DATA_PLOTS / "Comparaison_par_eta"

    all_etas = sorted(
        {eta_name for eta_dict in data.values() for eta_name in eta_dict.keys()},
        key=eta_sort_key,
    )

    for eta_name in all_etas:
        fig, ax = make_plot(
            f"{parameter} - comparison of hardenings - {eta_name}",
            ylabel,
        )

        missing = []
        for hardening, eta_dict in data.items():
            if eta_name not in eta_dict:
                missing.append(hardening)
                continue
            sim_data = eta_dict[eta_name]
            ax.plot(sim_data["time"], sim_data[parameter], linewidth=1.5, label=hardening)

        if missing:
            print(f"Warning: eta '{eta_name}' missing for: {', '.join(missing)}")

        ax.legend(loc="best", fontsize=10, frameon=True)
        fig.tight_layout()

        if SAVE_FIGURES:
            save_figure(fig, outdir / f"{token}_compare_hardenings_{sanitize_name(eta_name)}")

# ============================================================
# MAIN
# ============================================================

def main():
    simulation_folders = discover_simulation_folders(ASCII_ROOT)
    data = load_all_data(simulation_folders)

    for parameter, (ylabel, token) in PLOT_PARAMETERS.items():
        plot_per_hardening_all_eta(data, parameter, ylabel, token)
        plot_all_in_one(data, parameter, ylabel, token)
        plot_compare_hardening_for_each_eta(data, parameter, ylabel, token)

    if SHOW_FIGURES:
        plt.show()
    else:
        plt.close("all")


if __name__ == "__main__":
    main()
