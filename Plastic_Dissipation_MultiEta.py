"""Plastic stress power, following report Eq. (2.18), small-strain associated J2."""
from pathlib import Path
import re
import numpy as np
import matplotlib.pyplot as plt

ROOT = Path(r'C:\Users\broch\Desktop\MyWork')
MODELS = {'Kin':'Kinematic_NL', 'Mixed_NL_L':'Mixed_NL_L', 'Mixed_NL':'Mixed_NL'}
ETAS = [0, 100, 200, 300]
OUT = ROOT / 'Graphiques' / 'Plastic_Dissipation'
SHOW_FIGURES = False
ZOOM_END = 5.0
plt.rcParams.update({'text.usetex':False, 'mathtext.fontset':'cm', 'font.family':'serif', 'font.size':17})


def load(folder, name):
    path = folder / (name + '.ascii')
    x = np.loadtxt(path, ndmin=1)
    if x.ndim != 1 or not np.all(np.isfinite(x)):
        raise ValueError(f'Expected a finite single-column vector: {path}')
    return x


def calculate(folder):
    t = load(folder, 'time')
    p = load(folder, 'EPL')
    stress = np.column_stack([load(folder, 'Sigma_'+c) for c in ('XX','YY','ZZ')])
    alpha = np.column_stack([load(folder, 'A_'+c) for c in ('XX','YY','ZZ')])
    if len(t)<2 or len(p)!=len(t) or len(stress)!=len(t) or len(alpha)!=len(t):
        raise ValueError(f'Incompatible vector lengths: {folder}')
    dt = np.diff(t)
    if np.any(dt<=0):
        raise ValueError(f'Time must be strictly increasing: {folder}')
    dp = np.diff(p)
    if np.any(dp < -1e-10):
        raise ValueError(f'EPL must be accumulated plastic strain: {folder}')
    dp = np.maximum(dp, 0)  # roundoff only
    # Midpoint stress and backstress for interval-average power.
    sig = (stress[1:] + stress[:-1])/2
    a = (alpha[1:] + alpha[:-1])/2
    s = sig - sig.mean(axis=1, keepdims=True)
    a = a - a.mean(axis=1, keepdims=True)
    q = s-a
    vm = np.sqrt(1.5*np.sum(q*q, axis=1))
    active = dp > 0
    if np.any(active & (vm <= 1e-12)):
        raise ValueError(f'Undefined plastic flow direction: {folder}')
    rate = np.zeros_like(dt)
    rate[active] = 1.5 * np.sum(sig[active]*q[active], axis=1)/vm[active] * dp[active]/dt[active]
    return t, rate


def plot(data, cases, name):
    # Separate full history and zoom, matching figures 2.6/2.7.
    for zoom in (False, True):
        fig, ax = plt.subplots(figsize=(7.4,4.7))
        for model, eta, label, color, ls in cases:
            t, d = data[model,eta]
            ax.stairs(d,t, label=label, color=color, linestyle=ls, linewidth=1.5, baseline=None)
        ax.set_xlabel(r'$\tau$ [s]')
        ax.set_ylabel(r'$\mathcal{D}$ [MPa/s]')
        ax.set_xlim(0, ZOOM_END if zoom else max(data[m,e][0][-1] for m,e,*_ in cases))
        ax.grid(True, linewidth=.5, alpha=.25)
        ax.legend(loc='best', fontsize=10 if len(cases)>4 else 13, ncol=2 if len(cases)>4 else 1)
        fig.tight_layout()
        dest = OUT / (name + ('_Zoom' if zoom else '') + '.pdf')
        dest.parent.mkdir(parents=True, exist_ok=True)
        fig.savefig(dest, bbox_inches='tight')
        if not SHOW_FIGURES:
            plt.close(fig)


def main():
    data = {(m,e):calculate(ROOT/'ASCII'/m/f'eta{e}') for m in MODELS for e in ETAS}
    colors = dict(zip(ETAS, ['tab:blue','tab:orange','tab:green','tab:red']))
    styles = dict(zip(MODELS,['-','--','-.']))
    for m in MODELS:
        plot(data, [(m,e,rf'$\eta = {e}$',colors[e],'-') for e in ETAS], f'Par_hardening/D_{m}')
    for e in ETAS:
        plot(data, [(m,e,MODELS[m],f'C{i}','-') for i,m in enumerate(MODELS)], f'Comparaison_par_eta/D_eta{e}')
    plot(data, [(m,e,MODELS[m]+rf' — $\eta = {e}$',colors[e],styles[m]) for m in MODELS for e in ETAS], 'Cumul_tout/D_All')
    if SHOW_FIGURES:
        plt.show()

if __name__ == '__main__':
    main()
