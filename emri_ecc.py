"""Eccentricity at plunge of EMRIs in Kerr spacetime: load the fitted Beta distributions, validate them, plot them.

Fantoccoli, Mancieri, Broggi & Gair, "Approximate eccentricity distribution at plunge for EMRIs in Kerr
spacetime and their implications in the context of the LISA mission".

Conventions
    q   = m2 / m1, with m2 = 10 Msun (so m1 = 10 / q)
    a   = MBH spin, 0 <= a <= 0.8
    x_I = cos(inclination): > 0 prograde, < 0 retrograde ("a = -0.8" in the paper is a = 0.8, x_I = -1)

Simulated grid: 2.5e-6 <= q <= 1e-3, 0 <= a <= 0.8, 0.25 <= |x_I| <= 1.
"""
import shutil
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from scipy import stats
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parent
FIT_FILE = ROOT / "data" / "beta_fit_3d.npz"
VALIDATION_DIR = ROOT / "data" / "validation_set"

M2 = 10.0                                                            # secondary mass [Msun]
M1_NODES = {"1e4": 1e4, "1e5": 1e5, "3e5": 3e5, "1e6": 1e6, "4e6": 4e6}   # simulated primaries [Msun]


def q_from_m1(m1):
    return M2 / np.asarray(m1, dtype=float)


def m1_from_q(q):
    return M2 / np.asarray(q, dtype=float)


# =====================================================================================================
# The fit
# =====================================================================================================
class BetaFit:
    """Beta distribution of e_f at any (q, a, x_I), interpolated linearly in (a, x_I, log10 m1)."""

    def __init__(self, path=FIT_FILE):
        d = np.load(path)
        self.spin_axis = d["spin_axis"]            # 17 spins, 0 ... 0.8
        self.xI_axis = d["xI_axis"]                # 8 inclinations, +-1, +-0.75, +-0.5, +-0.25
        self.log10_m1_axis = d["masses_data"]      # 5 primaries, log10(m1 / Msun)
        self.alpha_grid = d["alpha_3d"]            # alpha at the nodes, shape (17, 8, 5)
        self.beta_grid = d["beta_3d"]              # beta (gamma in the paper) at the nodes
        self.q_nodes = q_from_m1(10 ** self.log10_m1_axis)

        nodes = (self.spin_axis, self.xI_axis, self.log10_m1_axis)
        self._alpha = RegularGridInterpolator(nodes, self.alpha_grid, bounds_error=False, fill_value=None)
        self._beta = RegularGridInterpolator(nodes, self.beta_grid, bounds_error=False, fill_value=None)

    def params(self, q, a, x_I):
        """Shape parameters (alpha, beta) at (q, a, x_I); arrays broadcast."""
        q, a, x_I = np.broadcast_arrays(q, a, x_I)
        log10_m1 = np.log10(m1_from_q(q))

        # warn outside the simulated grid (the interpolant then extrapolates linearly)
        if (np.any(log10_m1 < 3.999) or np.any(log10_m1 > 6.603) or np.any(a < 0) or np.any(a > 0.8)
                or np.any(np.abs(x_I) < 0.25) or np.any(np.abs(x_I) > 1)):
            warnings.warn("(q, a, x_I) outside the simulated grid: the fit is extrapolated", stacklevel=2)

        pts = np.stack([a, x_I, log10_m1], axis=-1)
        alpha = np.maximum(self._alpha(pts), 1e-3).reshape(q.shape)     # keep the shape parameters positive
        beta = np.maximum(self._beta(pts), 1e-3).reshape(q.shape)
        return alpha[()], beta[()]                     # [()] turns 0-d arrays into plain numbers

    def distribution(self, q, a, x_I):
        """Frozen scipy.stats.beta of e_f: use .pdf, .cdf, .ppf, .rvs, .mean, ..."""
        return stats.beta(*self.params(q, a, x_I))

    def pdf(self, e, q, a, x_I):
        return self.distribution(q, a, x_I).pdf(e)

    def cdf(self, e, q, a, x_I):
        return self.distribution(q, a, x_I).cdf(e)

    def sample(self, q, a, x_I, size=None, rng=None):
        """Draw e_f. Single (q, a, x_I): `size` draws. Arrays and no size: one draw per element."""
        return np.random.default_rng(rng).beta(*self.params(q, a, x_I), size=size)


# =====================================================================================================
# Validation (Table II of the paper)
# =====================================================================================================
VALIDATION_SPINS = (0.08, 0.48, 0.78)                          # none of these is a node of the fit
VALIDATION_XI = (-1.0, -0.6, -0.35, 0.35, 0.6, 1.0)
VALIDATION_CONFIGS = [(a, x) for a in VALIDATION_SPINS for x in VALIDATION_XI]   # rows of Table II

Q_LABELS = {"1e4": "1e-3", "1e5": "1e-4", "3e5": "3.3e-5", "1e6": "1e-5", "4e6": "2.5e-6"}
Q_TEX = {"1e4": r"10^{-3}", "1e5": r"10^{-4}", "3e5": r"3.3\times10^{-5}", "1e6": r"10^{-5}",
         "4e6": r"2.5\times10^{-6}"}


def validation_file(m1_tag, a, x_I):
    """File of one validation population, e.g. ('1e4', 0.08, -0.6) -> ..._1e4_shifted_Kerr_a008_rtg_inc06.csv"""
    tag = lambda v: f"{abs(v):g}".replace("0.", "0")          # 0.08 -> '008', 0.6 -> '06', 1.0 -> '1'
    inc = "rtg" if x_I == -1 else ("rtg_" if x_I < 0 else "") + f"inc{tag(x_I)}"
    return VALIDATION_DIR / f"Final_params_{m1_tag}_shifted_Kerr_a{tag(a)}_{inc}.csv"


def load_validation(m1_tag, a, x_I):
    """One validation population at plunge (columns e_f, p_f, a_f, t_f, weight), failed evolutions removed."""
    df = pd.read_csv(validation_file(m1_tag, a, x_I))
    return df[df["e_f"] >= 0].reset_index(drop=True)          # failed evolutions have every column = -1


def n_eff(w):
    """Effective sample size of weighted samples."""
    w = np.asarray(w, dtype=float)
    return w.sum() ** 2 / np.sum(w ** 2)


def weighted_ecdf(x, w):
    """Sorted samples and their weighted empirical CDF."""
    x, w = np.asarray(x, dtype=float), np.asarray(w, dtype=float)
    i = np.argsort(x)
    return x[i], np.cumsum(w[i]) / w.sum()


def weighted_ks(e_f, w, alpha, beta):
    """Weighted K-S test against Beta(alpha, beta), Eq. (5) of the paper. Returns (D, p, n_eff)."""
    e_f, w = np.clip(np.asarray(e_f, dtype=float), 0, 1), np.asarray(w, dtype=float)
    i = np.argsort(e_f)
    e, w = e_f[i], w[i]
    F_after = np.cumsum(w) / w.sum()                     # weighted ECDF just after each sample
    F_before = F_after - w / w.sum()                     # ... and just before it
    G = stats.beta.cdf(e, alpha, beta)                   # CDF of the fit
    D = np.max(np.maximum(np.abs(F_after - G), np.abs(F_before - G)))
    n = n_eff(w)
    return D, stats.kstwobign.sf(np.sqrt(n) * D), n      # asymptotic Kolmogorov p-value at n_eff


def ks_validation(fit, m1_tag, a, x_I):
    """K-S test of one validation population against the fit at the same (q, a, x_I)."""
    df = load_validation(m1_tag, a, x_I)
    return weighted_ks(df["e_f"], df["weight"], *fit.params(q_from_m1(M1_NODES[m1_tag]), a, x_I))


def ks_table(fit):
    """K-S test on all 90 validation populations -> DataFrames (pvalue, D, n_eff); rows (a, x_I), columns q."""
    rows = [f"({a:.2f}, {x:+.2f})" for a, x in VALIDATION_CONFIGS]
    out = np.array([[ks_validation(fit, tag, a, x) for tag in M1_NODES] for a, x in VALIDATION_CONFIGS])
    frame = lambda k: pd.DataFrame(out[:, :, k], index=rows, columns=list(Q_LABELS.values()))
    return frame(1), frame(0), frame(2)


def table_ii(pvalue, neff):
    """The p-values formatted like Table II, with the mean p-value and mean n_eff per q."""
    table = pvalue.apply(lambda col: col.map("{:.2f}".format))
    table.loc["mean"] = [f"{v:.2f}" for v in pvalue.mean()]
    table.loc["mean n_eff"] = [f"{v:.0f}" for v in neff.mean()]
    return table


def critical_sample_size(D, neff, significance=0.05):
    """Per q: sample size n_crit = (K / D)^2 below which the K-S test cannot tell the fit from the data."""
    n_crit = (stats.kstwobign.isf(significance) / D) ** 2
    return pd.DataFrame({"median D": D.median().round(3), "median n_crit": n_crit.median().round(-1),
                         "min n_crit": n_crit.min().round(-1), "mean n_eff": neff.mean().round()}).astype(
        {"median n_crit": int, "min n_crit": int, "mean n_eff": int})


# =====================================================================================================
# Plots, in the style of the paper
# =====================================================================================================
E_GRID = np.linspace(0.001, 0.999, 500)
REFERENCE_Q = (1e-3, 3.3e-5, 2.5e-6)                      # mass ratios shown in the paper
REFERENCE_SPINS = (-0.8, -0.5, -0.2, 0.0, 0.2, 0.5, 0.8)  # spins of Fig. 3 (a < 0: retrograde equatorial)


def use_style(usetex=None):
    """Paper style: Computer Modern, ticks inside on all sides. LaTeX is used if installed."""
    if usetex is None:
        usetex = shutil.which("latex") is not None
    mpl.rcParams.update({
        "font.family": "serif", "axes.titlesize": 18, "axes.labelsize": 18,
        "xtick.labelsize": 14, "ytick.labelsize": 14, "legend.fontsize": 13,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
    })
    if usetex:
        mpl.rcParams.update({"text.usetex": True, "font.serif": ["Computer Modern Roman"],
                             "text.latex.preamble": r"\usepackage{amsmath}"})
    else:                                                  # same look with matplotlib's own fonts
        mpl.rcParams.update({"text.usetex": False, "mathtext.fontset": "cm", "font.serif": ["cmr10"],
                             "axes.formatter.use_mathtext": True, "axes.unicode_minus": False})


def q_tex(q):
    """1e-3 -> '10^{-3}', 3.3e-5 -> '3.3\\times10^{-5}'."""
    k = int(np.floor(np.log10(q) + 1e-9))
    m = q / 10 ** k
    return rf"10^{{{k}}}" if abs(m - 1) < 1e-6 else rf"{m:.2g}\times10^{{{k}}}"


def equatorial(signed_a):
    """Signed spin of the paper -> (a, x_I): -0.8 -> (0.8, -1)."""
    return abs(signed_a), (-1.0 if signed_a < 0 else 1.0)


def _colorbar_below(fig, norm, label, ticks):
    """Horizontal colour bar under the panels, as in Fig. 3."""
    cax = fig.add_axes([0.15, 0.06, 0.7, 0.03])
    cb = fig.colorbar(mpl.cm.ScalarMappable(cmap="viridis", norm=norm), cax=cax, orientation="horizontal")
    cb.set_label(label, fontsize=16)
    cb.set_ticks(ticks)
    cax.minorticks_off()


def plot_spin_dependence(fit, qs=REFERENCE_Q, spins=REFERENCE_SPINS):
    """Fig. 3 of the paper from the fit: P(e_f) of equatorial orbits, one panel per q, coloured by spin."""
    norm = mpl.colors.Normalize(-0.8, 0.8)
    fig, axes = plt.subplots(1, len(qs), figsize=(6 * len(qs), 6), sharey=True)
    fig.subplots_adjust(bottom=0.22)
    for ax, q in zip(axes, qs):
        for s in spins:
            if s == 0:                                     # Schwarzschild in black
                ax.plot(E_GRID, fit.pdf(E_GRID, q, 0, 1), lw=2.5, color="black", zorder=10, label=r"$a = 0$")
            else:
                ax.plot(E_GRID, fit.pdf(E_GRID, q, *equatorial(s)), lw=1.8, color=plt.cm.viridis(norm(s)), alpha=0.85)
        ax.set(xlim=(0, 1), xlabel=r"$e_f$", title=rf"$q = {q_tex(q)}$")
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel(r"$P(e_f)$")
    axes[0].legend(loc="upper right", frameon=False)
    _colorbar_below(fig, norm, r"$a$", np.arange(-0.8, 0.9, 0.2))
    return fig


def plot_inclination_dependence(fit, a=0.8, qs=REFERENCE_Q, x_I_values=(-1, -0.75, -0.5, -0.25, 0.25, 0.5, 0.75, 1)):
    """As Fig. 3 at fixed spin, coloured by inclination."""
    norm = mpl.colors.Normalize(-1, 1)
    fig, axes = plt.subplots(1, len(qs), figsize=(6 * len(qs), 6), sharey=True)
    fig.subplots_adjust(bottom=0.22)
    for ax, q in zip(axes, qs):
        for x in x_I_values:
            ax.plot(E_GRID, fit.pdf(E_GRID, q, a, x), lw=1.8, color=plt.cm.viridis(norm(x)), alpha=0.85)
        ax.set(xlim=(0, 1), xlabel=r"$e_f$", title=rf"$q = {q_tex(q)} \quad a = {a:g}$")
        ax.set_ylim(bottom=0)
    axes[0].set_ylabel(r"$P(e_f)$")
    _colorbar_below(fig, norm, r"$x_I$", np.arange(-1, 1.01, 0.25))
    return fig


def plot_params_vs_q(fit, spins=(-0.8, 0.0, 0.8)):
    """alpha and gamma against q: dots at the simulated q, lines = the interpolation."""
    norm = mpl.colors.Normalize(-0.8, 0.8)
    q_line = np.geomspace(fit.q_nodes.min(), fit.q_nodes.max(), 200)
    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    for s in spins:
        color = "black" if s == 0 else plt.cm.viridis(norm(s))
        line, dots = fit.params(q_line, *equatorial(s)), fit.params(fit.q_nodes, *equatorial(s))
        for k, ax in enumerate(axes):
            ax.plot(q_line, line[k], color=color, lw=1.8, label=rf"$a = {s:g}$")
            ax.plot(fit.q_nodes, dots[k], "o", color=color, ms=7)
    axes[0].set(xscale="log", xlabel=r"$q$", ylabel=r"$\alpha$")
    axes[1].set(xscale="log", xlabel=r"$q$", ylabel=r"$\gamma$")
    axes[0].legend(frameon=False)
    fig.tight_layout()
    return fig


def plot_data_vs_fit(ax, e_f, weights, dist, bins=25, label=True):
    """Weighted histogram (orange) and fitted Beta (green dashed), as in Fig. 11."""
    ax.hist(e_f, bins=np.linspace(0, 1, bins), weights=weights, density=True, histtype="stepfilled",
            color="darkorange", alpha=0.5, edgecolor="darkorange", lw=0.8,
            label="Numerical data" if label else None)
    ax.plot(E_GRID, dist.pdf(E_GRID), "g--", lw=2.0, label="Fitted Beta distribution" if label else None)


def plot_population(e_f, x_I):
    """e_f of a population: prograde (green) and retrograde (orange), the colours of the paper."""
    bins = np.linspace(0, 1, 30)
    fig, ax = plt.subplots(figsize=(7, 5))
    ax.hist(e_f[x_I > 0], bins=bins, density=True, histtype="step", lw=2, color="green", label="Prograde")
    ax.hist(e_f[x_I < 0], bins=bins, density=True, histtype="step", lw=2, color="darkorange", label="Retrograde")
    ax.set(xlim=(0, 1), xlabel=r"$e_f$", ylabel=r"$P(e_f)$")
    ax.legend(frameon=False)
    return fig


def plot_validation_case(fit, m1_tag, a, x_I):
    """One validation population against the fit: PDFs (left), CDFs and the K-S distance D (right)."""
    df = load_validation(m1_tag, a, x_I)
    dist = fit.distribution(q_from_m1(M1_NODES[m1_tag]), a, x_I)
    e, F = weighted_ecdf(df["e_f"], df["weight"])
    k = np.argmax(np.abs(F - dist.cdf(e)))                 # where the CDFs are farthest apart

    fig, axes = plt.subplots(1, 2, figsize=(13, 5))
    plot_data_vs_fit(axes[0], df["e_f"], df["weight"], dist)
    axes[1].step(e, F, where="post", color="darkorange", lw=2)
    axes[1].plot(E_GRID, dist.cdf(E_GRID), "g--", lw=2)
    axes[1].vlines(e[k], dist.cdf(e[k]), F[k], color="black", lw=2)
    axes[1].annotate(rf"$D = {abs(F[k] - dist.cdf(e[k])):.3f}$", (e[k], F[k]), xytext=(8, -28),
                     textcoords="offset points", fontsize=14)
    axes[0].set(xlim=(0, 1), xlabel=r"$e_f$", ylabel=r"$P(e_f)$")
    axes[1].set(xlim=(0, 1), xlabel=r"$e_f$", ylabel=r"$F(e_f)$")
    axes[0].legend()
    fig.suptitle(rf"$q = {Q_TEX[m1_tag]} \quad a = {a:g} \quad x_I = {x_I:.2f}$", fontsize=18)
    fig.tight_layout()
    return fig


def plot_ks_map(pvalue):
    """The p-values of the validation as a map (rows (a, x_I), columns q)."""
    P = pvalue.values
    fig, ax = plt.subplots(figsize=(9, 9))
    im = ax.imshow(P, aspect="auto", cmap="RdYlGn", vmin=0, vmax=1)
    for (i, j), p in np.ndenumerate(P):
        ax.text(j, i, f"{p:.2f}", ha="center", va="center", fontsize=12, color="black" if p > 0.25 else "white")
    ax.set_xticks(range(5), [rf"${Q_TEX[t]}$" for t in M1_NODES])
    ax.set_yticks(range(len(VALIDATION_CONFIGS)), [rf"$({a:.2f},\ {x:.2f})$" for a, x in VALIDATION_CONFIGS])
    ax.tick_params(which="both", top=False, right=False, direction="out")
    ax.minorticks_off()
    ax.set(xlabel=r"$q$", ylabel=r"$(a,\ x_I)$")
    fig.colorbar(im, ax=ax).set_label("K--S p-value")
    return fig


def plot_failing_cases(fit, cases=(("1e4", 0.08, 0.6), ("1e5", 0.08, 0.6))):
    """Fig. 11 of the paper: populations where the K-S test rejects the fit."""
    fig11 = {"axes.titlesize": 14, "axes.labelsize": 14, "xtick.labelsize": 12, "ytick.labelsize": 12,
             "legend.fontsize": 12, "xtick.direction": "out", "ytick.direction": "out", "xtick.top": False,
             "ytick.right": False, "xtick.minor.visible": False, "ytick.minor.visible": False}
    with mpl.rc_context(fig11):                            # Fig. 11 used smaller fonts and default ticks
        fig, axes = plt.subplots(len(cases), 1, figsize=(6, 4 * len(cases)), sharex=True)
        for ax, (tag, a, x) in zip(axes, cases):
            df = load_validation(tag, a, x)
            plot_data_vs_fit(ax, df["e_f"], df["weight"], fit.distribution(q_from_m1(M1_NODES[tag]), a, x))
            ax.set(title=rf"$q = {Q_TEX[tag]} \quad a = {a:g} \quad x_I = {x:.2f}$", ylabel=r"$P(e_f)$")
        axes[-1].set_xlabel(r"$e_f$")
        axes[-1].legend()
        fig.tight_layout()
    return fig


def plot_validation_grid(fit, m1_tag):
    """All 18 validation populations of one q against the fit (rows: spin, columns: x_I)."""
    fig, axes = plt.subplots(3, 6, figsize=(20, 10), sharex=True, sharey=True)
    for ax, (a, x) in zip(axes.flat, VALIDATION_CONFIGS):
        df = load_validation(m1_tag, a, x)
        dist = fit.distribution(q_from_m1(M1_NODES[m1_tag]), a, x)
        plot_data_vs_fit(ax, df["e_f"], df["weight"], dist, bins=41, label=False)
        D, p, _ = weighted_ks(df["e_f"], df["weight"], *dist.args)
        ax.set_title(rf"$a = {a:g} \quad x_I = {x:.2f}$" + "\n" + rf"$D = {D:.3f} \quad p = {p:.2f}$", fontsize=13)
    for ax in axes[-1]:
        ax.set_xlabel(r"$e_f$")
    for ax in axes[:, 0]:
        ax.set_ylabel(r"$P(e_f)$")
    fig.suptitle(rf"$q = {Q_TEX[m1_tag]}$", fontsize=20)
    fig.tight_layout()
    return fig
