# EMRI eccentricity distributions at plunge in Kerr spacetime

[![arXiv](https://img.shields.io/badge/arXiv-XXXX.XXXXX-b31b1b.svg)](https://arxiv.org/abs/XXXX.XXXXX)
[![Python](https://img.shields.io/badge/python-3.9%2B-blue.svg)](#requirements)

This repository is the data and code companion of

> **Approximate eccentricity distribution at plunge for EMRIs in Kerr spacetime and their implications in the
> context of the LISA mission**<br>
> F. Fantoccoli, D. Mancieri, L. Broggi, J. R. Gair, [arXiv:XXXX.XXXXX](https://arxiv.org/abs/XXXX.XXXXX)

It provides a fast model of the **eccentricity at plunge, $e_f$**, of extreme mass ratio inspirals (EMRIs)
formed through two-body relaxation in nuclear star clusters. The model covers any mass ratio $q$, MBH spin $a$
and orbital inclination $x_I=\cos i$ inside the simulated grid. Every distribution is a Beta distribution whose
two parameters are interpolated across $(q, a, x_I)$. The repository also contains the held-out populations
used to validate the model, and notebooks that reproduce the validation of the paper (Table II).

<p align="center">
  <img src="figures/fitted_distributions.png" width="100%" alt="Fitted plunge-eccentricity distributions for three mass ratios, coloured by spin from retrograde to prograde">
</p>
<p align="center"><sub>Fig. 3 of the paper drawn from the fit: the distributions of the plunge eccentricity
for equatorial orbits, coloured by spin ($a<0$: retrograde); Schwarzschild in black. Prograde orbits get closer to
the MBH before plunging and circularise more. Made in <a href="tutorials/1_fitted_distributions.ipynb">tutorial 1</a>.</sub></p>

## Quick start

```bash
git clone https://github.com/Federico-Fantoccoli/EMRI-Eccentricity-Distribution.git
cd EMRI-Eccentricity-Distribution
conda env create -f environment.yml && conda activate emri-ecc     # or: pip install -r requirements.txt
jupyter lab tutorials/
```

```python
import emri_ecc as ee                              # run from the repository folder

fit = ee.BetaFit()                                 # loads data/beta_fit_3d.npz
dist = fit.distribution(q=1e-5, a=0.7, x_I=-0.5)   # a scipy.stats.beta object
dist.pdf(0.3), dist.mean(), dist.ppf([0.05, 0.95])

e_f = fit.sample(q=1e-5, a=0.7, x_I=-0.5, size=10000, rng=1)    # draws from one configuration
e_f = fit.sample(q_array, a_array, x_I_array, rng=1)            # one draw per system of a population
```

To use it from another folder, add the repository to the path first: `sys.path.insert(0, "<path to the repository>")`.

## The library: `emri_ecc.py`

A single file that loads the fit and evaluates it. It does not contain the fitting procedure.

**The fit:** `BetaFit()`

| method | returns |
|---|---|
| `distribution(q, a, x_I)` | the `scipy.stats.beta` of $e_f$, with `.pdf`, `.cdf`, `.ppf`, `.rvs`, `.mean`, ... |
| `params(q, a, x_I)` | the shape parameters $(\alpha, \gamma)$; arguments may be arrays |
| `pdf(e, q, a, x_I)`, `cdf(e, q, a, x_I)` | the density and the cumulative distribution |
| `sample(q, a, x_I, size, rng)` | draws of $e_f$; with arrays and no `size`, one draw per system |

**Validation:**
* `load_validation(m1, a, x_I)` loads one held-out population.
* `ks_validation(fit, m1, a, x_I)` runs the weighted K–S test on it.
* `ks_table(fit)` runs the test on all 90 populations, and `table_ii` formats the result like Table II.

**Plots:** `use_style()` sets the figure style of the paper, and there is one `plot_...` function per figure of
the tutorials.

## Tutorials

| | Notebook | What it shows |
|---|---|---|
| 1 | [`1_fitted_distributions.ipynb`](tutorials/1_fitted_distributions.ipynb) | Load the fit; evaluate, plot and sample $P(e_f \mid q, a, x_I)$; the dependence on spin, inclination and mass ratio; draw $e_f$ for a population with its own spins and inclinations; range of validity |
| 2 | [`2_validation_ks_table.ipynb`](tutorials/2_validation_ks_table.ipynb) | The weighted Kolmogorov–Smirnov test of the fit against the 90 held-out populations. It computes **Table II** of the paper on the validation set and shows the failing cases of Appendix A (Fig. 11) |
| 3 | `3_backward_integration.ipynb` *(coming soon)* | Integrating the inspirals backwards in time from the plunge eccentricities |

The notebooks are stored with their outputs, so they can be read on GitHub without running them.

## Repository layout

```
emri_ecc.py                  the library: load the fit, validate it, plot it
data/
├── beta_fit_3d.npz          the fitted shape parameters on the simulated grid
└── validation_set/          90 held-out populations at plunge (CSV)
tutorials/                   the notebooks above
figures/                     the figures of this page
```

## Data

**`beta_fit_3d.npz`**

| key | shape | content |
|---|---|---|
| `spin_axis` | (17,) | spin nodes |
| `xI_axis` | (8,) | $x_I$ nodes |
| `masses_data` | (5,) | $\log_{10}(m_1/M_\odot)$ of the primaries |
| `alpha_3d`, `beta_3d` | (17, 8, 5) | the fitted $\alpha$ and $\gamma$ at every node |

**`validation_set/Final_params_<m1>_shifted_Kerr_a<spin>_<incl>.csv`**
* The file name gives the configuration:
  * `<m1>` is one of `1e4` … `4e6`.
  * `<spin>` is `008`, `048` or `078`, for $a = 0.08$, $0.48$ or $0.78$.
  * `<incl>` is `inc1` (prograde equatorial), `inc06`, `inc035`, `rtg_inc035`, `rtg_inc06` or `rtg`
    (retrograde equatorial).
* Each row is one system at plunge, with these columns:

| column | meaning |
|---|---|
| `e_f` | eccentricity at plunge |
| `p_f` | semi-latus rectum at plunge [$GM/c^2$] |
| `a_f` | semi-major axis $p_f/(1-e_f^2)$ [$GM/c^2$] |
| `t_f` | time from the initial condition to plunge [s] |
| `weight` | astrophysical weight of the system (only ratios matter) |

Rows with every column equal to $-1$ are evolutions that failed; `load_validation` removes
them.

## Requirements

| package | minimum | tested |
|---|---|---|
| Python | 3.9 | 3.12.12, 3.13.5 |
| NumPy | 1.22 | 2.3.4, 2.3.5 |
| SciPy | 1.8 | 1.16.3, 1.17.1 |
| pandas | 1.4 | 2.3.3, 2.2.3 |
| Matplotlib | 3.5 | 3.10.7, 3.10.0 |
| Jupyter | | |

Tutorials 1 and 2 need only these packages. Tutorial 3 will also need
[FastEMRIWaveforms](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms) (`few` ≥ 2.0).

## Citation

If you use the distributions or the code, please cite the paper:

```bibtex
@article{Fantoccoli:XXXX,
  author  = {Fantoccoli, Federico and Mancieri, Davide and Broggi, Luca and Gair, Jonathan R.},
  title   = {Approximate eccentricity distribution at plunge for {EMRIs} in {Kerr} spacetime and their
             implications in the context of the {LISA} mission},
  journal = {},
  year    = {2026},
  eprint  = {XXXX.XXXXX},
  archivePrefix = {arXiv},
  primaryClass  = {gr-qc}
}
```

Please also cite the works of Mancieri et al. that provide the Schwarzschild populations (available on [Zenodo](https://doi.org/10.5281/zenodo.17882705)),
and [FastEMRIWaveforms](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms), as listed in the paper.

```bibtex
@article{Mancieri:2025cmx,
    author = "Mancieri, Davide and Broggi, Luca and Vinciguerra, Morgan and Sesana, Alberto and Bonetti, Matteo",
    title = "{Eccentricity distribution of extreme mass ratio inspirals}",
    eprint = "2509.02394",
    archivePrefix = "arXiv",
    primaryClass = "astro-ph.HE",
    doi = "10.1103/vq2j-kbhs",
    journal = "Phys. Rev. D",
    volume = "113",
    number = "4",
    pages = "043062",
    year = "2026"
}
```
```bibtex
@article{Mancieri:2024sfy,
    author = "Mancieri, Davide and Broggi, Luca and Bonetti, Matteo and Sesana, Alberto",
    title = "{Hanging on the cliff: Extreme mass ratio inspiral formation with local two-body relaxation and post-Newtonian dynamics}",
    eprint = "2409.09122",
    archivePrefix = "arXiv",
    primaryClass = "astro-ph.HE",
    doi = "10.1051/0004-6361/202452306",
    journal = "Astron. Astrophys.",
    volume = "694",
    pages = "A272",
    year = "2025"
}
```

## Authors

Federico Fantoccoli (Max Planck Institute for Gravitational Physics, Potsdam), Davide Mancieri (University of Trento, University of Milano-Bicocca),
Luca Broggi (University of Milano-Bicocca), Jonathan R. Gair (Max Planck Institute for Gravitational Physics, Potsdam).
Questions and bug reports are welcome as [GitHub issues](https://github.com/Federico-Fantoccoli/EMRI-Eccentricity-Distribution/issues).
