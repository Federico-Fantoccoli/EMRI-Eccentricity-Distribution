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

## The model

**Populations.** We start from the EMRI populations around non-spinning MBHs of Mancieri et al.,
which were evolved from nuclear star cluster Monte Carlo simulations and weighted with a Fokker–Planck model of
the cluster (data on [Zenodo](https://zenodo.org/records/17882705)). The initial conditions are moved to Kerr
spacetime by accounting for the shift of the separatrix. Each system is then evolved to plunge with the
[FastEMRIWaveforms](https://github.com/BlackHolePerturbationToolkit/FastEMRIWaveforms) (`few`) package:
equatorial orbits use the PN5 trajectory followed by `KerrEccEqFlux`, and inclined orbits use PN5 all the way
to plunge (Sec. II B of the paper).

**Training grid.** The fit is built on these simulated configurations:

| parameter | nodes |
|---|---|
| $q = m_2/m_1$ | $10^{-3}$, $10^{-4}$, $3.3\times10^{-5}$, $10^{-5}$, $2.5\times10^{-6}$ ($m_1 = 10^4,\ 10^5,\ 3\times10^5,\ 10^6,\ 4\times10^6\,M_\odot$; $m_2 = 10\,M_\odot$) |
| $a$ | $0, 0.05, \dots, 0.8$ (17 values) |
| $x_I=\cos i$ | $\pm1,\ \pm0.75,\ \pm0.5,\ \pm0.25$ |

**Fit.** At every node the weighted distribution of $e_f$ is fitted with

$$\mathcal{B}(e;\alpha,\gamma)=\frac{\Gamma(\alpha+\gamma)}{\Gamma(\alpha)\Gamma(\gamma)}\,e^{\alpha-1}(1-e)^{\gamma-1}.$$

The fit maximises the likelihood for $q\le10^{-4}$. For $q=10^{-3}$, where the distribution has a narrow
peak, it instead fits the weighted empirical cumulative distribution by least squares. The two shape parameters
are then interpolated linearly in $(a,\ x_I,\ \log_{10}m_1)$. In the code the second parameter is called `beta`
(it is $\gamma$ in the paper).

**Conventions.**
* $q=m_2/m_1$ with the secondary fixed at $m_2=10\,M_\odot$ by the source populations.
* $0\le a\le0.8$, and the sense of the orbit is carried by $x_I$: $x_I>0$ is prograde and $x_I<0$ retrograde.
  The paper's shorthand "$a=-0.8$" means $(a, x_I)=(0.8, -1)$.

**Range of validity.**
* The model covers $2.5\times10^{-6}\le q\le10^{-3}$, $0\le a\le0.8$ and $0.25\le|x_I|\le1$.
* The upper spin limit comes from `few`: prograde shifted systems start too eccentric to be evolved beyond
  $a\simeq0.8$.
* Nearly polar orbits were not simulated.
* `BetaFit` warns when asked for anything outside this range; it then extrapolates linearly, or interpolates
  across the polar gap.

## Validation

The fit was tested on **90 populations it has never seen**: spins $a=0.08,\ 0.48,\ 0.78$, inclinations
$x_I=\pm1,\ \pm0.6,\ \pm0.35$, and the five mass ratios. Each interpolated distribution is compared with its
population through a one-sample Kolmogorov–Smirnov test that accounts for the weights. The test uses the
effective sample size $n_\mathrm{eff}=(\sum_i w_i)^2/\sum_i w_i^2$, and the significance level is $0.05$.

<p align="center">
  <img src="figures/ks_pvalues.png" width="60%" alt="Map of K–S p-values for the 90 validation populations">
</p>

| $q$ | $10^{-3}$ | $10^{-4}$ | $3.3\times10^{-5}$ | $10^{-5}$ | $2.5\times10^{-6}$ |
|---|---|---|---|---|---|
| mean p-value | 0.00 | 0.02 | 0.08 | 0.19 | 0.06 |
| mean $n_\mathrm{eff}$ | 3225 | 4830 | 2967 | 2083 | 3923 |

For $q\le3.3\times10^{-5}$ the interpolated distributions are statistically indistinguishable from the
simulated ones. At $q=10^{-3}$, and at $q=10^{-4}$ in most configurations, the test rejects the fit, although
the fit still follows the data closely. The p-value depends on the sample size, so the model can still stand in
for the simulations when only a few thousand draws are needed; tutorial 2 gives this number for each mass ratio.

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

Please also cite the works of Mancieri et al. that provide the Schwarzschild populations, and
FastEMRIWaveforms, as listed in the paper.

## Authors

Federico Fantoccoli (Max Planck Institute for Gravitational Physics, Potsdam), Davide Mancieri, Luca Broggi
(Università di Milano-Bicocca and INFN), Jonathan R. Gair (Max Planck Institute for Gravitational Physics).
Questions and bug reports are welcome as [GitHub issues](https://github.com/Federico-Fantoccoli/EMRI-Eccentricity-Distribution/issues).
