# AerosolModeFitter

A multi-interface tool for fitting one or more lognormal modes to aerosol
particle-size distributions.

The repository contains:

- a **Python desktop GUI** (`app.py`);
- an **interactive Jupyter notebook** (`AerosolModeFitter.ipynb`);
- a **MATLAB GUI** (`lognormal_mode_fitter.m`);
- a shared Python fitting backend (`fitter.py`);
- an example two-column distribution (`sample_distribution.csv`).

## Features

- 1–12 lognormal modes in the desktop and MATLAB GUIs
- editable initial guesses and lower/upper bounds
- automatic peak-based starting estimates
- bounded multistart nonlinear least-squares optimisation
- log-space or linear-space objective in Python
- diameter units of nm, µm, mm, or m
- concentration units of cm⁻³ or m⁻³
- `dN/dlog10D`, `dN/dlnD`, and, in Python, `dN/dD`
- number, surface-area, volume, and mass views in Python
- individual modal curves and total fit
- residual diagnostics
- AIC and BIC
- comparison of candidate mode counts
- CSV and publication-quality figure export
- preservation of manually selected plot limits during repeated desktop fits

## Lognormal definition

For mode \(i\),

\[
\frac{dN_i}{d\ln D} =
\frac{N_i}{\sqrt{2\pi}\ln\sigma_{g,i}}
\exp\left[
-\frac{\ln^2(D/D_{g,i})}
{2\ln^2\sigma_{g,i}}
\right].
\]

Here:

- \(N_i\) is the integrated modal number concentration;
- \(D_{g,i}\) is the geometric mean diameter;
- \(\sigma_{g,i}\) is the geometric standard deviation.

The total distribution is the sum over all modes.

## Input files

The first two numeric columns are interpreted as:

1. particle diameter;
2. particle-size distribution.

A header row is allowed and extra columns are ignored.

The default interpretation is diameter in µm and `dN/dlog10D` in cm⁻³.

---

## Python desktop application

Python 3.10 or later is recommended. On macOS with pyenv, use a recent Python
patch release rather than Python 3.12.0.

```bash
git clone https://github.com/YOUR-USERNAME/AerosolModeFitter.git
cd AerosolModeFitter

python -m venv .venv
source .venv/bin/activate
# Windows: .venv\Scripts\activate

python -m pip install --upgrade pip setuptools wheel
python -m pip install -r requirements.txt
python app.py
```

### Mouse interaction

In the desktop plot:

- click near a modal peak to select it;
- drag horizontally to alter \(D_g\);
- drag vertically to alter \(N\);
- use the mouse wheel to alter \(\sigma_g\);
- press **Refine fit** to optimise from the edited state.

The application autoscales when a new file is loaded but retains the user's
current x- and y-axis limits during subsequent fits.

### macOS Shiboken/dateutil error

The supplied application imports Matplotlib before PySide6 to avoid the
following error seen with some older Python 3.12/PySide6 combinations:

```text
AttributeError: '_SixMetaPathImporter' object has no attribute '_path'
```

If an old environment still produces this error, rebuild it:

```bash
deactivate 2>/dev/null || true
rm -rf .venv
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip setuptools wheel
python -m pip install -r requirements.txt
python app.py
```

---

## Jupyter notebook

Install the notebook dependencies:

```bash
python -m venv .venv
source .venv/bin/activate
python -m pip install --upgrade pip
python -m pip install -r requirements-notebook.txt
jupyter lab
```

Open `AerosolModeFitter.ipynb`.

The notebook supports file upload, unit conversion, automatic guesses,
editable parameters and bounds, multistart fitting, AIC/BIC comparison, plots,
and CSV export.

### Binder

Binder is appropriate for the notebook, but not for the PySide6 desktop GUI.

After pushing the repository to GitHub, replace `YOUR-USERNAME` below and use:

```text
https://mybinder.org/v2/gh/YOUR-USERNAME/AerosolModeFitter/HEAD?labpath=AerosolModeFitter.ipynb
```

A conventional badge for this README is:

```markdown
[![Binder](https://mybinder.org/badge_logo.svg)](
https://mybinder.org/v2/gh/YOUR-USERNAME/AerosolModeFitter/HEAD?labpath=AerosolModeFitter.ipynb)
```

The `binder/requirements.txt` file deliberately excludes PySide6 because the
desktop window cannot be displayed normally by Binder.

---

## MATLAB GUI

The MATLAB version requires the Optimization Toolbox because it uses
`lsqnonlin`.

Place `lognormal_mode_fitter.m` on the MATLAB path or change to the repository
directory, then run:

```matlab
lognormal_mode_fitter
```

The MATLAB GUI includes:

- variable mode count;
- automatic starting guesses;
- editable bounds;
- bounded random multistart fitting;
- residuals and AIC/BIC;
- CSV export;
- preserved plot limits when refitting.

---

## Fitting strategy

The Python backend optimises transformed variables:

- `ln(N)`;
- `ln(Dg)`;
- `ln(sigma_g - 1)`.

This enforces \(N>0\), \(D_g>0\), and \(\sigma_g>1\). The first optimisation
uses the table values. Further starts are randomised in transformed bounded
space. The best residual sum of squares is retained, and modes are sorted by
diameter.

Log-space fitting is usually preferable when the distribution spans several
orders of magnitude. The floor setting prevents near-zero observations from
dominating logarithmic residuals.

AIC/BIC comparisons are valid only when all candidate fits use the same
observations, objective, floor, and weighting.

## Repository structure

```text
AerosolModeFitter/
├── app.py
├── fitter.py
├── AerosolModeFitter.ipynb
├── lognormal_mode_fitter.m
├── sample_distribution.csv
├── requirements.txt
├── requirements-notebook.txt
├── binder/
│   ├── requirements.txt
│   └── postBuild
├── LICENSE
└── README.md
```

## Suggested first GitHub steps

```bash
git init
git add .
git commit -m "Initial AerosolModeFitter release"
git branch -M main
git remote add origin git@github.com:YOUR-USERNAME/AerosolModeFitter.git
git push -u origin main
```

## Citation and licence

The repository currently uses the MIT licence. Before publishing, edit the
copyright holder if needed.

For a citable research release, create a GitHub release and connect the
repository to Zenodo. Zenodo will issue a DOI for the archived release.

## Limitations

- A fitted mode is not necessarily a physically distinct aerosol population.
- Closely overlapping modes can be weakly identifiable.
- AIC/BIC do not replace inspection of residuals and parameter plausibility.
- Uncertainty intervals and bootstrap analysis are not yet implemented.
