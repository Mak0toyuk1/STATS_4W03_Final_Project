# Bayesian Hierarchical Modeling of Keystroke Dynamics

Research code for modeling individual differences in fixed-password keystroke timing, checking Bayesian model adequacy, and evaluating held-out authentication.

The analysis uses the longitudinal keystroke dataset released by [Simon Parkinson and collaborators](https://github.com/sparkins01/keystroke). It focuses on exact-match attempts at the password `action` from 85 participants over eight weeks. Each attempt yields five log-transformed press-to-press intervals.

## What this repository contains

The code follows the development of the models, including unsuccessful alternatives and sensitivity analyses; not every notebook represents the final model.

| Files | Purpose |
| --- | --- |
| `01_prepare_data.py` | Reconstruct exact-match `action` attempts and extract log press-to-press intervals. |
| `02_explore_keystrokes.py`, `03_adjust_for_transitions.py` | Exploratory analysis and decomposition of variation across participants and transitions. |
| `04_prior_predictive_simulation.rmd`, `05_model_fitting*.rmd`, `06_model_3_fitting.Rmd` | Prior predictive analysis and development of hierarchical Gaussian models, culminating in participant-specific mean and residual-scale effects (Model 3). |
| `07_mixture_exploration.Rmd`, `08_DMM_priors.Rmd`, `09_DMM_fitting*.Rmd` | Investigation, prior specification, and posterior predictive checks for the population-level mixture in the `i -> o` transition. |
| `10_hierarchical_DMM_trim500.Rmd` | Exploratory alternative with within-participant mixture probabilities and timing-trimming sensitivity checks; **not** the final authentication model. |
| `11_authentication.Rmd` | Chronological 6/1/1 authentication experiment, ablation, bootstrap uncertainty, and Bayesian identity-prediction analysis. |

Additional `.R`, `.py`, and notebook files document intermediate experiments.



## Requirements and setup

- **Python:** `numpy`, `pandas`, `matplotlib` (plus the standard library for path setup).
- **R:** `brms`, `rstan`, `posterior`, `bayesplot`, `dplyr`, `tidyr`, `ggplot2`, `knitr`, and `rmarkdown`, plus a working Stan/C++ toolchain.
- **Upstream dataset/code:** [Parkinson's keystroke repository](https://github.com/sparkins01/keystroke), including `data/password_metadata.csv` and `code/data_loading.py`.

### Configure paths (one time)

Clone both repositories. The analysis repo can be anywhere; it does **not** need to live inside the upstream dataset repo.

```bash
cd STATS_4W03_Final_Project
python setup_keystroke_paths.py --data-root /path/to/Parkinson/keystroke
```

By default, outputs go to **`output/` inside this analysis repository**. The setup script creates that folder and configures the Python scripts, R notebooks and exploratory notebook to use a shared path configuration, including replacing the original machine-specific absolute paths.

You may choose another output location:

```bash
python setup_keystroke_paths.py --data-root /path/to/Parkinson/keystroke --output-root ~/research/keystroke-results
```

If the upstream repo is the parent directory or is in a sibling directory named `keystroke` or `keystroke_proj`, the script generally detects it automatically and can be run without options:

```bash
python setup_keystroke_paths.py
```

Use `--dry-run` to preview changes. Re-run the setup script to change either root; you do not need to manually edit the research notebooks. Paths are written to ignored `.keystroke_paths.json` and `.keystroke_paths.R` configuration files. Generated `project_paths.py` and `project_paths.R` are the shared helpers used by analysis code; **commit those helpers**, but not your local configuration files. `KEYSTROKE_DATA_ROOT` and `KEYSTROKE_OUTPUT_ROOT` environment variables can also override the configured locations.

### Run the preparation scripts

From the analysis repository root:

```bash
python 01_prepare_data.py --password action
python 02_explore_keystrokes.py --password action
python 03_adjust_for_transitions.py --password action
```

This creates `output/action_attempts.csv` and derived EDA summaries (or equivalent files in your custom output directory). The R Markdown notebooks use these outputs and are organized numerically; see the script guide above. Many notebooks load saved fits when present, and fitting the models from scratch may take substantial time. The repository records **research notebooks rather than a fully automated end-to-end pipeline**; the path setup resolves directory configuration but does not install dependencies or produce missing model fits by itself.


## Data acknowledgement

The data and original loading/processing infrastructure are due to [Parkinson and collaborators](https://github.com/sparkins01/keystroke), not this repository. Please cite the dataset's accompanying publications when using the data, and follow the upstream repository's conditions of use. This repository is intended to contain analysis code and notes rather than republishing the raw participant data or large fitted-model files.
