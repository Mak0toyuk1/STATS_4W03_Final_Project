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

## Main experiment

For authentication, the analysis uses weeks **1–6 for enrollment**, week **7 for validation and threshold selection**, and week **8 for testing**. Complete attempts are retained only when all five intervals lie between **20 and 1,000 ms**.

The final hybrid score combines a Gaussian distributional hierarchical model for four key transitions with a participant-level distributional mixture model (DMM) for the fourth transition (`i -> o`). The DMM describes a mixture **across participant-specific mean timings**, rather than assuming that each participant switches between two typing states.

On held-out week 8, the hybrid model obtained:

| Metric | Result |
| --- | ---: |
| ROC-AUC | **0.9397** |
| False acceptance rate (week-7 threshold) | **13.32%** |
| False rejection rate (week-7 threshold) | **11.03%** |
| ROC-AUC without the fourth transition | **0.9045** |

The ablation demonstrates the benefit of **adding the fourth transition as modeled here**; it does **not** isolate whether the DMM is superior to a five-transition Gaussian model. These are research results, not deployment-level authentication guarantees.

## Requirements and setup

- **Python:** `numpy`, `pandas`, `matplotlib`.
- **R:** `brms`, `rstan`, `posterior`, `bayesplot`, `dplyr`, `tidyr`, `ggplot2`, `knitr`, and `rmarkdown`; an operational Stan/C++ toolchain is required for fitting.
- **Upstream dataset/code:** the `data/` directory, `data/password_metadata.csv`, and `code/data_loading.py` from the [Parkinson keystroke repository](https://github.com/sparkins01/keystroke).

The Python utilities expect these files to be arranged as follows:

```text
keystroke_proj/
├── code/                  # From Parkinson's original repository
├── data/                  # From Parkinson's original repository
└── scripts_evo/           # Contents of this repository
    ├── 01_prepare_data.py
    ├── 02_explore_keystrokes.py
    ├── 03_adjust_for_transitions.py
    ├── 04_prior_predictive_simulation.rmd
    ├── ...
    └── 11_authentication.Rmd
```

For example, after obtaining the upstream repository and placing this repository's scripts in its `scripts_evo/` directory, run from `keystroke_proj/`:

```bash
python scripts_evo/01_prepare_data.py --repo-root . --password action
python scripts_evo/02_explore_keystrokes.py --repo-root . --password action
python scripts_evo/03_adjust_for_transitions.py --repo-root . --password action
```

The first command writes `scripts_evo/output/action_attempts.csv`. The R Markdown analyses consume that prepared file and generate model fits, diagnostics, and evaluation outputs.

**Reproducibility note:** Several R Markdown notebooks still contain absolute paths from the original working machine (`/home/evo/McMaster/keystroke_proj/...`) and may rely on previously saved intermediate fits. Update those paths to your local project directory and follow the numbered notebooks in order; they are research notebooks, **not** a one-command reproducibility pipeline. Fitting the Bayesian models can be computationally expensive.

## Scope and limitations

The experiments consider one fixed password, previously enrolled participants, and a specific chronological split. Posterior predictive checks also reveal participant-level discrepancies even where MCMC diagnostics look satisfactory. Real-world acceptance rates may differ from those measured using the study's all-pairs impostor comparisons.

Please refer to the associated report for model definitions, prior choices, posterior predictive checks, and the interpretation of the authentication results.

## Data acknowledgement

The data and original loading/processing infrastructure are due to [Parkinson and collaborators](https://github.com/sparkins01/keystroke), not this repository. Please cite the dataset's accompanying publications when using the data, and follow the upstream repository's conditions of use. This repository is intended to contain analysis code and notes rather than republishing the raw participant data or large fitted-model files.
