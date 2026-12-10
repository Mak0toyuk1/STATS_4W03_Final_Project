#!/usr/bin/env python3
"""Compare participant timing variability before/after key-transition adjustment.

Uses the exact-match, fixed-password CSV produced by 01_prepare_data.py.
Run from the keystroke repository root:

    python scripts_evo/03_adjust_for_transitions.py --repo-root . --password action

This is descriptive EDA, not hierarchical modelling. Every attempt must contain
one valid log PP observation for each transition in the fixed password.
"""

import argparse
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def decompose_by_person(df, value_col):
    """Law of total variance, weighting people by their interval counts (ddof=0)."""
    p = df.groupby("participant_id", sort=False)[value_col].agg(["size", "mean", "var"])
    mean_all = df[value_col].mean()
    total_count = p["size"].sum()
    w = p["size"] / total_count
    # Group-specific population variance = (n-1)/n * sample variance.
    within = (w * ((p["size"] - 1) / p["size"]) * p["var"].fillna(0)).sum()
    between = (w * (p["mean"] - mean_all) ** 2).sum()
    return float(within), float(between)


def analyze(csv_path, output_dir):
    df = pd.read_csv(csv_path, dtype={"participant_id": str})
    if df.empty or "participant_id" not in df:
        raise ValueError("Prepared CSV is empty or missing participant_id")
    pp_cols = sorted(
        [c for c in df if c.startswith("log_pp_") and c[7:].isdigit()],
        key=lambda c: int(c[7:]),
    )
    if not pp_cols or [int(c[7:]) for c in pp_cols] != list(range(1, len(pp_cols) + 1)):
        raise ValueError("Expected contiguous columns log_pp_1, log_pp_2, ...")
    data = df[pp_cols].apply(pd.to_numeric, errors="raise").to_numpy(dtype=float)
    if not np.isfinite(data).all():
        raise ValueError("All attempts must have finite log PP values for every transition")

    # All attempts contain every transition exactly once: balanced across positions.
    # delta_k = population mean of transition k minus the overall population mean.
    # y_adjusted = y - delta_k is centered on the original grand mean.
    grand_mean = float(data.mean())
    transition_means = data.mean(axis=0)
    delta = transition_means - grand_mean
    adjusted = data - delta[np.newaxis, :]

    prepared = df.copy()
    prepared["participant_id"] = prepared["participant_id"].astype(str)
    prepared[pp_cols] = data
    prepared.insert(0, "attempt_id", np.arange(len(prepared)))
    long = prepared.melt(
        id_vars=["attempt_id", "participant_id"], value_vars=pp_cols,
        var_name="transition", value_name="raw_log_pp"
    )
    long["transition_index"] = long["transition"].str.extract(r"(\d+)$").astype(int)
    effects = pd.DataFrame({
        "transition_index": np.arange(1, len(pp_cols) + 1),
        "transition": pp_cols,
        "mean_raw_log_pp": transition_means,
        "estimated_transition_effect": delta,
    })
    long = long.merge(
        effects[["transition_index", "estimated_transition_effect"]],
        on="transition_index", how="left", validate="many_to_one"
    )
    long["adjusted_log_pp"] = long["raw_log_pp"] - long["estimated_transition_effect"]
    long = long.sort_values(["attempt_id", "transition_index"]).reset_index(drop=True)

    def participant_summary(value, prefix):
        return (long.groupby("participant_id")[value]
                .agg(**{
                    f"{prefix}_mean": "mean",
                    f"{prefix}_variance": "var",
                    f"{prefix}_sd": "std",
                    f"{prefix}_n_intervals": "size",
                }))

    participant = participant_summary("raw_log_pp", "raw").join(
        participant_summary("adjusted_log_pp", "adjusted")
    ).reset_index()
    participant["n_attempts"] = participant["raw_n_intervals"] // len(pp_cols)
    participant["variance_change"] = participant["adjusted_variance"] - participant["raw_variance"]
    participant["percent_variance_reduction"] = np.where(
        participant["raw_variance"] > 0,
        100 * (participant["raw_variance"] - participant["adjusted_variance"])
        / participant["raw_variance"], np.nan
    )

    raw_within, raw_between = decompose_by_person(long, "raw_log_pp")
    adj_within, adj_between = decompose_by_person(long, "adjusted_log_pp")
    raw_total, adj_total = raw_within + raw_between, adj_within + adj_between
    transition_component = float(np.mean(delta ** 2))

    # Each participant has equal counts of each transition. Therefore means
    # are invariant, and the between-participant variance is invariant.
    if not np.allclose(participant["raw_mean"], participant["adjusted_mean"], atol=1e-10):
        raise AssertionError("Unexpected change in participant means")
    if not np.isclose(raw_between, adj_between, atol=1e-10):
        raise AssertionError("Unexpected change in between-participant variance")
    if not np.isclose(raw_within - adj_within, transition_component, atol=1e-10):
        raise AssertionError("Variance difference does not equal transition component")

    output_dir.mkdir(parents=True, exist_ok=True)
    effects.to_csv(output_dir / "transition_effects.csv", index=False)
    participant.to_csv(output_dir / "participant_raw_vs_adjusted.csv", index=False)
    long.to_csv(output_dir / "intervals_with_adjustment.csv", index=False)

    variance_table = pd.DataFrame([
        {"stage": "raw", "within_participant": raw_within,
         "between_participant": raw_between, "total": raw_total},
        {"stage": "transition_adjusted", "within_participant": adj_within,
         "between_participant": adj_between, "total": adj_total},
    ])
    variance_table.to_csv(output_dir / "variance_decomposition.csv", index=False)

    fig, ax = plt.subplots(figsize=(6.5, 5))
    ax.scatter(participant["raw_variance"], participant["adjusted_variance"], alpha=0.7)
    lo = min(participant["raw_variance"].min(), participant["adjusted_variance"].min(), 0)
    hi = max(participant["raw_variance"].max(), participant["adjusted_variance"].max()) * 1.05
    ax.plot([lo, hi], [lo, hi], linestyle="--", color="gray", label="No change")
    ax.set(xlabel="Raw participant variance in log PP",
           ylabel="Transition-adjusted participant variance",
           title="Does accounting for key transition reduce individual variability?")
    ax.set_xlim(lo, hi)
    ax.set_ylim(lo, hi)
    ax.legend()
    fig.tight_layout()
    fig.savefig(output_dir / "participant_variances_raw_vs_adjusted.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4))
    order = np.argsort(np.arange(len(pp_cols)))
    x = np.arange(len(pp_cols))[order]
    ax.bar(x, delta[order])
    ax.set_xticks(x, [str(k + 1) for k in x])
    ax.set(xlabel="Transition position in password",
           ylabel="Mean deviation from grand mean (log PP)",
           title="Estimated fixed key-transition effects")
    fig.tight_layout()
    fig.savefig(output_dir / "estimated_transition_effects.png", dpi=160)
    plt.close(fig)

    print(f"Prepared attempts: {len(prepared)}; participants: {len(participant)}")
    print("\nTransition effects (mean log PP minus overall mean log PP):")
    print(effects.round(4).to_string(index=False))
    print("\nVariance decomposition (population convention, ddof=0):")
    print(variance_table.round(4).to_string(index=False))
    print(f"\nAverage transition differences account for {transition_component:.4f} "
          f"log-PP variance units, or "
          f"{100 * transition_component / raw_within:.1f}% of raw within-person variance.")
    print(f"\nAcross participants, median raw variance = "
          f"{participant['raw_variance'].median():.4f}; "
          f"median adjusted variance = {participant['adjusted_variance'].median():.4f}")
    print(f"Participants whose sample variance decreased: "
          f"{(participant['variance_change'] < 0).sum()} / {len(participant)}")

    print(f"\nSaved outputs to {output_dir}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument("--password", default="action")
    args = parser.parse_args()
    root = args.repo_root.expanduser().resolve()
    csv_path = root / "scripts_evo" / "output" / f"{args.password}_attempts.csv"
    if not csv_path.is_file():
        parser.error(f"Missing {csv_path}; run 01_prepare_data.py first")
    analyze(csv_path, root / "scripts_evo" / "output" / f"adjusted_{args.password}")


if __name__ == "__main__":
    main()
