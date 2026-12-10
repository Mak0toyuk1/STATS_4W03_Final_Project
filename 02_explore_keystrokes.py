#!/usr/bin/env python3
"""EDA for a fixed-password keystroke file prepared by 01_prepare_data.py.

Run from the keystroke repository root:
    python scripts_evo/02_explore_keystrokes.py --repo-root . --password action
    python scripts_evo/02_explore_keystrokes.py --repo-root . --password action --inspect-errors

The second command additionally reads the existing reconstructed samples, and
requires the repository's code/data_loading.py and password_metadata.csv.
"""

import argparse
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd


def get_password_text(root, password):
    metadata_file = root / "data" / "password_metadata.csv"
    if not metadata_file.exists():
        return None
    metadata = pd.read_csv(metadata_file, dtype=str)
    rows = metadata.loc[metadata["password_id"] == password, "surface_form"]
    return rows.iloc[0] if len(rows) == 1 else None


def explore_accepted(root, password, out_dir, target):
    path = root / "scripts_evo" / "output" / f"{password}_attempts.csv"
    attempts = pd.read_csv(path, dtype={"participant_id": str})
    cols = sorted(
        (c for c in attempts if c.startswith("log_pp_") and c[7:].isdigit()),
        key=lambda c: int(c[7:]),
    )
    if not cols or "participant_id" not in attempts or attempts.empty:
        raise ValueError("Missing participant_id, log_pp_* columns, or attempts")
    attempts[cols] = attempts[cols].apply(pd.to_numeric, errors="raise")
    if not np.isfinite(attempts[cols].to_numpy(dtype=float)).all():
        raise ValueError("The prepared CSV contains missing or nonfinite log PP values")

    attempts = attempts.reset_index().rename(columns={"index": "attempt_id"})
    long = attempts.melt(
        id_vars=["attempt_id", "participant_id"],
        value_vars=cols,
        var_name="transition", value_name="log_pp",
    )
    long["transition_index"] = long["transition"].str.extract(r"(\d+)$").astype(int)

    # 1 & 2: Pooled observations within each participant, and between participants.
    participant = (long.groupby("participant_id")["log_pp"]
                   .agg(n_intervals="size", mean_log_pp="mean",
                        var_log_pp="var", sd_log_pp="std")
                   .reset_index())

    # 3: Means and variances within attempts (only a few intervals per attempt).
    attempt_stats = (long.groupby(["attempt_id", "participant_id"])["log_pp"]
                     .agg(n_intervals="size", attempt_mean="mean",
                          attempt_variance="var")
                     .reset_index())
    info_cols = [c for c in ["attempt_id", "week", "session_num",
                             "phrase_index", "repetition"] if c in attempts]
    attempt_stats = attempt_stats.merge(attempts[info_cols], on="attempt_id", how="left")

    # 5: How attempt-level summaries vary within each participant.
    across_attempts = (attempt_stats.groupby("participant_id")
                       .agg(n_attempts=("attempt_id", "size"),
                            mean_attempt_mean=("attempt_mean", "mean"),
                            var_of_attempt_means=("attempt_mean", "var"),
                            mean_attempt_variance=("attempt_variance", "mean"))
                       .reset_index())
    participant = participant.merge(across_attempts, on="participant_id")

    # 4: Key-transition summaries, pooled across participants (descriptive only).
    transitions = (long.groupby("transition_index")["log_pp"]
                   .agg(n_intervals="size", mean_log_pp="mean",
                        var_log_pp="var", sd_log_pp="std")
                   .reset_index())
    if target is not None and len(target) - 1 == len(cols):
        transitions["key_pair"] = transitions["transition_index"].map(
            lambda k: f"{target[k-1]} -> {target[k]}"
        )
    else:
        transitions["key_pair"] = transitions["transition_index"].map(
            lambda k: f"transition {k}"
        )

    participant.to_csv(out_dir / "participant_summary.csv", index=False)
    attempt_stats.to_csv(out_dir / "attempt_summary.csv", index=False)
    transitions.to_csv(out_dir / "transition_summary.csv", index=False)

    # Descriptive decomposition: Var(Y) = E[Var(Y | person)] + Var(E[Y | person]).
    # Weights reflect how many PP intervals each participant contributed.
    n = participant["n_intervals"].to_numpy()
    w = n / n.sum()
    grand_mean = long["log_pp"].mean()
    within = np.sum(w * (n - 1) / n * participant["var_log_pp"].fillna(0))
    between = np.sum(w * (participant["mean_log_pp"] - grand_mean) ** 2)
    print(f"Prepared attempts: {len(attempts)}; participants: {len(participant)}")
    print(f"Overall variance in log PP: {within + between:.4f}")
    print(f"  Within-participant component:  {within:.4f}")
    print(f"  Between-participant component: {between:.4f}")
    print("\nAcross-participant summary of individual means and variances:")
    print(participant[["mean_log_pp", "var_log_pp", "n_attempts"]].describe().round(3))
    print("\nKey-transition summaries:")
    print(transitions[["key_pair", "n_intervals", "mean_log_pp", "var_log_pp"]]
          .round(3).to_string(index=False))

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.scatter(participant["mean_log_pp"], participant["sd_log_pp"], alpha=0.7)
    ax.set(xlabel="Participant mean log(PP ms)",
           ylabel="Participant SD of log(PP ms)",
           title="Individual differences in typing speed and variability")
    fig.tight_layout()
    fig.savefig(out_dir / "participant_mean_vs_sd.png", dpi=150)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 4))
    ax.errorbar(transitions["key_pair"], transitions["mean_log_pp"],
                yerr=transitions["sd_log_pp"], fmt="o", capsize=3)
    ax.set(xlabel="Key transition", ylabel="Mean log(PP ms) +/- SD",
           title="Timing by key transition")
    ax.tick_params(axis="x", rotation=40)
    fig.tight_layout()
    fig.savefig(out_dir / "transition_summary.png", dpi=150)
    plt.close(fig)
    return participant


def inspect_exclusions(root, password, target, participant, out_dir):
    """Exploratory only: reconstructed-string mismatches are not verified failures."""
    if target is None:
        raise ValueError("Need data/password_metadata.csv to inspect mismatches")
    sys.path.insert(0, str(root / "code"))
    from data_loading import load_samples
    samples = load_samples(output_dir=str(root / "data"), use_cache=True, verbose=False)
    records = []
    for sample in samples:
        if str(sample.password_id) != password:
            continue
        events = sample.char_events
        typed = "".join(str(event.key) for event in events)
        exact = typed == target and len(events) == len(target)
        timing_mean = np.nan
        if len(events) >= 2:
            pp = np.array([(events[k + 1].press - events[k].press).total_seconds() * 1000
                           for k in range(len(events) - 1)], dtype=float)
            if np.isfinite(pp).all() and (pp > 0).all():
                timing_mean = np.log(pp).mean()
        records.append({"participant_id": str(sample.participant_id),
                        "exact_reconstruction": bool(exact),
                        "mean_log_pp_if_valid": timing_mean})

    raw = pd.DataFrame.from_records(records)
    if raw.empty:
        print("No raw reconstructed attempts found for this password")
        return
    by_person = (raw.groupby("participant_id")
                 .agg(n_candidate_attempts=("exact_reconstruction", "size"),
                      n_exact=("exact_reconstruction", "sum"),
                      n_valid_timing=("mean_log_pp_if_valid", "count"))
                 .reset_index())
    by_person["nonmatch_rate"] = 1 - by_person["n_exact"] / by_person["n_candidate_attempts"]
    by_person = by_person.merge(
        participant[["participant_id", "mean_log_pp", "var_log_pp"]],
        on="participant_id", how="left",
    )
    by_person.to_csv(out_dir / "reconstruction_mismatch_summary.csv", index=False)
    print("\nReconstructed attempts:", len(raw))
    print("Nonmatching reconstruction rate:", f"{1 - raw['exact_reconstruction'].mean():.1%}")
    print("Spearman correlation: nonmatch rate vs accepted-only mean log PP:",
          round(by_person["nonmatch_rate"].corr(by_person["mean_log_pp"],
                                                 method="spearman"), 3))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo-root", type=Path, default=Path.cwd())
    parser.add_argument("--password", default="action")
    parser.add_argument("--inspect-errors", action="store_true")
    args = parser.parse_args()
    root = args.repo_root.expanduser().resolve()
    out_dir = root / "scripts_evo" / "output" / f"eda_{args.password}"
    out_dir.mkdir(parents=True, exist_ok=True)
    target = get_password_text(root, args.password)
    participant = explore_accepted(root, args.password, out_dir, target)
    if args.inspect_errors:
        inspect_exclusions(root, args.password, target, participant, out_dir)
    print(f"\nSaved EDA tables and figures in {out_dir}")


if __name__ == "__main__":
    main()
