#!/usr/bin/env python3
"""Prepare one fixed-password dataset for Bayesian keystroke verification.

Place at <repo>/analysis/bayesian_authentication/01_prepare_data.py and run
from the repository root. Uses Parkinson's existing cleaned samples; does
NOT fit an authentication model or perform train/test splitting.

log-transformed press-to-press intervals are approximately normally distributed around individual-specific means.
"""

import argparse
import sys
from pathlib import Path

import numpy as np
import pandas as pd


def prepare(samples, password_id, target):
    """One row per reconstructed exact-match attempt, with log press intervals.

    This is a reconstructed-string match, not a verified success label from the
    original collection system. Intervals <= 0 cannot be log-transformed.
    """
    records = []
    stats = {
        "candidate_attempts": 0,
        "nonmatching_reconstructions": 0,
        "nonpositive_or_nonfinite_intervals": 0,
        "accepted_attempts": 0,
        "accepted_with_gap_over_10_seconds": 0,
    }

    n = len(target)
    for sample in samples:
        if sample.password_id != password_id:
            continue
        stats["candidate_attempts"] += 1

        events = sample.char_events
        reconstructed = "".join(event.key for event in events)
        if reconstructed != target or len(events) != n:
            stats["nonmatching_reconstructions"] += 1
            continue

        pp_ms = np.array(
            [(events[k + 1].press - events[k].press).total_seconds() * 1000
             for k in range(n - 1)],
            dtype=float,
        )
        if not np.isfinite(pp_ms).all() or (pp_ms <= 0).any():
            stats["nonpositive_or_nonfinite_intervals"] += 1
            continue

        if (pp_ms > 10000).any():
            stats["accepted_with_gap_over_10_seconds"] += 1

        record = {
            "participant_id": sample.participant_id,
            "week": sample.week,
            "session_num": sample.session_num,
            "phrase_index": sample.phrase_index,
            "repetition": sample.repetition,
            "password_id": sample.password_id,
        }
        record.update({f"log_pp_{k + 1}": value
                       for k, value in enumerate(np.log(pp_ms))})
        records.append(record)
        stats["accepted_attempts"] += 1

    columns = ["participant_id", "week", "session_num", "phrase_index",
               "repetition", "password_id"] + [f"log_pp_{k}" for k in range(1, n)]
    result = pd.DataFrame(records, columns=columns)
    if not result.empty:
        result = result.sort_values(
            ["participant_id", "week", "session_num", "phrase_index", "repetition"]
        ).reset_index(drop=True)
    return result, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--password", default="action", help="Password ID in data/password_metadata.csv")
    parser.add_argument(
    "--repo-root",
    type=Path,
    default=Path(__file__).resolve().parent.parent,
    help="Project root containing data/ and code/"
)
    args = parser.parse_args()

    root = args.repo_root.expanduser().resolve()
    metadata_path = root / "data" / "password_metadata.csv"
    if not metadata_path.is_file():
        parser.error(f"Missing {metadata_path}; check --repo-root")

    metadata = pd.read_csv(metadata_path, dtype=str)
    match = metadata.loc[metadata["password_id"] == args.password]
    if len(match) != 1:
        parser.error(f"Expected exactly one metadata entry for {args.password!r}; found {len(match)}")
    target = match.iloc[0]["surface_form"]

    sys.path.insert(0, str(root / "code"))
    try:
        from data_loading import load_samples
    except ImportError as exc:
        parser.error(f"Could not import code/data_loading.py: {exc}")

    print(f"Loading Parkinson's reconstructed samples for {args.password!r} ...")
    samples = load_samples(output_dir=str(root / "data"), use_cache=True, verbose=False)
    table, stats = prepare(samples, args.password, target)

    if table.empty:
        parser.error("No usable attempts were found; no output was written")

    out_dir = root / "scripts_evo" / "output"
    out_dir.mkdir(parents=True, exist_ok=True)
    output_path = out_dir / f"{args.password}_attempts.csv"
    table.to_csv(output_path, index=False)

    print(f"Canonical password: {target!r} ({len(target)} characters)")
    for label, number in stats.items():
        print(f"  {label}: {number}")
    print(f"  participants: {table['participant_id'].nunique()}")
    print(f"  weeks: {sorted(table['week'].unique().tolist())}")
    print("\nFirst five rows:")
    print(table.head().round(3).to_string(index=False))
    print(f"\nSaved {len(table)} attempts to: {output_path}")
    print("NOTE: log_pp_k = natural log of PP duration in milliseconds.")
    print("NOTE: matching reconstructed characters is not a verified success label.")
    print("No clipping, data splitting or model fitting was performed.")


if __name__ == "__main__":
    main()
