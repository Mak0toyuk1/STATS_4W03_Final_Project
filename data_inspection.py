
from pathlib import Path
import pandas as pd

# Start with just one week
path = Path("data/week_1.csv.gz")
df = pd.read_csv(path)

print("Shape:", df.shape)
print("\nColumns:")
print(df.dtypes)

print("\nFirst 5 rows:")
print(df.head().to_string())

print("\nMissing values:")
print(df.isna().sum())

print("\nUnique participants:")
print(df["participant_id"].nunique())

# Each grouping represents a password-typing attempt
attempt_cols = [
    "participant_id",
    "session_num",
    "phrase_index",
    "repetition"
]

print("\nNumber of typing attempts:")
print(df.groupby(attempt_cols).ngroups)

print("\nEvents per participant:")
print(df.groupby("participant_id").size().describe())
