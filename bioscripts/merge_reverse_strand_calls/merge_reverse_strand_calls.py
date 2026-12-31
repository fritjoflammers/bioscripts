#!/usr/bin/env python3
"""Pool strand-specific CpG methylation calls into canonical CpG coordinates.

Input: one row per observed reference position, with 1-based coordinates,
methylated/unmethylated counts, and a three-base context centred on the
position, always in the forward-reference orientation.

Output: six-column, 1-based Bismark-compatible coverage format (not BED).
Both strands are represented by the coordinate of the reference C.
"""

import argparse
import warnings

import numpy as np
import pandas as pd


def _nonnegative_integers(series: pd.Series, column: str) -> pd.Series:
    """Validate coordinates/counts before converting to integers."""
    values = pd.to_numeric(series, errors="raise")
    if (
        values.isna().any()
        or not np.isfinite(values).all()
        or (values < 0).any()
        or (values % 1 != 0).any()
        or (values >= 2**63).any()
    ):
        raise ValueError(f"{column} must contain non-negative 64-bit integers")
    return values.astype("int64")


def merge_reverse_strand_calls(
    df: pd.DataFrame, context_column_label: str = "REF_-1+1"
) -> pd.DataFrame:
    """Return one row per observed CpG dyad, pooling counts across strands."""
    required = ["seqname", "start", "numCs", "numTs", context_column_label]
    missing = [column for column in required if column not in df.columns]
    if missing:
        raise ValueError(f"Missing required columns: {', '.join(missing)}")

    data = df.loc[:, required].copy()
    if data["seqname"].isna().any():
        raise ValueError("Missing chromosome/scaffold names")

    data["start"] = _nonnegative_integers(data["start"], "start")
    if (data["start"] < 1).any():
        raise ValueError("Expected positive 1-based input coordinates")
    if "end" in df:
        end = _nonnegative_integers(df["end"], "end")
        if not (data["start"] == end).all():
            raise ValueError("Expected 1-based single-position records (start == end)")

    for column in ["numCs", "numTs"]:
        data[column] = _nonnegative_integers(data[column], column)

    # A missing/non-three-base context cannot establish CpG membership.
    context = data[context_column_label].astype("string").str.upper()
    valid_context = context.str.fullmatch(r"[ACGTRYSWKMBDHVN]{3}", na=False)
    if (~valid_context).any():
        warnings.warn(
            f"Ignoring {int((~valid_context).sum())} records with missing "
            "or invalid trinucleotide context",
            stacklevel=2,
        )

    # Forward C: xCG. Reverse C: CGx (reference G at position start).
    forward = valid_context & context.str.endswith("CG", na=False)
    reverse = valid_context & context.str.startswith("CG", na=False)
    keep = forward | reverse
    n_non_cpg = int((valid_context & ~keep).sum())
    if n_non_cpg:
        warnings.warn(f"Ignoring {n_non_cpg} non-CpG records", stacklevel=2)

    data = data.loc[keep, ["seqname", "start", "numCs", "numTs"]].copy()

    # A Bismark coverage file must have at most one entry per original base.
    if data.duplicated(["seqname", "start"]).any():
        raise ValueError("Duplicate input positions among CpG records")

    # Shift reverse-strand calls even if no forward-strand call exists.
    data.loc[reverse.loc[keep], "start"] -= 1
    if (data["start"] < 1).any():
        raise ValueError("Reverse CpG call maps outside the chromosome")

    # Pool raw counts; no outer join or special cases for missing strands.
    pooled = (
        data.groupby(["seqname", "start"], as_index=False, sort=True)
        [["numCs", "numTs"]]
        .sum()
    )

    # A zero-coverage dyad has no measurable methylation.
    coverage = pooled["numCs"] + pooled["numTs"]
    pooled = pooled.loc[coverage > 0].copy()
    pooled["perc_mCpG"] = (
        100.0 * pooled["numCs"] / (pooled["numCs"] + pooled["numTs"])
    )
    pooled["end"] = pooled["start"]

    return pooled[["seqname", "start", "end", "perc_mCpG", "numCs", "numTs"]]


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("-b", "--bed_file", required=True, help="Input annotated coverage file")
    parser.add_argument("-o", "--output_bed", required=True, help="Output Bismark-format coverage file (not BED)")
    parser.add_argument(
        "--context-column",
        default="REF_-1+1",
        help="Name of forward-reference trinucleotide context column",
    )
    args = parser.parse_args()

    df = pd.read_table(args.bed_file)
    merged = merge_reverse_strand_calls(df, args.context_column)
    merged.to_csv(
        args.output_bed, sep="\t", index=False, header=False, float_format="%.3f"
    )
    print(f"Saved {len(merged):,} CpG dyads to {args.output_bed}")


if __name__ == "__main__":
    main()
