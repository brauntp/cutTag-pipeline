#!/usr/bin/env python3
"""Compute spike-in normalization factors for CUT&Tag samples.

Implements steps 5-7 of the Active Motif CUT&Tag-IT Spike-In protocol:

  5. Count uniquely aligning spike-in (Drosophila) tags and identify the
     sample with the fewest.
  6. normalization_factor = (lowest spike-in count) / (this sample's count),
     so the sample with the lowest spike-in count has a factor of 1.
  7. Repeat for all samples.

The factor is the fraction of primary-genome fragments retained when the
library is downsampled (step 8). Because spike-in tag yield depends on the
amount and avidity of the primary antibody, the minimum is taken within a
grouping column (default: `mark`) rather than across the whole experiment;
pass --group-by none for the literal, experiment-wide reading of the protocol.

Usage:
  spikein_norm_factors.py --counts data/spikein/*.spikein_counts.tsv \\
      --samplesheet samplesheet.tsv --output data/spikein/norm_factors.tsv \\
      [--group-by mark] [--count-column spikein_fragments_unique] \\
      [--min-spikein-fragments 1000]
"""

import argparse
import sys

import pandas as pd

# columns emitted by src/spikein_count.sh that may serve as the tag count
COUNT_COLUMNS = ("spikein_fragments_unique", "spikein_fragments_dedup", "spikein_fragments_raw")


def parse_args():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--counts", nargs="+", required=True,
                        help="per-sample spike-in count TSVs from src/spikein_count.sh")
    parser.add_argument("--samplesheet", required=True,
                        help="samplesheet.tsv, used for the grouping column")
    parser.add_argument("--output", required=True, help="output normalization factor table")
    parser.add_argument("--group-by", default="mark",
                        help="samplesheet column within which to take the minimum spike-in count, "
                             "or 'none' for one experiment-wide minimum (default: mark)")
    parser.add_argument("--count-column", default="spikein_fragments_unique", choices=COUNT_COLUMNS,
                        help="which spike-in count to normalize on (default: spikein_fragments_unique)")
    parser.add_argument("--min-spikein-fragments", type=int, default=1000,
                        help="fail if any sample has fewer spike-in fragments than this; such a sample "
                             "would set an unreliable floor for its whole group (default: 1000)")
    return parser.parse_args()


def main():
    args = parse_args()

    counts = pd.concat([pd.read_csv(f, sep="\t") for f in args.counts], ignore_index=True)
    if counts["sample"].duplicated().any():
        dupes = sorted(counts.loc[counts["sample"].duplicated(), "sample"])
        sys.exit(f"ERROR: duplicate samples in spike-in count files: {dupes}")

    samplesheet = pd.read_csv(args.samplesheet, sep="\t")
    missing = set(counts["sample"]) - set(samplesheet["sample"])
    if missing:
        sys.exit(f"ERROR: samples in spike-in counts but not in samplesheet: {sorted(missing)}")

    group_by = args.group_by.strip()
    if group_by.lower() == "none":
        df = counts.copy()
        df["group"] = "all_samples"
    else:
        if group_by not in samplesheet.columns:
            sys.exit(f"ERROR: --group-by column '{group_by}' not in samplesheet "
                     f"(available: {list(samplesheet.columns)})")
        df = counts.merge(samplesheet[["sample", group_by]], on="sample", how="left")
        df = df.rename(columns={group_by: "group"})

    count_col = args.count_column
    df["spikein_count"] = df[count_col]

    zero = df.loc[df["spikein_count"] <= 0, "sample"].tolist()
    if zero:
        sys.exit(f"ERROR: zero spike-in fragments ({count_col}) for: {sorted(zero)}. "
                 "A normalization factor cannot be computed. Check that the spike-in antibody was "
                 "added and that SPIKEIN_GENOME points at the correct index.")

    low = df.loc[df["spikein_count"] < args.min_spikein_fragments, ["sample", "spikein_count"]]
    if not low.empty:
        detail = ", ".join(f"{s}={int(n)}" for s, n in low.itertuples(index=False))
        sys.exit(f"ERROR: spike-in fragment counts below --min-spikein-fragments "
                 f"({args.min_spikein_fragments}): {detail}. These samples would set the downsampling "
                 "floor for their group. Inspect the counts and either re-run with a lower threshold "
                 "or drop the affected samples.")

    # step 6: factor = group minimum / this sample; the minimum sample gets 1.0
    df["group_min_spikein"] = df.groupby("group")["spikein_count"].transform("min")
    df["norm_factor"] = df["group_min_spikein"] / df["spikein_count"]
    reference = df.loc[df.groupby("group")["spikein_count"].idxmin()].set_index("group")["sample"]
    df["reference_sample"] = df["group"].map(reference)

    # step 8: fragments retained after downsampling the primary-genome library
    df["target_fragments"] = (df["primary_fragments"] * df["norm_factor"]).round().astype("int64")
    df["spikein_percent"] = (100 * df["spikein_count"] /
                             (df["spikein_count"] + df["primary_fragments"])).round(4)

    out_cols = ["sample", "group", "spikein_fragments_raw", "crossmapped_fragments",
                "spikein_fragments_unique", "spikein_fragments_dedup", "spikein_count",
                "primary_fragments", "spikein_percent", "group_min_spikein",
                "reference_sample", "norm_factor", "target_fragments"]
    df = df[out_cols].sort_values(["group", "norm_factor"], ascending=[True, False])
    df.to_csv(args.output, sep="\t", index=False, float_format="%.6f")

    # a wide dynamic range means most reads are being discarded; worth flagging
    for group, sub in df.groupby("group"):
        smallest = sub["norm_factor"].min()
        if smallest < 0.1:
            worst = sub.loc[sub["norm_factor"].idxmin(), "sample"]
            print(f"WARNING: group '{group}' spans a >10-fold spike-in range; {worst} retains "
                  f"{100 * smallest:.1f}% of its fragments after downsampling.", file=sys.stderr)


if __name__ == "__main__":
    main()
