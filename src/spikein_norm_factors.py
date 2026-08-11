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

Deliberately STANDARD LIBRARY ONLY (no pandas). The arithmetic is a group-wise
minimum and a division, which needs no dataframe, and avoiding the dependency
means this rule runs in the same environment/container as the samtools rules
(envs/align.yml, align.sif) instead of requiring one of its own. That matters
on shared clusters where the image folder is prebuilt and read-only.

Usage:
  spikein_norm_factors.py --counts data/spikein/*.spikein_counts.tsv \\
      --samplesheet samplesheet.tsv --output data/spikein/norm_factors.tsv \\
      [--group-by mark] [--count-column spikein_fragments_unique] \\
      [--min-spikein-fragments 1000]
"""

import argparse
import csv
import sys

# columns emitted by src/spikein_count.sh that may serve as the tag count
COUNT_COLUMNS = ("spikein_fragments_unique", "spikein_fragments_dedup", "spikein_fragments_raw")

OUT_COLS = ["sample", "group", "spikein_fragments_raw", "crossmapped_fragments",
            "spikein_fragments_unique", "spikein_fragments_dedup", "spikein_count",
            "primary_fragments", "spikein_percent", "group_min_spikein",
            "reference_sample", "norm_factor", "target_fragments",
            "group_median_spikein", "scale_factor"]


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


def read_tsv(path):
    """Read a tab-delimited file into a list of dicts."""
    with open(path, newline="") as handle:
        return list(csv.DictReader(handle, delimiter="\t"))


def main():
    args = parse_args()

    rows = []
    for path in args.counts:
        rows.extend(read_tsv(path))
    if not rows:
        sys.exit("ERROR: no rows read from the spike-in count files.")

    seen = {}
    for row in rows:
        seen[row["sample"]] = seen.get(row["sample"], 0) + 1
    dupes = sorted(s for s, n in seen.items() if n > 1)
    if dupes:
        sys.exit("ERROR: duplicate samples in spike-in count files: {}".format(dupes))

    sheet = read_tsv(args.samplesheet)
    if not sheet:
        sys.exit("ERROR: samplesheet {} is empty.".format(args.samplesheet))
    sheet_cols = list(sheet[0].keys())
    sheet_by_sample = {r["sample"]: r for r in sheet}

    missing = sorted(set(seen) - set(sheet_by_sample))
    if missing:
        sys.exit("ERROR: samples in spike-in counts but not in samplesheet: {}".format(missing))

    group_by = args.group_by.strip()
    if group_by.lower() != "none" and group_by not in sheet_cols:
        sys.exit("ERROR: --group-by column '{}' not in samplesheet (available: {})".format(
            group_by, sheet_cols))

    count_col = args.count_column
    for row in rows:
        if group_by.lower() == "none":
            row["group"] = "all_samples"
        else:
            row["group"] = sheet_by_sample[row["sample"]][group_by]
        try:
            row["spikein_count"] = int(row[count_col])
            row["primary_fragments"] = int(row["primary_fragments"])
        except (KeyError, ValueError) as err:
            sys.exit("ERROR: could not read integer counts for sample {} ({}). "
                     "Expected columns '{}' and 'primary_fragments'.".format(
                         row.get("sample", "?"), err, count_col))

    zero = sorted(r["sample"] for r in rows if r["spikein_count"] <= 0)
    if zero:
        sys.exit("ERROR: zero spike-in fragments ({}) for: {}. "
                 "A normalization factor cannot be computed. Check that the spike-in antibody was "
                 "added and that SPIKEIN_GENOME points at the correct index.".format(count_col, zero))

    low = [(r["sample"], r["spikein_count"]) for r in rows
           if r["spikein_count"] < args.min_spikein_fragments]
    if low:
        detail = ", ".join("{}={}".format(s, n) for s, n in sorted(low))
        sys.exit("ERROR: spike-in fragment counts below --min-spikein-fragments ({}): {}. "
                 "These samples would set the downsampling floor for their group. Inspect the counts "
                 "and either re-run with a lower threshold or drop the affected samples.".format(
                     args.min_spikein_fragments, detail))

    # step 6: factor = group minimum / this sample; the minimum sample gets 1.0
    group_min = {}
    group_ref = {}
    for row in rows:
        g, n = row["group"], row["spikein_count"]
        if g not in group_min or n < group_min[g]:
            group_min[g], group_ref[g] = n, row["sample"]

    for row in rows:
        g = row["group"]
        row["group_min_spikein"] = group_min[g]
        row["reference_sample"] = group_ref[g]
        row["norm_factor"] = group_min[g] / row["spikein_count"]
        # step 8: fragments retained after downsampling the primary-genome library
        row["target_fragments"] = int(round(row["primary_fragments"] * row["norm_factor"]))
        total = row["spikein_count"] + row["primary_fragments"]
        row["spikein_percent"] = round(100.0 * row["spikein_count"] / total, 4) if total else 0.0

    # Scale factors, for METHOD: scale. Same relative normalization as
    # norm_factor -- scale_factor / norm_factor is a constant within a group, so
    # no between-sample comparison changes -- but anchored at the group MEDIAN
    # rather than the minimum.
    #
    # The minimum is the right anchor for downsampling because reads can only be
    # discarded, never invented, so the shallowest sample sets the ceiling.
    # Scaling has no such constraint, and anchoring at the minimum would push
    # every other sample's factor toward zero (0.001 or lower when spike-in
    # yield varies widely), producing bigwigs whose values are unreadably small.
    # The median keeps factors near 1.
    for group in {r["group"] for r in rows}:
        sub = sorted(r["spikein_count"] for r in rows if r["group"] == group)
        mid = len(sub) // 2
        median = sub[mid] if len(sub) % 2 else (sub[mid - 1] + sub[mid]) / 2.0
        for row in rows:
            if row["group"] == group:
                row["group_median_spikein"] = median
                row["scale_factor"] = median / row["spikein_count"]

    rows.sort(key=lambda r: (r["group"], -r["norm_factor"]))

    with open(args.output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
        writer.writerow(OUT_COLS)
        for row in rows:
            writer.writerow([
                "{:.6f}".format(row[c])
                if c in ("norm_factor", "spikein_percent", "scale_factor", "group_median_spikein")
                else row.get(c, "")
                for c in OUT_COLS])

    # a wide dynamic range means most reads are being discarded; worth flagging
    for g in sorted(group_min):
        sub = [r for r in rows if r["group"] == g]
        worst_row = min(sub, key=lambda r: r["norm_factor"])
        if worst_row["norm_factor"] < 0.1:
            sys.stderr.write("WARNING: group '{}' spans a >10-fold spike-in range; {} retains "
                             "{:.1f}% of its fragments after downsampling.\n".format(
                                 g, worst_row["sample"], 100 * worst_row["norm_factor"]))


if __name__ == "__main__":
    main()
