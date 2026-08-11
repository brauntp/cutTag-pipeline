#!/bin/bash

# Look up one sample's spike-in normalization factor and emit it as a
# bamCoverage --scaleFactor flag.
#
# This exists because a Snakemake `params:` function is evaluated when the DAG
# is built, which is before data/spikein/norm_factors.tsv is produced by the
# workflow. Reading the table here -- inside the shell command, at rule
# execution time -- is what makes the dependency work.
#
# Prints nothing when the factor table is absent or the sample is not in it and
# ALLOW_MISSING is set, so the caller can run without a scale factor.
#
# Usage:
#   spikein_scalefactor.sh SAMPLE FACTOR_TSV

set -euo pipefail

SAMPLE="${1:?usage: spikein_scalefactor.sh SAMPLE FACTOR_TSV}"
FACTOR_TSV="${2:?usage: spikein_scalefactor.sh SAMPLE FACTOR_TSV}"

if [ ! -s "${FACTOR_TSV}" ]; then
	echo "ERROR: spike-in factor table not found or empty: ${FACTOR_TSV}" >&2
	exit 1
fi

FACTOR=$(awk -v FS='\t' -v sample="${SAMPLE}" '
	NR == 1 {
		for (i = 1; i <= NF; i++) {
			if ($i == "sample") { s = i }
			if ($i == "scale_factor") { f = i }
		}
		if (!s || !f) { bad = 1; exit }
		next
	}
	$s == sample { print $f; found = 1; exit }
	END {
		if (bad) { print "MISSING_COLUMN" }
		else if (!found) { print "NOT_FOUND" }
	}
' "${FACTOR_TSV}")

case "${FACTOR}" in
	MISSING_COLUMN)
		echo "ERROR: ${FACTOR_TSV} lacks a 'sample' and/or 'scale_factor' column." >&2
		exit 1
		;;
	NOT_FOUND)
		echo "ERROR: sample '${SAMPLE}' not found in ${FACTOR_TSV}." >&2
		exit 1
		;;
esac

# must be a positive number; a zero or negative factor would blank the track
if ! awk -v f="${FACTOR}" 'BEGIN { exit (f ~ /^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/ && f > 0) ? 0 : 1 }'; then
	echo "ERROR: normalization factor for '${SAMPLE}' is not a positive number: '${FACTOR}'" >&2
	exit 1
fi

printf -- '--scaleFactor %s' "${FACTOR}"
