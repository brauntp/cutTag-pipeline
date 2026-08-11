#!/bin/bash

# Downsample one sample's primary-genome BAM by its spike-in normalization
# factor (step 8 of the Active Motif CUT&Tag-IT Spike-In protocol).
#
# Fragments are subsampled as pairs: `samtools view -s` uses a hash of the read
# name, so both mates of a pair are kept or discarded together and the output
# stays properly paired.
#
# The sample with the lowest spike-in count has a factor of 1 and is copied
# rather than subsampled, so the reference library is never perturbed.
#
# Usage:
#   spikein_downsample.sh -s SAMPLE -i IN_BAM -f FACTOR_TSV -o OUT_BAM \
#                         [-d SEED] [-t THREADS]
#
#   -s  sample name (row to look up in the factor table)
#   -i  input BAM (data/markd/{sample}.sorted.markd.bam)
#   -f  normalization factor table from src/spikein_norm_factors.py
#   -o  output BAM
#   -d  random seed for subsampling (default 42)
#   -t  threads (default 1)

set -euo pipefail

SEED=42
THREADS=1

while getopts "s:i:f:o:d:t:" op; do
	case "$op" in
		s)  SAMPLE="$OPTARG";;
		i)  IN_BAM="$OPTARG";;
		f)  FACTOR_TSV="$OPTARG";;
		o)  OUT_BAM="$OPTARG";;
		d)  SEED="$OPTARG";;
		t)  THREADS="$OPTARG";;
		\?) exit 1;;
	esac
done

for required in SAMPLE IN_BAM FACTOR_TSV OUT_BAM; do
	if [ -z "${!required:-}" ]; then
		echo "ERROR: missing required argument for ${required}." >&2
		exit 1
	fi
done

if ! command -v samtools &> /dev/null; then
	echo "ERROR: samtools could not be found." >&2
	exit 1
fi

# pull this sample's normalization factor out of the table by column name
FACTOR=$(awk -v FS='\t' -v sample="${SAMPLE}" '
	NR == 1 {
		for (i = 1; i <= NF; i++) {
			if ($i == "sample") { s = i }
			if ($i == "norm_factor") { f = i }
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
		echo "ERROR: ${FACTOR_TSV} lacks a 'sample' or 'norm_factor' column." >&2
		exit 1;;
	NOT_FOUND)
		echo "ERROR: no normalization factor for sample '${SAMPLE}' in ${FACTOR_TSV}." >&2
		exit 1;;
esac

# guard against a malformed or out-of-range factor before touching the BAM
awk -v f="${FACTOR}" 'BEGIN {
	if (f !~ /^[0-9]*\.?[0-9]+([eE][-+]?[0-9]+)?$/) {
		print "ERROR: normalization factor \"" f "\" is not a number." > "/dev/stderr"; exit 1
	}
	if (f <= 0 || f > 1) {
		print "ERROR: normalization factor " f " is outside (0, 1]." > "/dev/stderr"; exit 1
	}
}'

echo "Sample ${SAMPLE}: spike-in normalization factor ${FACTOR}"

# a factor of 1 is the reference sample -- copy it through untouched
IS_ONE=$(awk -v f="${FACTOR}" 'BEGIN { print (f >= 0.999999) ? "yes" : "no" }')

if [ "${IS_ONE}" = "yes" ]; then
	echo "Factor is 1; copying BAM without subsampling."
	cp "${IN_BAM}" "${OUT_BAM}"
else
	# -s SEED.FRACTION keeps mates together by hashing the read name
	FRACTION=$(awk -v f="${FACTOR}" 'BEGIN { printf "%.8f", f }')
	if awk -v f="${FRACTION}" 'BEGIN { exit (f > 0) ? 1 : 0 }'; then
		echo "ERROR: normalization factor ${FACTOR} rounds to zero at 8 decimal places; " \
		     "this sample would retain no reads." >&2
		exit 1
	fi
	samtools view -@ "${THREADS}" -b -s "${SEED}${FRACTION#0}" -o "${OUT_BAM}" "${IN_BAM}"
fi

samtools index -@ "${THREADS}" "${OUT_BAM}"

kept=$(samtools view -@ "${THREADS}" -c -f 0x42 -F 0x904 "${OUT_BAM}")
echo "Sample ${SAMPLE}: ${kept} fragments retained after downsampling."
