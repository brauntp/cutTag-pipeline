#!/bin/bash

# Count uniquely aligning spike-in (e.g. Drosophila) tags for one sample.
#
# Implements step 5 of the Active Motif CUT&Tag-IT Spike-In normalization
# protocol: "Count uniquely aligning Drosophila sequence tags".
#
# A "tag" here is a fragment (read pair), counted once per pair, not once per
# read. A fragment is counted when it:
#   - aligned to the spike-in genome as a proper pair,
#   - is a primary alignment (not secondary/supplementary, not QC-fail),
#   - has MAPQ >= the threshold (uniqueness filter), and
#   - (optionally) has no alignment to the primary/test genome, which removes
#     fragments from conserved regions that map to both references.
#
# Usage:
#   spikein_count.sh -s SAMPLE -i SPIKEIN_BAM -p PRIMARY_BAM -o OUT_TSV \
#                    [-q MAPQ] [-x] [-t THREADS]
#
#   -s  sample name (written to the output table)
#   -i  BAM of reads aligned to the spike-in genome
#   -p  BAM of reads aligned to the primary/test genome
#   -o  output TSV path
#   -q  minimum MAPQ for a spike-in alignment (default 30)
#   -x  exclude fragments that also align to the primary genome (cross-mapped)
#   -t  threads for samtools decompression (default 1)

set -euo pipefail

MAPQ=30
EXCLUDE_CROSSMAPPED=false
THREADS=1

while getopts "s:i:p:o:q:t:x" op; do
	case "$op" in
		s)  SAMPLE="$OPTARG";;
		i)  SPIKEIN_BAM="$OPTARG";;
		p)  PRIMARY_BAM="$OPTARG";;
		o)  OUTFILE="$OPTARG";;
		q)  MAPQ="$OPTARG";;
		t)  THREADS="$OPTARG";;
		x)  EXCLUDE_CROSSMAPPED=true;;
		\?) exit 1;;
	esac
done

for required in SAMPLE SPIKEIN_BAM PRIMARY_BAM OUTFILE; do
	if [ -z "${!required:-}" ]; then
		echo "ERROR: missing required argument for ${required}." >&2
		exit 1
	fi
done

if ! command -v samtools &> /dev/null; then
	echo "ERROR: samtools could not be found." >&2
	exit 1
fi

tmpdir=$(mktemp -d "$(dirname "${OUTFILE}")/${SAMPLE}.spikein.XXXXXX")
trap 'rm -rf "${tmpdir}"' EXIT

# -f 0x42 = proper pair AND first in pair -> exactly one record per fragment
# -F 0x904 = drop unmapped, secondary and supplementary alignments
FRAG_FLAGS=(-f 0x42 -F 0x904)

# 1. fragment names aligning to the spike-in genome above the MAPQ threshold
samtools view -@ "${THREADS}" "${FRAG_FLAGS[@]}" -q "${MAPQ}" "${SPIKEIN_BAM}" \
	| cut -f1 | LC_ALL=C sort -u > "${tmpdir}/spikein_names.txt"
raw=$(wc -l < "${tmpdir}/spikein_names.txt" | tr -d "[:space:]")

# 2. of those, the ones that also align to the primary genome (cross-mapped).
#    `samtools view -N` (read-name filter) needs samtools >= 1.12; on older
#    builds fall back to listing every primary-genome fragment name and
#    intersecting, which is slower but equivalent.
if [ "${EXCLUDE_CROSSMAPPED}" = true ] && [ -s "${tmpdir}/spikein_names.txt" ]; then
	if samtools view -? 2>&1 | grep -q -- "-N FILE"; then
		samtools view -@ "${THREADS}" -N "${tmpdir}/spikein_names.txt" "${PRIMARY_BAM}" \
			| cut -f1 | LC_ALL=C sort -u > "${tmpdir}/crossmapped_names.txt"
	else
		samtools view -@ "${THREADS}" -F 0x904 "${PRIMARY_BAM}" \
			| cut -f1 | LC_ALL=C sort -u \
			| LC_ALL=C comm -12 "${tmpdir}/spikein_names.txt" - \
			> "${tmpdir}/crossmapped_names.txt"
	fi
	LC_ALL=C comm -23 "${tmpdir}/spikein_names.txt" "${tmpdir}/crossmapped_names.txt" \
		> "${tmpdir}/unique_names.txt"
else
	: > "${tmpdir}/crossmapped_names.txt"
	cp "${tmpdir}/spikein_names.txt" "${tmpdir}/unique_names.txt"
fi
crossmapped=$(wc -l < "${tmpdir}/crossmapped_names.txt" | tr -d "[:space:]")
unique=$(wc -l < "${tmpdir}/unique_names.txt" | tr -d "[:space:]")

# 3. distinct fragment coordinates among the retained spike-in fragments.
#    Reported for QC and available as an alternative (duplicate-collapsed)
#    basis for the normalization factor.
if [ -s "${tmpdir}/unique_names.txt" ]; then
	dedup=$(samtools view -@ "${THREADS}" "${FRAG_FLAGS[@]}" -q "${MAPQ}" "${SPIKEIN_BAM}" \
		| awk -v OFS='\t' 'NR==FNR {keep[$1]; next} ($1 in keep) {print $3,$4,$9}' \
			"${tmpdir}/unique_names.txt" - \
		| LC_ALL=C sort -u | wc -l | tr -d "[:space:]")
else
	dedup=0
fi

# 4. primary-genome fragment count, for the spike-in percentage in the QC table
primary=$(samtools view -@ "${THREADS}" "${FRAG_FLAGS[@]}" -c "${PRIMARY_BAM}")

printf 'sample\tspikein_fragments_raw\tcrossmapped_fragments\tspikein_fragments_unique\tspikein_fragments_dedup\tprimary_fragments\tmapq_cutoff\texclude_crossmapped\n' > "${OUTFILE}"
printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' \
	"${SAMPLE}" "${raw}" "${crossmapped}" "${unique}" "${dedup}" "${primary}" "${MAPQ}" "${EXCLUDE_CROSSMAPPED}" >> "${OUTFILE}"
