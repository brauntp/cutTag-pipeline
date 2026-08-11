# common holds pyhton function to be used in the snakefile
import pandas as pd

# map samples to fastqs
def get_samples():
    """
    return list of samples from samplesheet.tsv
    """
    return list(st.index)

def get_marks():
    """
    return list of marks from samplesheet.tsv
    """
    return list(st['mark'])

def get_mark_conditions():
    """
    return list of samples by condition
    """
    st['mark_condition']=st['mark'].astype(str)+"_"+st['condition']
    return st['mark_condition'].unique().tolist()

def get_tracks_by_mark_condition(wildcards):
    """
    return list of tracks by mark_condition
    """
    st['mark_condition']=st['mark'].astype(str)+"_"+st['condition']
    samps=st.groupby(["mark_condition"])['sample'].apply(list)[wildcards.mark_condition]
    return [f"data/tracks/{s}.bw" for s in samps]
    
def get_peaks_by_mark_condition(wildcards):
    """
    return list of peaks by mark_condition
    """
    st['mark_condition']=st['mark'].astype(str)+"_"+st['condition']
    samps=st.groupby(["mark_condition"])['sample'].apply(list)[wildcards.mark_condition]
    return [f"data/callpeaks/{s}_peaks.bed" for s in samps]

def get_peaks_by_mark_condition_blacklist(wildcards):
    """
    return list of peaks by mark_condition
    """
    st['mark_condition']=st['mark'].astype(str)+"_"+st['condition']
    samps=st.groupby(["mark_condition"])['sample'].apply(list)[wildcards.mark_condition]
    return [f"data/callpeaks/{s}_peaks_noBlacklist.bed" for s in samps]


def get_bowtie2_input(wildcards):
    """
    returns reads associated with a sample
    """
    r1=st.loc[wildcards.sample]['R1']
    r2=st.loc[wildcards.sample]['R2']
    return r1,r2

def get_reads():
    """
    get list of all reads
    """
    rlist=list(st['R1'])+list(st['R2'])
    rlist=[os.path.basename(f).split('.')[0] for f in rlist]
    return rlist

def get_igg(wildcards):
    """
    Returns the igg file for the sample unless
    the sample is IgG then no control file is used.
    """ 
    if config['USEIGG']:
        igg=st.loc[wildcards.sample]['igg']
        iggbam=f'data/markd/{igg}.sorted.markd.bam'
        isigg=config['IGG'] in wildcards.sample
        if not isigg:
            return f'-c {iggbam}'
        else:
            return ""
    else:
        return ""

def get_callpeaks(wildcards):
    """
    Returns the callpeaks input files
    """
    bam=f"data/markd/{wildcards.sample}.sorted.markd.bam"
    bai=f"data/markd/{wildcards.sample}.sorted.markd.bam.bai"
    if config["USEIGG"]:
        igg=st.loc[wildcards.sample]['igg']
        iggbam=f'data/markd/{igg}.sorted.markd.bam'
        iggbam=f'data/markd/{igg}.sorted.markd.bam.bai'
        isigg=config['IGG'] in wildcards.sample
        if not isigg:
            return [bam,bai,iggbam]
        else:
            return [bam,bai]
    else:
        return [bam,bai]

def callpeaks_params(wildcards):
    """
    Returns callpeaks parameters specified by the user in the samplesheet
    """
    params = st.loc[wildcards.sample]['gopeaks']
    if params == "-":
        return ""
    else:
        return params

### spike-in normalization ###################################################
# When config["SPIKEIN"]["USE_SPIKEIN"] is True, every rule that consumes an
# alignment reads the spike-in-downsampled BAM instead of the markd BAM. These
# helpers are the single place that switch is made, so the rules themselves
# don't need to branch.

def use_spikein():
    """
    True if spike-in normalization is enabled in config.yml.
    """
    return bool(config.get("SPIKEIN", {}).get("USE_SPIKEIN", False))


def spikein_setting(key, default=None):
    """
    return a value from the SPIKEIN block of config.yml
    """
    return config.get("SPIKEIN", {}).get(key, default)


def spikein_method():
    """
    "scale" (default) or "downsample" -- how the spike-in factors are applied.

    scale:      full-depth BAMs are kept; the factor becomes a bamCoverage
                --scaleFactor and a fixed DESeq2/Diffbind size factor.
    downsample: the literal protocol step 8 -- subsample each library first.
    """
    method = str(spikein_setting("METHOD", "scale")).strip().lower()
    if method not in ("scale", "downsample"):
        raise WorkflowError(
            f"SPIKEIN.METHOD is '{method}'; expected 'scale' or 'downsample'.")
    return method


def use_downsampling():
    """
    True only when spike-in mode is on AND the downsampling method is selected.
    Scale mode leaves the BAMs at full depth.
    """
    return use_spikein() and spikein_method() == "downsample"


def get_analysis_bam(sample):
    """
    return the BAM that downstream analysis should use for a sample:
    the spike-in-downsampled BAM only when SPIKEIN.METHOD is "downsample",
    otherwise the duplicate-marked BAM at full depth.
    """
    if use_downsampling():
        return f"data/downsample/{sample}.ds.bam"
    return f"data/markd/{sample}.sorted.markd.bam"


def get_analysis_bai(sample):
    """
    return the index accompanying get_analysis_bam()
    """
    return get_analysis_bam(sample) + ".bai"


def get_analysis_bam_wc(wildcards):
    """
    input function form of get_analysis_bam()
    """
    return get_analysis_bam(wildcards.sample)


def get_analysis_bai_wc(wildcards):
    """
    input function form of get_analysis_bai()
    """
    return get_analysis_bai(wildcards.sample)


def get_analysis_bam_bai_wc(wildcards):
    """
    input function returning the analysis BAM and its index
    """
    sample = wildcards.sample
    return [get_analysis_bam(sample), get_analysis_bai(sample)]


def get_spikein_igg(wildcards):
    """
    GoPeaks control flag pointing at the analysis BAM for the sample's IgG.
    Mirrors get_igg() but respects the spike-in switch, so a downsampled
    target library is compared against an equally downsampled control.
    """
    if not config['USEIGG']:
        return ""
    if config['IGG'] in wildcards.sample:
        return ""
    igg = st.loc[wildcards.sample]['igg']
    return f'-c {get_analysis_bam(igg)}'


def get_callpeaks_spikein(wildcards):
    """
    Returns the callpeaks input files, respecting the spike-in switch.
    Mirrors get_callpeaks() but also declares the IgG index, which the
    original omitted (it listed the .bai path twice under the name iggbam).
    """
    files = [get_analysis_bam(wildcards.sample), get_analysis_bai(wildcards.sample)]
    if config["USEIGG"] and config['IGG'] not in wildcards.sample:
        igg = st.loc[wildcards.sample]['igg']
        files += [get_analysis_bam(igg), get_analysis_bai(igg)]
    return files


def get_tracks_normalization():
    """
    bamCoverage --normalizeUsing argument.

    Off in either spike-in mode. CPM rescales every track to the same total
    signal, which would discard exactly the global differences the spike-in was
    added to measure -- whether those differences were installed by
    downsampling or are being applied as a --scaleFactor.
    """
    return "None" if use_spikein() else "CPM"


def spikein_scale_mode():
    """
    True when the spike-in factor should be applied as a scale factor rather
    than by downsampling.
    """
    return use_spikein() and spikein_method() == "scale"


def read_norm_factors(path="data/spikein/norm_factors.tsv"):
    """
    {sample: norm_factor} from the factor table.

    NOT usable from a rule's params: -- those are evaluated when the DAG is
    built, before this table exists. src/spikein_scalefactor.sh reads the table
    inside the shell command instead, at rule-execution time. This helper is
    kept for interactive inspection and for the QC plot rule, which runs after
    the table is produced.
    """
    import csv
    factors = {}
    with open(path, newline="") as handle:
        for row in csv.DictReader(handle, delimiter="\t"):
            factors[row["sample"]] = float(row["norm_factor"])
    return factors


def get_spikein_counts(wildcards):
    """
    return the per-sample spike-in count tables for all samples
    """
    return expand("data/spikein/{sample}.spikein_counts.tsv", sample=samps)


def get_deseq2_size_factors():
    """
    Path to the DESeq2 size factor table, or [] when spike-in mode is off.

    Both spike-in modes supply this table; the values differ.

    downsample mode: counts are already depth-equalized, so every sizeFactor is
        1 -- deseq2.R fixes them rather than estimating, which would undo the
        spike-in scaling.
    scale mode: counts are at full depth, so sizeFactor = 1 / norm_factor.
        DESeq2 divides counts by the size factor, so this multiplies each
        sample by its spike-in factor -- the same normalization downsampling
        applies to reads, applied to counts instead.
    """
    return "data/spikein/deseq2_size_factors.tsv" if use_spikein() else []


def defect_mode(wildcards, attempt):
    if attempt == 1:
        return ""
    elif attempt > 1:
        return "-D"
