# CutAndQC performs initial QC on CutAndTag projects
import glob
import os 
from pathlib import Path,PurePath,PurePosixPath
from collections import defaultdict
import pandas as pd
from snakemake.utils import validate, min_version
import plotly as plt
import plotly.graph_objects as go

##### set minimum snakemake version #####
min_version("5.32.0")

include: "src/common.py"

# validate inputs

configfile: "config.yml"
validate(config, schema="schemas/config.schema.yml")

st = pd.read_table('samplesheet.tsv').set_index('sample',drop=False)
validate(st, schema="schemas/samples.schema.yml")

deseq2_md = pd.read_table("src/deseq2_metadata.csv", sep = ",").set_index('sample', drop = False)
validate(deseq2_md, schema="schemas/deseq2.schema.yml")

diffbind_md = pd.read_table("src/diffbind_config.csv", sep = ",").set_index('SampleID', drop = False)
validate(diffbind_md, schema="schemas/diffbind.schema.yml")

# parse config files

samps = get_samples()
reads= get_reads()
marks=get_marks()
mark_conditions=get_mark_conditions()

if not os.path.exists("data/fastqc"):
    os.makedirs("data/fastqc")

marks = get_marks()
sample_noigg = [k for k in samps if config["IGG"] not in k]
marks_noigg = [m for m in marks if config["IGG"] not in m]

blacklist_file = config["BLACKLIST"].strip()

# spike-in normalization: fail early and loudly on an incomplete config rather
# than partway through alignment
if use_spikein():
    spikein_genome = str(spikein_setting("SPIKEIN_GENOME", "")).strip()
    if not spikein_genome:
        raise WorkflowError(
            "SPIKEIN.USE_SPIKEIN is True but SPIKEIN.SPIKEIN_GENOME is empty. "
            "Set it to a bowtie2 index for the spike-in (Drosophila) genome.")
    if not glob.glob(spikein_genome + "*.bt2") and not glob.glob(spikein_genome + "*.bt2l"):
        raise WorkflowError(
            f"No bowtie2 index files found for SPIKEIN.SPIKEIN_GENOME prefix '{spikein_genome}'. "
            "Expected files like <prefix>.1.bt2. Note this is an index prefix, not a FASTA file.")
    spikein_group_by = str(spikein_setting("GROUP_BY", "mark")).strip()
    if spikein_group_by.lower() != "none" and spikein_group_by not in st.columns:
        raise WorkflowError(
            f"SPIKEIN.GROUP_BY is '{spikein_group_by}', which is not a column in samplesheet.tsv "
            f"(columns: {list(st.columns)}). Use a samplesheet column name or 'none'.")

localrules: frip_plot, fraglength_plot, spikein_plot

#singularity: "library://gartician/miniconda-mamba/4.12.0:sha256.7302640e37d37af02dd48c812ddf9c540a7dfdbfc6420468923943651f795591"
# singularity: "/home/groups/MaxsonLab/software/singularity-containers/4.12.0_sha256.7302640e37d37af02dd48c812ddf9c540a7dfdbfc6420468923943651f795591.sif"

rule all:
    input:
        expand("data/fastqc/{read}_fastqc.{ext}", read=reads, ext = ["html", "zip"]),
        expand("data/fastq_screen/{read}_screen.txt", read=reads),
        expand("data/counts/{mark}_counts.tsv", mark=marks_noigg),
        expand("data/counts/{mark}_consensus.bed", mark=marks_noigg),
        expand(["data/markd/{sample}.sorted.markd.bam",
                "data/markd/{sample}.sorted.markd.fraglen.tsv",
                "data/tracks/{sample}.bw",
                "data/preseq/lcextrap_{sample}.txt",
                ], sample=samps),
        expand(["data/callpeaks/{sample}_peaks.bed", 
        "data/dtools/fingerprint_{sample}.tsv",
        "data/plotEnrichment/frip_{sample}.tsv",
        ], sample=sample_noigg),

        expand("data/callpeaks/{sample}_peaks_noBlacklist.bed", sample=samps) if os.path.isfile(blacklist_file) else [],

        # spike-in normalization outputs (empty unless SPIKEIN.USE_SPIKEIN is True)
        expand("data/spikein/{sample}.spikein_counts.tsv", sample=samps) if use_spikein() else [],
        expand("data/downsample/{sample}.ds.bam", sample=samps) if use_downsampling() else [],
        ["data/spikein/norm_factors.tsv",
         "data/spikein/deseq2_size_factors.tsv",
         "data/spikein/spikein_summary.html"] if use_spikein() else [],

        "data/multiqc/multiqc_report.html",
        "data/multiqc/multiqc_data/multiqc_data.json",

        expand(["data/deseq2/{mark}/{mark}-rld-pca.pdf",
        "data/deseq2/{mark}/{mark}-vsd-pca.pdf",
        "data/deseq2/{mark}/{mark}-normcounts.csv",
        "data/deseq2/{mark}/{mark}-lognormcounts.csv",
        "data/deseq2/{mark}/{mark}-rld.pdf",
        "data/deseq2/{mark}/{mark}-vsd.pdf",
        "data/deseq2/{mark}/{mark}-vsd-dist.pdf",
        "data/deseq2/{mark}/{mark}-rld-dist.pdf",
        "data/deseq2/{mark}/{mark}-dds.rds",
        "data/homer/{mark}.done"], mark=marks_noigg),

        expand("data/diffbind/{mark}/{mark}_DBAobj.rds", mark=marks_noigg),
        expand("data/diffbind/{mark}/{mark}_pca.pdf", mark=marks_noigg),
        # quality control plots
        "data/markd/fraglen.html",
        "data/plotEnrichment/frip.html",
        expand("data/mergebw/{mark_condition}.bw", mark_condition=mark_conditions),
        expand("data/highConf/{mark_condition}.highConf.bed", mark_condition=mark_conditions),
        "data/custom_report/custom_report.html"



if config["TRIM_ADAPTERS"]:
    # trim adapters from reads before alignment
    rule fastp:
        input:
            r1 = "data/raw/{sample}_R1.fastq.gz",
            r2 = "data/raw/{sample}_R2.fastq.gz"
        output:
            r1 = temp("data/fastp/{sample}_R1.fastq.gz"),
            r2 = temp("data/fastp/{sample}_R2.fastq.gz")
        params:
            adapter_fasta_file = config["ADAPTER_FASTA"]
        conda: 
            "envs/fastp.yml"
        singularity:
            os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "fastp.sif")
        log:
            "data/logs/fastp/{sample}.fastp.json"
        threads: 4
        shell:
            "fastp -i {input.r1} -I {input.r2} -o {output.r1} -O {output.r2} --detect_adapter_for_pe --trim_poly_g --adapter_fasta {params.adapter_fasta_file} --thread {threads} -j {log} -h /dev/null"

# fastqc for each read 
rule fastqc:
    input:
        "data/fastp/{read}.fastq.gz" if config["TRIM_ADAPTERS"] else "data/raw/{read}.fastq.gz"
    output:
        html="data/fastqc/{read}_fastqc.html",
        zip="data/fastqc/{read}_fastqc.zip"
    conda:
        "envs/fastqc.yml"
    singularity:
        "docker://staphb/fastqc:0.11.9"
    log:
        "data/logs/fastqc_{read}.log"
    threads: 1
    shell:
        "fastqc -t {threads} --outdir data/fastqc {input} > {log} 2>&1"

# detect contaminants
rule fastq_screen:
    input:
        "data/fastp/{read}.fastq.gz" if config["TRIM_ADAPTERS"] else "data/raw/{read}.fastq.gz"
    output:
        "data/fastq_screen/{read}_screen.txt"
    conda:
        "envs/fastq_screen.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "fastq_screen.sif")
    log:
        "data/logs/fastq_screen_{read}.log"
    threads: 2
    shell:
        "fastq_screen --aligner bowtie2 --threads {threads} --outdir data/fastq_screen "
        "--conf {config[FASTQ_SCREEN]} --force {input} > {log} 2>&1"

# align samples to genome
rule bowtie2:
    input:
        r1 = "data/fastp/{sample}_R1.fastq.gz" if config["TRIM_ADAPTERS"] else "data/raw/{sample}_R1.fastq.gz",
        r2 = "data/fastp/{sample}_R2.fastq.gz" if config["TRIM_ADAPTERS"] else "data/raw/{sample}_R2.fastq.gz"
    output:
        "data/aligned/{sample}.bam"
    log:
        err="data/logs/bowtie2_{sample}.err"
    conda:
        "envs/align.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "align.sif")
    threads: 8
    shell:
        "bowtie2 --local --very-sensitive-local "
        "--no-unal --no-mixed --threads {threads} "
        "--no-discordant --phred33 "
        "-I 10 -X 700 -x {config[GENOME]} "
        "-1 {input.r1} -2 {input.r2} 2>{log.err} | samtools view -@ {threads} -Sbh - > {output}"

rule sort:
    input:
        "data/aligned/{sample}.bam"
    output: 
        temp("data/aligned/{sample}.sort.bam")
    conda:
        "envs/sambamba.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "sambamba.sif")
    threads: 4
    log:
        "data/logs/sambamba_sort_{sample}.log"
    shell:
        "sambamba sort --tmpdir=data/aligned -t {threads} -o {output} {input} > {log} 2>&1"

rule markdup:
    input:
        rules.sort.output
    output:
        "data/markd/{sample}.sorted.markd.bam"
    conda:
        "envs/sambamba.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "sambamba.sif")
    threads: 4
    log:
        "data/logs/sambamba_markdup_{sample}.log"
    shell:
        "sambamba markdup --tmpdir=data/markd -t {threads} {input} {output} > {log} 2>&1"

rule index:
    input:
        rules.markdup.output
    output:
        "data/markd/{sample}.sorted.markd.bam.bai"
    conda:
        "envs/sambamba.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "sambamba.sif")
    threads: 2
    log:
        "data/logs/samtools_index_{sample}.log"
    shell:
        "sambamba index -t {threads} {input} > {log} 2>&1"

### spike-in normalization ####################################################
# Steps 4-8 of the Active Motif CUT&Tag-IT Spike-In protocol: align to the
# spike-in genome, count uniquely aligning spike-in tags, derive a per-sample
# normalization factor from the sample with the fewest tags, and downsample
# each library by that factor. Downstream rules then read the downsampled BAMs.

if use_spikein():

    # step 4: map the same reads to the spike-in (Drosophila) genome.
    # Alignment settings match rule bowtie2 so that the two mapping rates are
    # comparable; only the index differs.
    rule bowtie2_spikein:
        input:
            r1 = "data/fastp/{sample}_R1.fastq.gz" if config["TRIM_ADAPTERS"] else "data/raw/{sample}_R1.fastq.gz",
            r2 = "data/fastp/{sample}_R2.fastq.gz" if config["TRIM_ADAPTERS"] else "data/raw/{sample}_R2.fastq.gz"
        output:
            temp("data/spikein_aligned/{sample}.bam")
        log:
            err = "data/logs/bowtie2_spikein_{sample}.err"
        params:
            index = spikein_setting("SPIKEIN_GENOME")
        conda:
            "envs/align.yml"
        singularity:
            os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "align.sif")
        threads: 8
        shell:
            "bowtie2 --local --very-sensitive-local "
            "--no-unal --no-mixed --threads {threads} "
            "--no-discordant --phred33 "
            "-I 10 -X 700 -x {params.index} "
            "-1 {input.r1} -2 {input.r2} 2>{log.err} | samtools view -@ {threads} -Sbh - > {output}"

    # step 5: count uniquely aligning spike-in tags. Counts are taken before
    # duplicate marking on the primary genome so that the spike-in measurement
    # is independent of the primary library's duplication rate; the script
    # reports a coordinate-collapsed count as well.
    rule spikein_count:
        input:
            spikein_bam = "data/spikein_aligned/{sample}.bam",
            primary_bam = "data/aligned/{sample}.bam"
        output:
            "data/spikein/{sample}.spikein_counts.tsv"
        params:
            mapq = spikein_setting("SPIKEIN_MAPQ", 30),
            exclude = "-x" if spikein_setting("EXCLUDE_CROSSMAPPED", True) else ""
        conda:
            "envs/align.yml"
        singularity:
            os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "align.sif")
        log:
            "data/logs/spikein_count_{sample}.log"
        threads: 4
        shell:
            "bash src/spikein_count.sh -s {wildcards.sample} -i {input.spikein_bam} "
            "-p {input.primary_bam} -o {output} -q {params.mapq} -t {threads} {params.exclude} "
            "> {log} 2>&1"

    # steps 6-7: normalization factor = (lowest spike-in count in the group) /
    # (this sample's spike-in count). The lowest sample gets a factor of 1.
    rule spikein_norm_factors:
        input:
            counts = get_spikein_counts,
            samplesheet = "samplesheet.tsv"
        output:
            "data/spikein/norm_factors.tsv"
        params:
            group_by = spikein_setting("GROUP_BY", "mark"),
            count_column = spikein_setting("COUNT_COLUMN", "spikein_fragments_unique"),
            min_fragments = spikein_setting("MIN_SPIKEIN_FRAGMENTS", 1000)
        conda:
            "envs/align.yml"
        singularity:
            # src/spikein_norm_factors.py is standard-library-only, so it runs in the
            # same image as the samtools rules rather than needing one of its own.
            os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "align.sif")
        log:
            "data/logs/spikein_norm_factors.log"
        shell:
            "python src/spikein_norm_factors.py --counts {input.counts} "
            "--samplesheet {input.samplesheet} --output {output} "
            "--group-by {params.group_by} --count-column {params.count_column} "
            "--min-spikein-fragments {params.min_fragments} > {log} 2>&1"

    # step 8: downsample each primary-genome library by its factor. Read pairs
    # are kept or dropped together, so the output stays properly paired.
    # step 8 of the protocol: only built when METHOD is 'downsample'.
    if spikein_method() == "downsample":
        rule spikein_downsample:
            input:
                bam = rules.markdup.output,
                bai = rules.index.output,
                factors = "data/spikein/norm_factors.tsv"
            output:
                bam = "data/downsample/{sample}.ds.bam",
                bai = "data/downsample/{sample}.ds.bam.bai"
            params:
                seed = spikein_setting("SEED", 42)
            conda:
                "envs/align.yml"
            singularity:
                os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "align.sif")
            log:
                "data/logs/spikein_downsample_{sample}.log"
            threads: 4
            shell:
                "bash src/spikein_downsample.sh -s {wildcards.sample} -i {input.bam} "
                "-f {input.factors} -o {output.bam} -d {params.seed} -t {threads} > {log} 2>&1"

        # DESeq2 size factors of 1: the counts have already been equalized by
        # downsampling, so DESeq2 must not estimate its own.

    rule spikein_deseq2_size_factors:
        input:
            "data/spikein/norm_factors.tsv"
        output:
            "data/spikein/deseq2_size_factors.tsv"
        container: None
        run:
            factors = pd.read_table(input[0])
            factors = factors[["sample", "norm_factor", "group"]].copy()
            if spikein_method() == "downsample":
                # counts come from already-downsampled BAMs, so they are
                # depth-equalized: fix the factors rather than estimate them
                factors["sizeFactor"] = 1.0
            else:
                # scale mode: counts are full depth. DESeq2 (and Diffbind)
                # DIVIDE counts by the size factor, while bamCoverage
                # MULTIPLIES coverage by --scaleFactor -- so the same
                # normalization is sizeFactor = 1/scale_factor. Using
                # scale_factor rather than norm_factor keeps the differential
                # analysis on the identical anchor as the tracks (group median).
                factors["scale_factor"] = pd.read_table(input[0])["scale_factor"]
                factors["sizeFactor"] = 1.0 / factors["scale_factor"]
            factors.to_csv(output[0], sep="\t", index=False)

    rule spikein_plot:
        input:
            "data/spikein/norm_factors.tsv"
        output:
            "data/spikein/spikein_summary.html"
        container: None
        run:
            factors = pd.read_table(input[0]).sort_values(["group", "sample"])
            fig = go.Figure()
            fig.add_trace(go.Bar(
                name="spike-in fragments", x=factors["sample"],
                y=factors["spikein_count"], marker_color="rgb(0, 39, 118)",
                yaxis="y", offsetgroup=1))
            fig.add_trace(go.Scatter(
                name="normalization factor", x=factors["sample"],
                y=factors["norm_factor"], mode="markers+lines",
                marker_color="rgb(255, 201, 57)", yaxis="y2"))
            fig.update_layout(
                title="Spike-in tag counts and normalization factors",
                xaxis=dict(title="Sample"),
                yaxis=dict(title="Uniquely aligning spike-in fragments"),
                yaxis2=dict(title="Normalization factor", overlaying="y",
                            side="right", range=[0, 1.05]),
                legend=dict(orientation="h", y=1.1))
            fig.write_html(str(output))


rule tracks:
    input:
        bam = get_analysis_bam_wc,
        bai = get_analysis_bai_wc,
        # scale mode reads the factor from this table at run time
        norm_factors = "data/spikein/norm_factors.tsv" if spikein_scale_mode() else []
    output:
        "data/tracks/{sample}.bw"
    params:
        normalization = get_tracks_normalization(),
        # scale mode: resolve the factor inside the shell command, because a
        # params function is evaluated before norm_factors.tsv exists.
        # A lambda gets the wildcards; a plain string would not be expanded.
        scalefactor = (lambda wildcards:
                       "$(bash src/spikein_scalefactor.sh {} data/spikein/norm_factors.tsv)".format(
                           wildcards.sample)) if spikein_scale_mode() else ""
    conda:
        "envs/dtools.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "dtools.sif")
    threads: 8
    shell:
        "bamCoverage -b {input.bam} -o {output} --binSize 10 --smoothLength 50 "
        "--normalizeUsing {params.normalization} {params.scalefactor} -p {threads} "

rule merge_bw:
    input:
        get_tracks_by_mark_condition
    output:
        "data/mergebw/{mark_condition}.bw"
    conda:
        "envs/mergebw.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "mergebw.sif")
    shell:
        "bash src/mergebw.sh -c {config[CSIZES]} -o {output} {input}"

rule fraglength:
    input:
        rules.markdup.output
    output:
        "data/markd/{sample}.sorted.markd.fraglen.tsv"
    conda:
        "envs/align.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "align.sif")
    shell:
        "src/fraglen-dist.sh {input} {output}"

rule fraglength_plot:
    input:
        expand("data/markd/{sample}.sorted.markd.fraglen.tsv", sample = samps)
    output:
        "data/markd/fraglen.html"
    container: None
    run:
        pd.options.plotting.backend = "plotly"
        dfs = []
        for i in input:
            cond_marker = [os.path.basename(i).split(".")[0]]
            temp_df = pd.read_csv(i, sep = "\t", index_col = 0, names = cond_marker)
            dfs.append(temp_df)
        df = pd.concat(dfs, axis = 1)
        fraglen = df.plot()
        fraglen.update_layout( 
            title='Fragment Length Distribution', 
            xaxis_title='Fragment Length (bp)', 
            yaxis_title='Counts', 
            legend_title_text='Samples')
        fraglen.write_html(str(output))

rule preseq:
    input:
       rules.markdup.output
    output:
        "data/preseq/estimates_{sample}.txt"
    resources:
        defect_mode = defect_mode
    conda:
        "envs/preseq.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "preseq.sif")
    log:
        "data/logs/preseq_{sample}.log"
    shell:
        "preseq c_curve -B {resources.defect_mode} -l 1000000000 -o {output} {input} > {log} 2>&1"

rule preseq_lcextrap:
    input:
        rules.markdup.output
    output:
        "data/preseq/lcextrap_{sample}.txt"
    resources:
        defect_mode = defect_mode
    conda:
        "envs/preseq.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "preseq.sif")
    log:
        "data/logs/preseq_{sample}.log"
    shell:
        "preseq lc_extrap -B {resources.defect_mode} -l 1000000000 -e 1000000000 -o {output} {input} > {log} 2>&1"

rule plotFinger:
    input:
        get_analysis_bam_bai_wc
    output:
        "data/dtools/fingerprint_{sample}.tsv"
    conda:
        "envs/dtools.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "dtools.sif")
    log:
        "data/logs/fingerprint_{sample}.log"
    shell:
        "plotFingerprint -b {input[0]} --smartLabels --outRawCounts {output} > {log} 2>&1"

rule callpeaks:
    input:
        get_callpeaks_spikein
    output:
        "data/callpeaks/{sample}_peaks.bed"
    conda: 
        "envs/gopeaks.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "gopeaks.sif")
    log:
        "data/callpeaks/{sample}_gopeaks.json"
    params:
        igg = get_spikein_igg,
        params = callpeaks_params
    shell:
        "gopeaks -b {input[0]} {params.igg} -o data/callpeaks/{wildcards.sample} {params.params} > {log} 2>&1"


if os.path.isfile(blacklist_file):
    rule remove_blacklist:
        input:
            "data/callpeaks/{sample}_peaks.bed"
        output:
            "data/callpeaks/{sample}_peaks_noBlacklist.bed"
        params:
            blacklist = blacklist_file
        conda:
            "envs/bedtools.yml"
        singularity:
            "docker://staphb/bedtools:2.30.0"
        threads: 1
        shell:
            "bedtools intersect -v -a {input} -b {params.blacklist} > {output}"

    # merge all peaks to get union peak with at least
    # two reps per condition per peak
    rule make_high_conf_peaks:
        input:
            get_peaks_by_mark_condition_blacklist
        output:
            "data/highConf/{mark_condition}.highConf.bed"
        conda:
            "envs/bedtools.yml"
        singularity:
            "docker://staphb/bedtools:2.30.0"
        shell:
            "cat {input} | sort -k1,1 -k2,2n | "
            "bedtools merge | "
            "bedtools intersect -a - -b {input} -c | "
            "awk -v OFS='\t' '$4>=2 {{print}}' > {output}"
else:
    # merge all peaks to get union peak with at least
    # two reps per condition per peak
    rule make_high_conf_peaks:
        input:
            get_peaks_by_mark_condition
        output:
            "data/highConf/{mark_condition}.highConf.bed"
        conda:
            "envs/bedtools.yml"
        singularity:
            "docker://staphb/bedtools:2.30.0"
        shell:
            "cat {input} | sort -k1,1 -k2,2n | "
            "bedtools merge | "
            "bedtools intersect -a - -b {input} -c | "
            "awk -v OFS='\t' '$4>=2 {{print}}' > {output}"


# get consensus
rule consensus:
    input:
        peaks = expand("data/callpeaks/{sample}_peaks_noBlacklist.bed", sample=sample_noigg) if os.path.isfile(blacklist_file) else expand("data/callpeaks/{sample}_peaks.bed", sample=sample_noigg),
        # counting happens over whichever BAM set the analysis is using
        bams = [get_analysis_bam(s) for s in samps],
        bais = [get_analysis_bai(s) for s in samps]
    output:
        consensus_counts = "data/counts/{mark}_counts.tsv",
        consensus_bed = "data/counts/{mark}_consensus.bed"
    params:
        blacklist_flag = "-b" if os.path.isfile(blacklist_file) else "",
        # must track get_analysis_bam(): only downsample MODE reads data/downsample.
        # Using use_spikein() here pointed multicov at a directory scale mode never
        # creates, so the glob matched nothing and the counts table came out empty.
        bam_dir = "data/downsample" if use_downsampling() else "data/markd",
        bam_suffix = ".ds.bam" if use_downsampling() else ".sorted.markd.bam"
    conda:
        "envs/bedtools.yml"
    singularity:
        "docker://staphb/bedtools:2.30.0"
    shell:
        "bash src/consensus_peaks.sh -m {wildcards.mark} -n {config[N_INTERSECTS]} -o {output.consensus_counts} "
        "-d {params.bam_dir} -e {params.bam_suffix} {params.blacklist_flag}"

rule frip:
    input:
        rules.callpeaks.output, get_analysis_bam_wc
    output:
        "data/plotEnrichment/frip_{sample}.png", "data/plotEnrichment/frip_{sample}.tsv"
    conda:
        "envs/dtools.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "dtools.sif")
    log:
        "data/logs/plotEnrichment_{sample}.log"
    shell:
        "bash src/skip_frip.sh {input[0]} {input[1]} {output[0]} {output[1]} {log}"

rule frip_plot:
    input:
        expand("data/plotEnrichment/frip_{sample}.tsv", sample = sample_noigg)
    output:
        "data/plotEnrichment/frip.html"
    container: None
    run:
        pd.options.plotting.backend = "plotly"
        dfs = []
        for i in sorted(input):
            cond_marker = "_".join(i.split("_")[1:3])
            temp_df = pd.read_csv(i, sep = "\t", usecols=["percent"]).rename(columns = {'percent': cond_marker})
            dfs.append(temp_df)
        frip_df = pd.concat(dfs, axis = 1)
        frip_df = frip_df.rename(index={0: 'inside'})
        frip_df.loc["outside"] = 100 - frip_df.loc['inside']
        fig = go.Figure(data=[
            go.Bar(name="inside_peaks", x=frip_df.columns, y=frip_df.loc['inside'], marker_color='rgb(255, 201, 57)'),
            go.Bar(name='outside_peaks', x=frip_df.columns, y=frip_df.loc['outside'], marker_color='rgb(0,39, 118)')
        ])
        fig.update_layout(barmode='stack', 
            title='Fraction of Reads in Peaks by Sample', 
            xaxis_tickfont_size=14,
            # plotly >= 5.0 removed the `titlefont` alias; the nested
            # title=dict(font=...) form works on both 4.x and 6.x
            yaxis=dict(title=dict(text='Fraction of reads in peaks',
                                  font=dict(size=16)),
                       tickfont=dict(size=14)),
            xaxis=dict(title=dict(text='Samples')))
        fig.write_html(str(output))

rule diffbind:
    input:
        consensus_peaks = "data/counts/{mark}_consensus.bed",
        metadata = "src/diffbind_config.csv",
        genes = config["GENES"],
        # present only in spike-in mode
        size_factors = get_deseq2_size_factors(),
        bams = [get_analysis_bam(s) for s in sample_noigg],
        bais = [get_analysis_bai(s) for s in sample_noigg]
    output:
        rds_file = "data/diffbind/{mark}/{mark}_DBAobj.rds"
    params:
        padj_cutoff = config["padj_cutoff"],
        outdir = "data/diffbind/{mark}",
        spikein_flag = "-s data/spikein/deseq2_size_factors.tsv" if use_spikein() else ""
    conda:
        "envs/diffbind.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "diffbind.sif")
    shell:
        "Rscript src/diffbind.R -m {input.metadata} -c {input.consensus_peaks} -g {input.genes} "
        "-p {params.padj_cutoff} -o {params.outdir} {params.spikein_flag}"
# normalize by entire sequencing depth, unless spike-in mode is on (then unit factors)

# note: additional plots are generated by script but not specified in rule output
rule diffbind_plots:
    input:
        rds_file = "data/diffbind/{mark}/{mark}_DBAobj.rds"
    output:
        # outdir = directory("data/diffbind/{mark}")
        pca_plot = "data/diffbind/{mark}/{mark}_pca.pdf"
    params:
        padj_cutoff = config["padj_cutoff"],
        outdir = "data/diffbind/{mark}"
    conda:
        "envs/diffbind.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "diffbind.sif")
    shell:
        "Rscript src/diffbind_plots.R -i {input.rds_file} -p {params.padj_cutoff} -o {params.outdir}"


rule deseq2:
    input:
        counts="data/counts/{mark}_counts.tsv",
        meta="src/deseq2_metadata.csv",
        genes=config["GENES"],
        # present only in spike-in mode; deseq2.R fixes size factors at 1 when
        # supplied, so the downsampled depths are not re-normalized away
        size_factors=get_deseq2_size_factors()
    output:
        pcaPlot="data/deseq2/{mark}/{mark}-rld-pca.pdf",
        pcaPlotVsd="data/deseq2/{mark}/{mark}-vsd-pca.pdf",
        normCounts="data/deseq2/{mark}/{mark}-normcounts.csv",
        lnormCounts="data/deseq2/{mark}/{mark}-lognormcounts.csv",
        sdMeanRld="data/deseq2/{mark}/{mark}-rld.pdf",
        sdMeanVsd="data/deseq2/{mark}/{mark}-vsd.pdf",
        sampleDistVsd="data/deseq2/{mark}/{mark}-vsd-dist.pdf",
        sampleDistRld="data/deseq2/{mark}/{mark}-rld-dist.pdf",
        rds="data/deseq2/{mark}/{mark}-dds.rds"
    params:
        mark=lambda wildcards: wildcards.mark,
        outdir = "data/deseq2/",
        numclusters = 4
    conda:
        "envs/deseq2.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "deseq2.sif")
    script:
        "src/deseq2.R"
# normalize by reads in peaks


if config["USE_SINGULARITY"]:
    rule homer:
        input:
            "data/deseq2/{mark}/{mark}-dds.rds"
        output:
            "data/homer/{mark}.done"
        singularity:
            os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "homer.sif")
        shell:
            "bash src/homer.sh -m {wildcards.mark} -s 0 -p 8 -g {config[FASTA]}"
else:
    rule homer:
        input:
            "data/deseq2/{mark}/{mark}-dds.rds"
        output:
            "data/homer/{mark}.done"
        conda:
            "envs/homer.yml"
        shell:
            "bash src/homer.sh -m {wildcards.mark} -s 1 -p 8 -g {config[FASTA]}"
# this rule submits HOMER runs to SLURM if -s = 1. A run is each unique contrast
# if running pipeline via containers, then don't allow homer script to spawn sbatch jobs because slurm can't be accessed inside container

rule multiqc:
    input:
        expand("data/fastqc/{read}_fastqc.zip", read=reads),
        expand("data/fastq_screen/{read}_screen.txt", read=reads),
        expand("data/plotEnrichment/frip_{sample}.tsv", sample=sample_noigg),
        expand("data/preseq/lcextrap_{sample}.txt", sample=samps)
    output:
        "data/multiqc/multiqc_report.html",
        "data/multiqc/multiqc_data/multiqc_data.json"
    conda:
        "envs/multiqc.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "multiqc.sif")
    log:
        "data/logs/multiqc.log"
    shell:
        # comment out the "export ..." line if not running pipeline through Singularity
        "export LC_ALL=C.UTF-8; export LANG=C.UTF-8; "
        "multiqc data/ -f -c src/multiqc_conf.yml -o data/multiqc --ignore data/homer > {log} 2>&1"

# export different locales for singularity workaround: https://click.palletsprojects.com/en/8.1.x/unicode-support/


rule custom_report:
    input:
        multiqc_json = "data/multiqc/multiqc_data/multiqc_data.json",
        high_conf_peaks = expand("data/highConf/{mark_condition}.highConf.bed", mark_condition=mark_conditions)
    output:
        "data/custom_report/custom_report.html"
    params:
        rmd = "src/custom_report.Rmd",
        output_dir = "data/custom_report",
        callpeaks_folder = "data/callpeaks",
        high_conf_peaks_folder = "data/highConf",
        blacklist = blacklist_file
    conda:
        "envs/knit_rmd.yml"
    singularity:
        os.path.join(config["SINGULARITY_IMAGE_FOLDER"], "knit_rmd.sif")
    shell:
        """
        Rscript -e 'rmarkdown::render(input=here::here("{params.rmd}"), output_dir=here::here("{params.output_dir}"), envir = new.env(), params=list(
        multiqc_json=here::here("{input.multiqc_json}"),
        callpeaks_folder=here::here("{params.callpeaks_folder}"),
        high_conf_peaks_folder=here::here("{params.high_conf_peaks_folder}"),
        blacklist_file=here::here("{params.blacklist}")
        ))'
        """
