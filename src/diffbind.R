#!/usr/bin/env Rscript

# This script runs Diffbind for a given input mark/protein of interest to normalize counts in peaks and perform differential analysis
# Adapted from diffbind.R script in MaxsonBraunLab atac_seq pipeline

# load libraries
library(DiffBind)
library(GenomicRanges)
library(plyranges)
library(dplyr)
library(readr)
library(stringr)
library(optparse)

# function to parse command line arguments
get_args <- function(){
	option_list <- list(
		make_option(c("-m", "--metadata_file"), action = "store", default = NA, type = "character", help = "Character string specifying path to a comma-delimited file (.csv) containing metadata required for Diffbind."),
		make_option(c("-c", "--consensus_peak_file"), action = "store", default = NA, type = "character", help = "Character string specifying path to a tab-delimited BED file containing consensus peaks to be used by Diffbind."),
		make_option(c("-g", "--refseq_file"), action = "store", default = NA, type = "character", help = "Character string specifying path to a BED file containing RefSeq gene coordinates. Used for annotating differential peaks."),
		make_option(c("-p", "--pval_cutoff"), action = "store", default = 0.05, type = "numeric", help = "Number specifying adjusted p-value threshold to be used by Diffbind [default %default]."),
		make_option(c("-o", "--outdir"), action = "store", default = NA, type = "character", help = "Character string specifying path to folder in which to store Diffbind output."),
		make_option(c("-s", "--size_factor_file"), action = "store", default = NA, type = "character", help = "Optional path to a spike-in size factor table. When supplied, Diffbind's own library-size normalization is disabled because the input BAMs have already been downsampled to spike-in-normalized depth.")
	)
	opt <- parse_args(OptionParser(option_list = option_list))
	return(opt)
}


# main driver function
diffbind_main <- function(){
	#-------- general setup --------
	# get command line arguments
	message(date())
	message("Getting command line arguments...")

	args <- get_args()
	metadata_df <- read.csv(file = args$metadata_file)
	consensus_peak_file <- args$consensus_peak_file
	refseq_file <- args$refseq_file
	pval_cutoff <- args$pval_cutoff
	diffbind_outdir <- args$outdir

	# spike-in mode is on when a size factor table was passed
	size_factor_file <- args$size_factor_file
	use_spikein <- !is.na(size_factor_file) && nzchar(size_factor_file)
	if (use_spikein) {
		if (!file.exists(size_factor_file)) {
			stop("Spike-in size factor file not found: ", size_factor_file)
		}
		message("Spike-in normalization enabled; Diffbind library-size normalization will be disabled.")
	}
	
	# if output directory doesn't exist, create it
	if (!dir.exists(diffbind_outdir)) {
		message("Creating output directory: ", diffbind_outdir)
		dir.create(diffbind_outdir, recursive = TRUE, mode = "774")	
	}

	# read in gene coordinates from refseq file
	refseq_granges <- 
		readr::read_tsv(
			file = refseq_file,
			col_names = c("seqnames", "start", "end", "name", "score", "strand")) |>
		GRanges()
	

	#-------- diffbind setup --------
	message(date())
	message("Subsetting metadata for mark/protein of interest...")

	# get mark from input consensus peak file name
	mark <- stringr::str_split(
		string = basename(consensus_peak_file),
		pattern = "_",
		simplify = TRUE)[,1]

	metadata_df_subset <- metadata_df |>
		dplyr::filter(Factor == mark)

	message(date())
	message("Creating GRanges object from consensus peaks...")
	consensus_peaks_granges <- 
		read.table(file = consensus_peak_file, col.names=c("seqnames", "start", "end")) |>
		dplyr::mutate(name = paste0("peak", dplyr::row_number())) |>
		GRanges()


	#-------- run diffbind --------
	message(date())
	message("Running Diffbind...")

	# create DBA object from metadata
	message(date())
	message("Creating DBA object and counting reads in regions...")
	dba_obj <- dba(sampleSheet = metadata_df_subset)

	# Cap Diffbind's worker pool to the SLURM allocation. dba.count() parallelizes
	# across samples with mclapply, and DiffBind sizes the pool from the NODE's core
	# count (parallel::detectCores()), not from cpus-per-task. Each worker holds a
	# full-depth BAM, so on a 4-cpu / 40G allocation it spawned ~20 readers over 22
	# libraries and was OOM-killed at 54.4 GB. This matters much more in
	# METHOD: scale, where the BAMs are full depth rather than downsampled.
	slurm_cpus <- suppressWarnings(as.integer(Sys.getenv("SLURM_CPUS_PER_TASK", "")))
	if (is.na(slurm_cpus) || slurm_cpus < 1) {
		slurm_cpus <- 1
	}
	dba_obj$config$cores <- slurm_cpus
	dba_obj$config$RunParallel <- slurm_cpus > 1
	options(mc.cores = slurm_cpus)
	message("Diffbind cores capped to ", slurm_cpus,
	        " (SLURM_CPUS_PER_TASK); each worker holds one BAM.")

	# count reads in regions
	dba_obj <- dba.count(
		dba_obj, 
		peaks = consensus_peaks_granges,
		bParallel = slurm_cpus > 1,
		summits = FALSE)

	# normalize
	message(date())
	message("Normalizing...")

	if (use_spikein) {
		# Spike-in mode: Diffbind must not re-normalize by library size, which
		# would rescale every sample to a common depth and erase the global
		# differences the spike-in measures. The factors supplied depend on how
		# the spike-in was applied upstream:
		#   downsample -- BAMs were already subsampled, so counts are already
		#                 depth-equalized: supply 1 for every sample (identity).
		#   scale      -- BAMs are full depth: supply 1/norm_factor, matching the
		#                 DESeq2 size factors, since Diffbind (like DESeq2)
		#                 divides counts by the factor.
		size_factors_df <- read.delim(size_factor_file, header = TRUE, stringsAsFactors = FALSE)
		if (!all(c("sample", "sizeFactor") %in% colnames(size_factors_df))) {
			stop("Spike-in size factor file must have 'sample' and 'sizeFactor' columns: ",
				 size_factor_file)
		}

		# One factor is required per sample in the COUNTED object, in the object's
		# own order. dba_obj$samples can carry more rows than the counted object
		# has samples, so both the count and the order come from dba.show().
		shown <- dba.show(dba_obj)
		num_samples <- nrow(shown)
		if (is.null(num_samples) || num_samples < 1) {
			stop("Could not determine the number of samples in the Diffbind object.")
		}
		obj_samples <- as.character(shown[["ID"]])
		if (is.null(obj_samples) || any(is.na(obj_samples))) {
			stop("Could not read sample IDs from the Diffbind object.")
		}

		missing_samples <- setdiff(obj_samples, size_factors_df$sample)
		if (length(missing_samples) > 0) {
			stop("No spike-in size factor for sample(s): ",
				 paste(missing_samples, collapse = ", "))
		}

		factors <- setNames(size_factors_df$sizeFactor, size_factors_df$sample)[obj_samples]
		if (any(!is.finite(factors)) || any(factors <= 0)) {
			stop("Spike-in size factors must all be finite and greater than zero.")
		}

		message("Spike-in mode: applying supplied normalization factors to ", num_samples,
				" samples (no library-size normalization): ",
				paste(round(as.numeric(factors), 4), collapse = ", "))
		dba_obj <- dba.normalize(
			dba_obj,
			normalize = as.numeric(factors)
		)

		# Confirm the factors actually took effect. DiffBind's normalization
		# interface has changed across major versions, so rather than assume the
		# call did what we intended, read the applied factors back and compare.
		applied <- dba.normalize(dba_obj, bRetrieve = TRUE)
		applied_factors <- applied$norm.factors

		if (is.null(applied_factors)) {
			stop("Could not retrieve normalization factors from Diffbind to confirm that ",
				 "spike-in mode disabled library-size normalization. Check the installed ",
				 "DiffBind version (this pipeline expects DiffBind >= 3.0).")
		}
		if (!isTRUE(all.equal(as.numeric(applied_factors), as.numeric(factors),
							  tolerance = 1e-6))) {
			stop("Diffbind normalization factors did not take effect. Expected: ",
				 paste(round(as.numeric(factors), 6), collapse = ", "),
				 " but got: ", paste(round(as.numeric(applied_factors), 6), collapse = ", "),
				 ". Diffbind would re-normalize the libraries and discard the spike-in scaling.")
		}
		message("Confirmed: Diffbind is using the supplied spike-in normalization factors.")
	} else {
		# normalize by full library size
		dba_obj <- dba.normalize(
			dba_obj, 
			normalize = DBA_NORM_LIB, 
			library = DBA_LIBSIZE_FULL
		)
	}
	# set up contrasts based on conditions for differential analysis
	message(date())
	message("Setting up contrasts...")
	dba_obj <- dba.contrast(
		dba_obj,
		minMembers = 2,
		categories = DBA_CONDITION
	)
	# run differential analysis
	# note that by default, diffbind removes consensus peaks that are in ENCODE blacklist regions prior to differential analysis
	# here we set ENCODE blacklist/greylist removal to false
	message(date())
	message("Running differential analysis...")
	dba_obj <- dba.analyze(
		dba_obj, 
		bParallel = slurm_cpus > 1,
		bBlacklist = FALSE,
		bGreylist = FALSE
	)


	#-------- export diffbind data --------
	message(date())
	message("Exporting Diffbind DBA object to RDS file...")
	rds_outfile <- file.path(diffbind_outdir, paste0(mark, "_DBAobj.rds"))
	saveRDS(object = dba_obj, file = rds_outfile)
	message("DBA object saved to: ", rds_outfile)

	message(date())
	message("Exporting normalized counts table...")
	normcounts_df <- dba.peakset(dba_obj, bRetrieve = TRUE, DataType = DBA_DATA_FRAME)

	normcounts_outfile <- file.path(diffbind_outdir, paste0(mark, "_normcounts.csv"))
	write.csv(x = normcounts_df, file = normcounts_outfile, row.names = FALSE)
	message("Normalized counts saved to: ", normcounts_outfile)

	
	# loop through all contrasts and export differential analysis results and plots
	dba_meta <- dba.show(dba_obj, bContrasts = TRUE)

	for (i in 1:nrow(dba_meta)) {
		de_counts <- dba_meta[i, "DB.DESeq2"]
		group1 <- dba_meta[i, "Group"]
		group2 <- dba_meta[i, "Group2"]
		contrast <- paste0(group1, "-vs-", group2)

		# create output directory for contrast
		diffbind_contrast_outdir <- file.path(diffbind_outdir, contrast)

		if (!dir.exists(diffbind_contrast_outdir)) {
			message(date())
			message("Creating output directory: ", diffbind_contrast_outdir)
			dir.create(diffbind_contrast_outdir, recursive = TRUE, mode = "774")	
		}

		#------- generate output tables -------
		message(date())
		message("Exporting differential analysis results for contrast: ", contrast)

		# if de_counts is null, need to put in separate if() statement to check for null
		# combining the first if/else-if statements will fail if de_counts is null
		if (is.null(de_counts) | length(de_counts) == 0) {
			message("WARNING: ", contrast, " did not have any significant differential peaks.")
			next
		} else if (is.na(de_counts) | de_counts == 0) {
			message("WARNING: ", contrast, " did not have any significant differential peaks.")
			next
		} else {
			# use FDR for significance cutoff (bUsePval = FALSE)
			dba_intervals <- dba.report(dba_obj, contrast = i, th = pval_cutoff, bUsePval = FALSE) |>
				as.data.frame() |>
				GRanges() |>
				join_nearest(y = refseq_granges, suffix = c(".peak", ".gene"), distance = TRUE) |>
        		as.data.frame()

			# rename Conc_ prefix in columns to "log2MeanReads"
			colnames(dba_intervals) <- stringr::str_replace(
				string = colnames(dba_intervals), 
				pattern = "Conc", 
				replacement = "log2MeanReads")

			upregulated_intervals <- dba_intervals |> 
				dplyr::filter(Fold > 0)
			downregulated_intervals <- dba_intervals |> 
				dplyr::filter(Fold < 0)

			# define output files
			all_sig <- file.path(diffbind_contrast_outdir, paste0(contrast, "-all_sig.txt"))
			up_output <- file.path(diffbind_contrast_outdir, paste0(contrast, "-up-", pval_cutoff, ".txt"))
			dn_output <- file.path(diffbind_contrast_outdir, paste0(contrast, "-dn-", pval_cutoff, ".txt"))
			up_bed <- file.path(diffbind_contrast_outdir, paste0(contrast, "-up-", pval_cutoff, ".bed"))
			dn_bed <- file.path(diffbind_contrast_outdir, paste0(contrast, "-dn-", pval_cutoff, ".bed"))

			write.table(
				x = dba_intervals, 
				file = all_sig, 
				sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
			
			write.table(
				x = upregulated_intervals, 
				file = up_output, 
				sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
			
			write.table(
				x = downregulated_intervals, 
				file = dn_output, 
				sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
			
			upregulated_intervals |> 
				dplyr::select(seqnames, start, end) |> 
				write.table(file = up_bed, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
			
			downregulated_intervals |> 
				dplyr::select(seqnames, start, end) |> 
				write.table(file = dn_bed, sep = "\t", row.names = FALSE, col.names = FALSE, quote = FALSE)
		}
	}
}


# run main function
diffbind_main()
