# 02_export_reference.R
#
# Runs the original R SCTransform v2 and saves every intermediate result.
# The Python port will be compared with these files, step by step.
#
# RUN (from the repository root), once per dataset:
#   R_LIBS_USER=~/Library/R/arm64/4.5/sctransform-v2-reference \
#     Rscript r_reference/r/02_export_reference.R synthetic
#   ... and the same with   e18_mouse_brain
#
# WRITES: tests/reference/<dataset>/<run>/ (stops if it already exists)
#
# A plain-language guide to this script is in r_reference/r/README.md.
# Formulas are in docs/methodology.md; "section" numbers below refer to it.

suppressPackageStartupMessages({
  library(Matrix)   # sparse matrices
  library(Seurat)   # SCTransform()
})


# =============================================================================
# PART A. Settings
# =============================================================================

# The input matrix of each dataset.
input_files <- list(
  synthetic       = "tests/data/synthetic_counts.h5",
  e18_mouse_brain = "tests/data/filtered_mouse_matrix.h5"
)

# The runs for each dataset.
# ncells      at most this many cells are used to estimate parameters
# n_genes     at most this many genes are used to estimate parameters
# n_variable  number of highly variable genes to keep
# "default" uses SCTransform's own default values. "sampled" uses smaller ones, so
# that the random choice of cells (and of genes, in the synthetic data) happens.
run_settings <- list(
  synthetic = list(
    default = list(ncells = 5000, n_genes = 2000, n_variable = 3000),
    sampled = list(ncells = 250,  n_genes = 300,  n_variable = 100)
  ),
  e18_mouse_brain = list(
    default = list(ncells = 5000, n_genes = 2000, n_variable = 3000),
    sampled = list(ncells = 2000, n_genes = 2000, n_variable = 3000)
  )
)

seed       <- 1448145   # SCTransform's default seed
block_size <- 500       # sctransform estimates genes in blocks of 500
min_cells  <- 5         # a gene must be detected in at least 5 cells

# The exact versions that define "the reference".
expected_versions <- c(Seurat = "6.0.1", SeuratObject = "5.4.0",
                       sctransform = "0.4.3", glmGamPoi = "1.22.0")


# =============================================================================
# PART B. Small helper functions
# =============================================================================

# Stop with a clear message if something we rely on is not true.
check <- function(is_true, message) {
  if (!isTRUE(is_true)) stop("CHECK FAILED: ", message, call. = FALSE)
  cat("  ok:", message, "\n")
}

# Read the RNA counts from a 10x .h5 file. Result: genes in rows, cells in columns.
read_counts <- function(file) {
  h5 <- rhdf5::h5read(file, "matrix", bit64conversion = "double")
  counts <- sparseMatrix(
    i = as.integer(h5$indices),     # gene of each non-zero count, starting at 0
    p = as.integer(h5$indptr),      # where each cell starts
    x = as.numeric(h5$data),        # the count itself
    dims = as.integer(h5$shape),
    index1 = FALSE                  # "row numbers start at 0"
  )
  rownames(counts) <- as.vector(h5$features$id)
  colnames(counts) <- as.vector(h5$barcodes)
  # The E18 file also holds ATAC peaks; keep only genes.
  is_gene <- as.vector(h5$features$feature_type) == "Gene Expression"
  list(counts = counts[is_gene, ],
       symbol = as.vector(h5$features$name)[is_gene])
}

# Save a table as compressed CSV. R normally writes 15 digits; 17 are needed so
# that Python reads back exactly the same number.
write_table <- function(table, file) {
  for (column in names(table)) {
    if (is.double(table[[column]])) {
      table[[column]] <- formatC(table[[column]], digits = 17, format = "g", width = 1)
    }
  }
  connection <- gzfile(file, "w")
  write.csv(table, connection, row.names = FALSE, quote = FALSE)
  close(connection)
}

# Save the two result matrices in one HDF5 file.
write_matrices <- function(corrected, scaled, file) {
  rhdf5::h5createFile(file)
  save_item <- function(value, name) suppressMessages(rhdf5::h5write(value, file, name))

  rhdf5::h5createGroup(file, "corrected_counts")          # sparse, all modelled genes
  save_item(corrected@x,         "corrected_counts/data")
  save_item(corrected@i,         "corrected_counts/indices")
  save_item(corrected@p,         "corrected_counts/indptr")
  save_item(dim(corrected),      "corrected_counts/shape")
  save_item(rownames(corrected), "corrected_counts/genes")
  save_item(colnames(corrected), "corrected_counts/cells")

  rhdf5::h5createGroup(file, "scale_data")                # dense, variable genes only
  save_item(scaled,              "scale_data/values")
  save_item(rownames(scaled),    "scale_data/genes")
  save_item(colnames(scaled),    "scale_data/cells")
  rhdf5::h5closeAll()
}


# =============================================================================
# PART C. One complete run
# =============================================================================

export_run <- function(counts, symbol, settings, output_dir) {
  if (dir.exists(output_dir)) stop("Already exists, will not overwrite: ", output_dir)
  n_cells <- ncol(counts)

  # ---- C1. Run SCTransform the way a user would --------------------------------
  object <- CreateSeuratObject(counts)
  object <- SCTransform(
    object,
    vst.flavor          = "v2",
    ncells              = settings$ncells,
    n_genes             = settings$n_genes,
    variable.features.n = settings$n_variable,
    seed.use            = seed,
    verbose             = FALSE
  )
  sct         <- object[["SCT"]]              # the new assay with the results
  model       <- sct@SCTModel.list[[1]]       # the fitted model
  gene_table  <- model@feature.attributes     # one row per gene
  cell_table  <- model@cell.attributes        # one row per cell
  min_variance <- model@arguments$min_variance

  check(model@arguments$method == "glmGamPoi_offset", "SCTransform used glmGamPoi")

  # ---- C2. Run the inner function vst() directly --------------------------------
  # SCTransform() calls vst() to fit the model but does not keep everything, for
  # example the order of the genes and the outliers. Same seed = same result.
  set.seed(seed)
  fit <- sctransform::vst(
    counts,
    vst.flavor       = "v2",
    n_cells          = min(settings$ncells, n_cells),
    n_genes          = settings$n_genes,
    residual_type    = "none",
    return_cell_attr = TRUE,
    verbosity        = 0
  )
  step1_genes <- rownames(fit$model_pars)     # genes used for estimation, in order
  step1_cells <- fit$cells_step1              # cells used for estimation, in order

  check(identical(unname(fit$model_pars_fit[, "theta"]), gene_table$theta) &&
        identical(unname(fit$model_pars_fit[, "(Intercept)"]), gene_table$`(Intercept)`),
        "vst() and SCTransform() give the same final parameters")

  # ---- C3. Simple statistics per gene (sections 2, 3 and 7) -----------------------
  modelled_genes  <- rownames(gene_table)
  modelled_counts <- counts[modelled_genes, ]
  gene_mean     <- rowMeans(modelled_counts)
  gene_variance <- gene_table$variance
  names(gene_variance) <- modelled_genes
  log10_gmean   <- log10(gene_table$gmean)    # gmean = geometric mean
  names(log10_gmean) <- modelled_genes
  is_poisson    <- gene_variance <= gene_mean | gene_mean < 0.001

  check(identical(modelled_genes, rownames(counts)[rowSums(counts > 0) >= min_cells]),
        "modelled genes are those detected in at least 5 cells")
  check(all(is.infinite(gene_table$theta[is_poisson])),
        "every Poisson gene has theta = Inf")

  # ---- C4. Repeat the random choice of cells and genes (section 4) -----------------
  # Python will not imitate R's random numbers; it will read the chosen cells and
  # genes. Repeating the draw proves that the saved probabilities are the right ones.
  set.seed(seed)
  if (settings$ncells < n_cells) {
    drawn_cells <- sample(colnames(counts), size = settings$ncells)
  } else {
    drawn_cells <- colnames(counts)           # enough room: use all cells
  }
  detected_in_drawn <- rowSums(modelled_counts[, drawn_cells] > 0) >= min_cells
  eligible_genes <- modelled_genes[detected_in_drawn & gene_variance > gene_mean]

  # Genes in crowded expression ranges get a lower weight, so that rare and
  # abundant genes are represented too.
  curve   <- density(log10_gmean[eligible_genes], bw = "nrd", adjust = 1)
  crowded <- approx(curve$x, curve$y, xout = log10_gmean[eligible_genes])$y
  weight  <- 1 / (crowded + .Machine$double.eps)
  if (settings$n_genes < length(eligible_genes)) {
    drawn_genes <- sample(eligible_genes, size = settings$n_genes, prob = weight)
  } else {
    drawn_genes <- eligible_genes             # enough room: use all eligible genes
  }
  check(identical(drawn_cells, step1_cells), "repeating the draw gives the same cells")
  check(identical(drawn_genes, step1_genes), "repeating the draw gives the same genes")

  # ---- C5. Repeat the glmGamPoi fit to keep its raw results (section 5.1) -----------
  # sctransform replaces some estimates with Inf and drops the dispersion trend.
  # The call below is the same one that sctransform makes, block by block.
  block <- ceiling(seq_along(step1_genes) / block_size)
  step1_depth <- log(10^cell_table[step1_cells, "log_umi"])   # natural log of depth
  raw_fits <- lapply(split(step1_genes, block), function(genes_in_block) {
    block_counts <- as.matrix(counts[genes_in_block, step1_cells])
    glm <- glmGamPoi::glm_gp(
      data         = block_counts,
      design       = ~ 1,              # estimate only an intercept ...
      offset       = step1_depth,      # ... with depth as a fixed, known effect
      size_factors = FALSE             # no extra normalisation
    )
    # glmGamPoi works in rounds: rough dispersion -> first intercept -> dispersion
    # -> trend -> final intercept. It returns only the end, so we redo the first
    # two rounds. They show where a difference with Python begins.
    # (":::" reaches a function that a package keeps for internal use.)
    start_dispersion <- glmGamPoi:::estimate_dispersions_roughly(
      block_counts, model_matrix = glm$model_matrix, offset_matrix = glm$Offset
    )
    first_round <- glmGamPoi::glm_gp(
      data = block_counts, design = ~ 1, offset = step1_depth, size_factors = FALSE,
      overdispersion = start_dispersion, overdispersion_shrinkage = FALSE
    )
    dispersion_fit <- glmGamPoi::overdispersion_mle(
      block_counts, mean = first_round$Mu, model_matrix = first_round$model_matrix
    )
    check(identical(unname(dispersion_fit$estimate), unname(glm$overdispersions)),
          "repeating glmGamPoi's first rounds gives the same dispersions")
    data.frame(
      start_dispersion  = unname(start_dispersion),
      first_intercept   = unname(first_round$Beta[, "Intercept"]),
      optimiser_message = gsub(",", ";", unlist(dispersion_fit$message)),
      theta_raw        = 1 / glm$overdispersions,
      dispersion_trend = glm$overdispersion_shrinkage_list$dispersion_trend,
      intercept        = unname(glm$Beta[, "Intercept"])
    )
  })
  raw_fit <- do.call(rbind, raw_fits)         # stack the blocks into one table

  theta_after <- unname(fit$model_pars[, "theta"])
  kept <- is.finite(theta_after)
  check(identical(raw_fit$intercept, unname(fit$model_pars[, "(Intercept)"])),
        "repeated glmGamPoi intercepts are the same")
  check(identical(pmax(raw_fit$theta_raw, 1e-7)[kept], theta_after[kept]),
        "repeated glmGamPoi thetas are the same (where not replaced by Inf)")

  # sctransform means to set theta to Inf when the glmGamPoi estimate is more than
  # 1000 times larger than a rough estimate. Because of a bug it skips the gene when
  # exactly ONE gene meets the rule (docs/open_questions.md, Q8). We record such a
  # gene and change nothing: the reference is what R really does.
  step1_mean     <- unname(gene_mean[step1_genes])
  step1_variance <- unname(gene_variance[step1_genes])
  rough_theta    <- step1_mean^2 / (step1_variance - step1_mean)
  rule_applies   <- rough_theta / pmax(raw_fit$theta_raw, 1e-7) < 1e-3
  missed_by_rule <- rule_applies & is.finite(theta_after)
  check(identical(rule_applies & !missed_by_rule, is.infinite(theta_after)),
        "theta is Inf only where the 1000-times rule applies")
  check(sum(missed_by_rule) == as.integer(sum(rule_applies) == 1),
        "a gene is missed only when exactly one gene meets the rule")
  cat("  genes missed by the 1000-times rule (known bug):", sum(missed_by_rule), "\n")

  # ---- C6. Values used for smoothing (section 6) ------------------------------------
  step1_x     <- log10_gmean[step1_genes]
  is_outlier  <- unname(fit$model_pars_outliers)
  is_smoothed <- !is_outlier & !is_poisson[step1_genes]   # genes that define the curve

  single_values <- data.frame(
    name = c("bandwidth_for_outliers", "bandwidth_for_smoothing",
             "mean_depth_of_modelled_genes", "median_depth", "min_variance",
             "clip_for_statistics", "clip_for_scale_data"),
    value = c(bw.SJ(step1_x),
              3 * bw.SJ(step1_x[is_smoothed]),
              mean(colSums(modelled_counts)),
              10^median(cell_table$log_umi),
              min_variance,
              model@clips$vst[2],
              model@clips$sct[2])
  )
  check(min_variance == (median(modelled_counts@x) / 5)^2,
        "variance floor is (median non-zero count / 5) squared")

  # ---- C7. Collect everything in tables ------------------------------------------------
  variable_genes <- VariableFeatures(object)  # best first

  genes <- data.frame(
    gene              = modelled_genes,
    symbol            = symbol[match(modelled_genes, rownames(counts))],
    mean              = unname(gene_mean),
    variance          = unname(gene_variance),
    log10_gmean       = unname(log10_gmean),
    is_poisson        = unname(is_poisson),
    theta             = gene_table$theta,
    intercept         = gene_table$`(Intercept)`,
    residual_mean     = gene_table$residual_mean,
    residual_variance = gene_table$residual_variance,
    variable_rank     = match(modelled_genes, variable_genes)   # NA = not variable
  )
  cells <- data.frame(
    cell        = rownames(cell_table),
    umi         = cell_table$umi,
    log10_umi   = cell_table$log_umi,
    step1_order = match(rownames(cell_table), step1_cells)      # NA = not used
  )
  step1 <- data.frame(
    gene             = step1_genes,
    block            = block,
    log10_gmean      = unname(step1_x),
    start_dispersion = raw_fit$start_dispersion,
    first_intercept  = raw_fit$first_intercept,
    theta_raw        = raw_fit$theta_raw,
    dispersion_trend = raw_fit$dispersion_trend,
    theta            = theta_after,
    missed_by_rule   = missed_by_rule,
    intercept        = raw_fit$intercept,
    is_outlier       = is_outlier,
    is_smoothed      = unname(is_smoothed),
    optimiser_message = raw_fit$optimiser_message
  )
  eligible <- data.frame(gene = eligible_genes, sampling_weight = unname(weight))

  corrected <- GetAssayData(sct, layer = "counts")
  scaled    <- GetAssayData(sct, layer = "scale.data")
  check(identical(GetAssayData(sct, layer = "data")@x, log1p(corrected@x)),
        "the 'data' layer is log(1 + corrected counts), so it is not saved")
  check(!anyNA(genes[, names(genes) != "variable_rank"]) && !anyNA(scaled),
        "no missing values in the results")

  # ---- C8. Save ------------------------------------------------------------------------
  dir.create(output_dir, recursive = TRUE)
  write_table(genes,         file.path(output_dir, "genes.csv.gz"))
  write_table(cells,         file.path(output_dir, "cells.csv.gz"))
  write_table(step1,         file.path(output_dir, "step1_genes.csv.gz"))
  write_table(eligible,      file.path(output_dir, "eligible_genes.csv.gz"))
  write_table(single_values, file.path(output_dir, "single_values.csv.gz"))
  write_matrices(corrected, scaled, file.path(output_dir, "matrices.h5"))

  cat("  genes modelled:", nrow(genes), " Poisson:", sum(is_poisson),
      " used for estimation:", nrow(step1), " outliers:", sum(is_outlier),
      " cells used:", length(step1_cells), "\n")
}


# =============================================================================
# PART D. Run it
# =============================================================================

args    <- commandArgs(trailingOnly = TRUE)
dataset <- if (length(args) >= 1) args[1] else ""
if (!dataset %in% names(input_files)) {
  stop("Give a dataset name: ", paste(names(input_files), collapse = " or "))
}
# Optional second argument: another output folder, used to test the script.
output_root <- if (length(args) >= 2) args[2] else "tests/reference"

cat("Checking versions\n")
check(getRversion() == "4.5.3", "R 4.5.3")
for (package in names(expected_versions)) {
  check(packageVersion(package) == expected_versions[[package]],
        paste(package, expected_versions[[package]]))
}
check(future::nbrOfWorkers() == 1, "one worker (more would change the intercepts)")

# Stop now, before any work, if this dataset was already exported.
if (dir.exists(file.path(output_root, dataset))) {
  stop("Already exists, will not overwrite: ", file.path(output_root, dataset))
}

input_file <- input_files[[dataset]]
input      <- read_counts(input_file)
cat("\nRead", input_file, ":", nrow(input$counts), "genes x", ncol(input$counts), "cells\n")
check(all(input$counts@x == round(input$counts@x)) && all(input$counts@x > 0),
      "counts are whole numbers and no zeros are stored")
check(!anyDuplicated(rownames(input$counts)), "gene identifiers are unique")

for (run in names(run_settings[[dataset]])) {
  settings <- run_settings[[dataset]][[run]]
  cat("\nRun:", dataset, "/", run, "\n")
  export_run(input$counts, input$symbol, settings, file.path(output_root, dataset, run))
}

# ---- Record how these files were made ------------------------------------------
dataset_dir <- file.path(output_root, dataset)

runs <- do.call(rbind, lapply(names(run_settings[[dataset]]), function(run) {
  data.frame(run = run, run_settings[[dataset]][[run]],
             seed = seed, block_size = block_size, min_cells = min_cells)
}))
write.csv(runs, file.path(dataset_dir, "runs.csv"), row.names = FALSE, quote = FALSE)

# A checksum is a fingerprint of a file: if one byte changes, it changes.
files <- c(input_file, "r_reference/r/02_export_reference.R",
           list.files(dataset_dir, pattern = "[.](gz|h5)$", recursive = TRUE, full.names = TRUE))
checksums <- data.frame(file = sub(paste0(dataset_dir, "/"), "", files, fixed = TRUE),
                        sha256 = unname(tools::sha256sum(files)))
write.csv(checksums, file.path(dataset_dir, "checksums.csv"), row.names = FALSE, quote = FALSE)

session <- capture.output(print(sessionInfo()))
session <- gsub(path.expand("~"), "~", session, fixed = TRUE)   # hide private paths
writeLines(session, file.path(dataset_dir, "session_info.txt"))

cat("\nDone:", dataset_dir, "\n")
