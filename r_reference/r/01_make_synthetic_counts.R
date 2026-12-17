# #!/usr/bin/env Rscript
# 01_make_synthetic_counts.R
#
# Invents a small count matrix (700 genes x 400 cells) with known structure.
# Fast tests. The real matrix is large and is not in Git; this one is tiny.
# 
# NOTE:  these are simulated numbers, not biological data.
#
# RUN (from the repository root):
#   R_LIBS_USER=~/Library/R/arm64/4.5/sctransform-v2-reference \
#     Rscript r_reference/r/01_make_synthetic_counts.R
#
# WRITES: tests/data/synthetic_counts.h5 (stops if it already exists)

library(Matrix)   # sparse matrices

args = commandArgs(trailingOnly = TRUE)
output_file = if (length(args) >= 1) args[1] else "tests/data/synthetic_counts.h5"
if (file.exists(output_file)) stop("Already exists, will not overwrite: ", output_file)
# Create the output folder if it is missing.
dir.create(dirname(output_file), recursive = TRUE, showWarnings = FALSE)

# Fix the seed
set.seed(20261217)

n_genes = 700
n_cells = 400


# ---- 1. Sequencing depth of each cell ---------------------------------------
# Real cells differ a lot in total UMIs. A log-normal distribution imitates that:
# most cells are near 1, a few are much deeper.
cell_depth = exp(rnorm(n_cells, mean = 0, sd = 0.5))


# ---- 2. Average expression of each gene --------------------------------------
# Spread evenly on the log10 scale, from 0.003 to about 30 UMIs per cell.
gene_mean = 10^runif(n_genes, min = -2.5, max = 1.5)


# ---- 3. Gene groups with special behaviour ------------------------------------
poisson_genes  = 1:100     # no noise beyond depth; some will be flagged as Poisson
marker_genes   = 101:130   # 8x higher in one third of the cells: should be variable
silent_genes   = 131:140   # never detected: must be filtered out
# genes 141 to 700 are ordinary genes

is_marker_cell = seq_len(n_cells) <= n_cells / 3


# ---- 4. Expected count of every gene in every cell -----------------------------
# outer(a, b) makes a table with a[i] * b[j] in row i, column j.
expected <- outer(gene_mean, cell_depth)
expected[marker_genes, is_marker_cell] <- 8 * expected[marker_genes, is_marker_cell]
expected[silent_genes, ] <- 0


# ---- 5. Draw the counts -------------------------------------------------------
# theta controls extra variation: variance = mean + mean^2 / theta.
# Small theta = noisy gene. theta = Inf = Poisson (variance equals the mean).
theta <- 0.5 + 2 * sqrt(gene_mean)
theta[poisson_genes] <- Inf

# rnbinom() draws from the negative binomial distribution. Matrices are stored
# column by column, so rep(theta, n_cells) lines up one theta per row (gene).
counts <- matrix(
  rnbinom(n_genes * n_cells, mu = as.vector(expected), size = rep(theta, times = n_cells)),
  nrow = n_genes, ncol = n_cells
)
# Keep only the non-zero values in memory ("sparse" storage).
counts <- as(counts, "CsparseMatrix")


# ---- 6. Save in the same layout as a 10x file ----------------------------------
# The export script can then read both matrices with the same code.
gene_group <- rep("ordinary", n_genes)
gene_group[poisson_genes] <- "poisson"
gene_group[marker_genes]  <- "marker"
gene_group[silent_genes]  <- "silent"

rhdf5::h5createFile(output_file)
rhdf5::h5createGroup(output_file, "matrix")
rhdf5::h5createGroup(output_file, "matrix/features")
save_item <- function(value, name) rhdf5::h5write(value, output_file, name)
save_item(as.integer(counts@x), "matrix/data")      # the non-zero counts
save_item(counts@i,             "matrix/indices")   # the gene (row) of each count, from 0
save_item(counts@p,             "matrix/indptr")    # where each cell (column) starts
save_item(dim(counts),          "matrix/shape")     # 700, 400
save_item(sprintf("cell%03d", seq_len(n_cells)), "matrix/barcodes")
save_item(sprintf("gene%03d", seq_len(n_genes)), "matrix/features/id")
save_item(sprintf("gene%03d", seq_len(n_genes)), "matrix/features/name")
save_item(rep("Gene Expression", n_genes),       "matrix/features/feature_type")
save_item(gene_group,                            "matrix/features/simulated_group")
rhdf5::h5closeAll()

cat("Wrote", output_file, "\n")
cat("Cells:", n_cells, " genes:", n_genes, " non-zero values:", length(counts@x), "\n")
