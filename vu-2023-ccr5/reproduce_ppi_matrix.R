#!/usr/bin/env Rscript
# Directly verifies the CellChat v1.1.3 projectData (R/utilities.R#L624) human
# PPI adjacency & exact diffusion identities (CCR1 = 0.5 * CCL5, CCR3 = 2/7 * CCL5
# -> ratio = 7/4 = 1.750000 when CCR1, CCR3, CCL11 inputs are zero, restart weight
# 0.5, row-normalized adjacency) from CellChat's pinned GitHub commit.

suppressPackageStartupMessages(library(Matrix))

dir.create("data", showWarnings = FALSE, recursive = TRUE)
ppi_file <- "data/PPI.human.rda"
if (!file.exists(ppi_file)) {
  url <- "https://raw.githubusercontent.com/sqjin/CellChat/fea1c8ecdea0f393d32513cd00b866f8b4457839/data/PPI.human.rda"
  cat("Downloading CellChat v1.1.3 PPI.human.rda from GitHub...\n")
  download.file(url, ppi_file, mode = "wb", quiet = TRUE)
}

load(ppi_file)
G <- PPI.human
stopifnot(identical(rownames(G), colnames(G)), all(G@x == 1), isSymmetric(G))

neighbors <- function(g) sort(colnames(G)[G[g, ] != 0])
cat("PPI neighbors:\n")
for (g in c("CCR1", "CCR3", "CCR5", "CCL11")) {
  cat(" ", g, "->", paste(neighbors(g), collapse = ", "), "\n")
}
stopifnot(
  identical(neighbors("CCR1"), "CCL5"),
  identical(neighbors("CCR3"), c("CCL11", "CCL5")),
  identical(neighbors("CCL11"), "CCR3"),
  identical(neighbors("CCR5"), c("CCL3", "CCL4", "CCL5", "CXCR4"))
)

# Exact random-walk-with-restart smoothing matrix B = 0.5 * (I - 0.5 * A)^(-1)
f <- c("CCR1", "CCR3", "CCR5", "CCL3", "CCL4", "CCL5")
A <- G / rowSums(G)
I <- Diagonal(nrow(G))
E <- 0.5 * I[, match(f, rownames(G))]
B <- as.matrix(t(solve(t(I - 0.5 * A), E)))
colnames(B) <- rownames(G)
rownames(B) <- f

delta <- function(g) as.numeric(colnames(B) == g)
stopifnot(max(abs(B["CCR1", ] - 0.5 * delta("CCR1") - 0.5 * B["CCL5", ])) < 1e-12)
stopifnot(max(abs(B["CCR3", ] - (4 * delta("CCR3") + delta("CCL11") + 2 * B["CCL5", ]) / 7)) < 1e-12)

ratio_ccl5 <- B["CCR1", "CCL5"] / B["CCR3", "CCL5"]
cat(sprintf("Exact diffusion matrix ratio B[CCR1, CCL5] / B[CCR3, CCL5] = %.10f (7/4 = %.10f)\n",
            ratio_ccl5, 7 / 4))
stopifnot(abs(ratio_ccl5 - 1.75) < 1e-12)
cat("Verified exact 7/4 = 1.750000 identity directly on CellChat v1.1.3 PPI.human.rda.\n")
