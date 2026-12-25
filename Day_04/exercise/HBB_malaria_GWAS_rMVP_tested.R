# =============================================================================
#  Lecture 04 - A GWAS with the rMVP package
#  Guest Lecture Series - Bioinformatics, University of Sri Jayewardenepura
#
#  Question: which genetic variants are associated with severe malaria?
#
#  Data (SIMULATED for teaching, not real people):
#    HBB_malaria_GWAS.vcf        1,000 children x 5,045 SNPs
#    HBB_malaria_phenotype.txt   sample_id, sex, severe_malaria
#
#  Model: GLM (covariates: 3 PCs + sex)
#
#  Main outputs:
#    1. severe_malaria.GLM.BH.csv
#    2. severe_malaria.GLM.Manhattan.jpg
#    3. severe_malaria.GLM.QQ.jpg
#  (rMVP also writes intermediate mvp.* files to the same folder)
# =============================================================================


# ---- 0. Setup ---------------------------------------------------------------

# Folder with the data files. Run the script from the repository folder,
# or replace this with the full path, e.g. "C:/Users/you/bioinformatics/Day_04/excercise"
input_dir <-
  "Day_04/excercise"

# Turn it into a full path NOW, before setwd() below changes the working
# directory (otherwise the relative path would no longer point to the data)
input_dir <- normalizePath(input_dir, winslash = "/", mustWork = TRUE)

output_dir <- file.path(input_dir, "results_2")

dir.create(output_dir, showWarnings = FALSE, recursive = TRUE)

setwd(output_dir)

if (!requireNamespace("rMVP", quietly = TRUE)) {
  install.packages("rMVP")
}

library(rMVP)
library(bigmemory)


# ---- 1. Prepare input files -------------------------------------------------

# Unzip VCF if necessary

vcf_gz <- file.path(input_dir, "HBB_malaria_GWAS.vcf.gz")
vcf <- file.path(input_dir, "HBB_malaria_GWAS.vcf")

if (!file.exists(vcf)) {
  writeLines(readLines(vcf_gz), vcf)   # readLines() handles .gz directly
}

# Read sample information

info <- read.table(
  file.path(input_dir, "HBB_malaria_phenotype.txt"),
  header = TRUE,
  sep = "\t"
)

# Prepare phenotype file (ID + trait only)

phenotype_file <- file.path(output_dir, "rMVP_phenotype.txt")

write.table(
  info[, c("sample_id", "severe_malaria")],
  phenotype_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)


# ---- 2. Convert VCF into rMVP format ----------------------------------------

MVP.Data(
  fileVCF = vcf,
  filePhe = phenotype_file,
  fileKin = FALSE,
  filePC = TRUE,
  pcs.keep = 3,
  out = file.path(output_dir, "mvp")
)


# ---- 3. Load genotype, phenotype, map and PCs -------------------------------

genotype <-
  attach.big.matrix(file.path(output_dir, "mvp.geno.desc"))

phenotype <- read.table(file.path(output_dir, "mvp.phe"),
                        header = TRUE)

map <- read.table(file.path(output_dir, "mvp.geno.map"),
                  header = TRUE)

Covariates_PC <-
  bigmemory::as.matrix(attach.big.matrix(file.path(output_dir, "mvp.pc.desc")))

# Inspect inputs

dim(genotype)
head(phenotype)
head(map)
head(Covariates_PC)


# ---- 4. Add sex to covariates -----------------------------------------------

ind <- read.table(file.path(output_dir, "mvp.geno.ind"),
                  header = FALSE)[, 1]

sex <- ifelse(info$sex[match(ind, info$sample_id)] == "M", 1, 0)

# Stop if samples did not match, or if sex is not coded with "M"
stopifnot(!anyNA(sex), length(unique(sex)) == 2)

Covariates <- cbind(Covariates_PC, sex)


# ---- 5. Run GWAS using GLM only ---------------------------------------------

imMVP <- MVP(
  phe = phenotype,
  geno = genotype,
  map = map,
  CV.GLM = Covariates,
  method = "GLM",
  threshold = 0.05,
  file.output = FALSE
)


# ---- 6. Extract results and calculate BH-adjusted p-values ------------------

# glm.results is a MATRIX with one row per SNP: effect, SE, p-value

glm_res <- imMVP$glm.results

stopifnot(nrow(glm_res) == nrow(map))

# Extract p-values (last column). Use [ , ] because this is a matrix

p <- as.numeric(glm_res[, ncol(glm_res)])

# Combine SNP information and GWAS results in a data frame

res <- data.frame(
  map,
  Effect = as.numeric(glm_res[, 1]),
  SE     = as.numeric(glm_res[, 2]),
  P      = p,
  P_BH   = p.adjust(p, method = "BH"),   # Benjamini-Hochberg correction
  P_Bonferroni   = p.adjust(p, method = "bonferroni")
)

str(res)

# Number of tests

m <- sum(!is.na(p))

# Save results

write.csv(res,
          file.path(output_dir, "severe_malaria.GLM.BH.csv"),
          row.names = FALSE)

# Print significant SNP counts

cat("\nNumber of tests:", m, "\n")
cat("Bonferroni threshold:", signif(0.05 / m, 3), "\n")
cat("Bonferroni significant SNPs:", sum(p < 0.05 / m, na.rm = TRUE), "\n")
cat("FDR significant SNPs:", sum(res$P_BH < 0.05, na.rm = TRUE), "\n")
cat("Genome-wide significant SNPs (p < 5e-8):",
    sum(p < 5e-8, na.rm = TRUE),
    "\n\n")

# Display top five SNPs

print(head(res[order(res$P),], 5), row.names = FALSE)


# ---- 7. Manhattan plot ------------------------------------------------------

# Extract chromosome and position information from the map

chr <- as.character(map[[2]])
pos <- as.numeric(map[[3]])

# Order SNPs by chromosome and position

plot_data <- data.frame(CHROM = chr, POS = pos, P = p)

plot_data <- plot_data[order(match(plot_data$CHROM, unique(chr)),
                             plot_data$POS),]

# Calculate cumulative genomic positions

chromosomes <- unique(plot_data$CHROM)

plot_data$BP_cum <- NA_real_
offset <- 0

axis_center <- numeric(length(chromosomes))

for (i in seq_along(chromosomes)) {
  idx <- which(plot_data$CHROM == chromosomes[i])

  plot_data$BP_cum[idx] <- plot_data$POS[idx] + offset

  axis_center[i] <- mean(range(plot_data$BP_cum[idx]))

  offset <- max(plot_data$BP_cum[idx])
}

# Alternate colours between chromosomes

palette_cols <- c("#E6194B", "#F58231", "#E0A800", "#3CB44B",
                  "#00A6A6", "#4363D8", "#911EB4", "#F032E6")

chr_colours <- rep(palette_cols, length.out = length(chromosomes))

# Include the Bonferroni line in the y-axis range

log_p <- -log10(pmax(plot_data$P, .Machine$double.xmin))
y_max <- max(log_p,-log10(0.05 / m), na.rm = TRUE) * 1.05

jpeg(
  file.path(output_dir, "severe_malaria.GLM.Manhattan.jpg"),
  width = 1600,
  height = 900,
  res = 150
)

plot(
  plot_data$BP_cum,
  log_p,
  pch = 20,
  cex = 0.7,
  col = chr_colours[match(plot_data$CHROM, chromosomes)],
  ylim = c(0, y_max),
  xaxt = "n",
  xlab = "Chromosome",
  ylab = expression(-log[10](p)),
  main = "GWAS for Severe Malaria (GLM)"
)

axis(1, at = axis_center, labels = chromosomes)

abline(h = -log10(0.05 / m), col = "black", lty = 2, lwd = 2)

dev.off()


# ---- 8. QQ plot -------------------------------------------------------------

# Remove missing p-values; keep p = 0 (extremely significant) as a tiny number

valid_p <- pmax(p[!is.na(p)], .Machine$double.xmin)

observed <- -log10(sort(valid_p))
expected <- -log10(ppoints(length(valid_p)))

jpeg(
  file.path(output_dir, "severe_malaria.GLM.QQ.jpg"),
  width = 900,
  height = 900,
  res = 150
)

plot(
  expected,
  observed,
  pch = 20,
  cex = 0.7,
  col = "steelblue4",
  xlab = expression(Expected ~ -log[10](p)),
  ylab = expression(Observed ~ -log[10](p)),
  main = "QQ Plot: Severe Malaria (GLM)"
)

abline(
  a = 0,
  b = 1,
  col = "red",
  lty = 2,
  lwd = 2
)

dev.off()


# ---- 9. Output location -----------------------------------------------------

cat("\nGWAS completed successfully!\n")
cat("Main outputs saved in:\n", output_dir, "\n")

# =============================================================================
