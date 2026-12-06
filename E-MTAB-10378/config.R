# Run scripts from the E-MTAB-10378 directory.
samples <- c("Control1", "Control2", "Treatment1", "Treatment2")
prefixes <- c("C1", "C2", "T1", "T2")
conditions <- c("Control", "Control", "Treatment", "Treatment")
# Edit these paths to match the local data layout.
matrix_paths <- setNames(file.path("data", paste0(samples, "_filtered_feature_bc_matrix")), samples)
bam_paths <- setNames(file.path("data", samples, "outs", "possorted_genome_bam.bam"), samples)
tss_paths <- setNames(file.path("data", "scafe", paste0(samples, ".tssCluster.tmp_merged.bed.gz")), samples)
anno_path <- "reference/genes.gtf.gz"
dir.create("results", showWarnings = FALSE)
dir.create("results/figures", recursive = TRUE, showWarnings = FALSE)
save_png <- function(filename, plot, width = 1400, height = 1000, res = 150) {
  png(file.path("results/figures", filename), width = width, height = height, res = res)
  on.exit(dev.off())
  print(plot)
}
