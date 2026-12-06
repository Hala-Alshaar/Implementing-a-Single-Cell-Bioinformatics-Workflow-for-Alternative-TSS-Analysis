# Run scripts from the ovarian_cancer directory.
BASE_DIR <- Sys.getenv("OVCA_REFERENCE_DIR", "results/reference_guided")
ANNOTATED_RDS <- Sys.getenv("OVCA_ANNOTATED_RDS", "data/all_samples_Harmony_annotated.rds")
GTF_PATH <- Sys.getenv("OVCA_GTF", "data/reference/gene.gtf.gz")
BAM_DIR <- Sys.getenv("OVCA_BAM_DIR", "data/bam")
SCTSS_DIR <- Sys.getenv("OVCA_SCTSS_DIR", "results/scTSS")
dir.create(BASE_DIR, recursive = TRUE, showWarnings = FALSE)
