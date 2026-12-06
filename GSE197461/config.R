# Run from the GSE197461 directory. Configure paths before execution.
data_dir <- Sys.getenv("CERVICAL_DATA_DIR", "data")
gtf_path <- Sys.getenv("CERVICAL_GTF", "reference/genes.gtf.gz")
sample_sheet_path <- Sys.getenv("CERVICAL_SAMPLE_SHEET", "sample_sheet.csv")
rna_output_dir <- normalizePath("results/single_cell", mustWork = FALSE)
tss_output_dir <- normalizePath("results/scTSS", mustWork = FALSE)
