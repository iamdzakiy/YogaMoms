# Menjalankan seluruh pipeline dari nol:  Rscript R/run_all.R
# Opsi:  Rscript R/run_all.R --skip-fetch   (pakai data/csv/raw_*.csv yang sudah ada)
# Skrip R/*.R dihasilkan dari rmd/*.Rmd (python3 tools/purl.py atau source("tools/purl.R")).
args  <- commandArgs(trailingOnly = TRUE)
steps <- c("R/01_bvbrc.R", "R/02_biosample.R", "R/03_uniprot_pubmed.R",
           "R/04_bersihkan_sqlite.R", "R/05_data_latih.R", "R/06_analisis.R", "R/07_machine_learning.R")
if ("--skip-fetch" %in% args) steps <- steps[-(1:3)]
for (s in steps) {
  cat("\n=====", s, "=====\n"); t0 <- Sys.time()
  ok <- tryCatch({ source(s, local = new.env()); TRUE }, error = function(e) { cat("GAGAL:", conditionMessage(e), "\n"); FALSE })
  cat(sprintf("(%s, %.0f detik)\n", if (ok) "ok" else "GAGAL", as.numeric(difftime(Sys.time(), t0, units = "secs"))))
  if (!ok && s %in% steps[1:3]) stop("Berhenti: perbaiki tahap akses data dulu.")
}
