# Jalankan SEKALI untuk memasang semua paket:  source("R/00_install.R")
pkgs <- c("httr", "jsonlite", "xml2", "DBI", "RSQLite",
          "ggplot2", "randomForest", "pROC",
          "shiny", "bslib", "DT", "dplyr", "rmarkdown", "knitr")
need <- setdiff(pkgs, rownames(installed.packages()))
if (length(need)) install.packages(need)
cat("Belum terpasang:", if (length(setdiff(pkgs, rownames(installed.packages())))) setdiff(pkgs, rownames(installed.packages())) else "tidak ada", "\n")
