# make <target> -- semua perintah pipeline di satu tempat (CLI)
.PHONY: purl html help install api fetch db sql latih analysis ml report app mock test all clean
purl:     ; python3 tools/purl.py
html:     ; for f in rmd/[0-9]*.Rmd; do Rscript -e "rmarkdown::render('$$f', params = list(unduh_ulang = FALSE))"; done
help:
	@echo "purl     : buat R/*.R dari rmd/*.Rmd   html : knit semua Rmd ke HTML (tanpa unduh ulang)"
	@echo "install  : pasang paket R"
	@echo "api      : uji endpoint dengan curl+jq (cli/explore_apis.sh)"
	@echo "fetch    : unduh 3 sumber via REST (R/01-03)"
	@echo "db       : bersihkan + muat SQLite (R/04)"
	@echo "sql      : jalankan ulang view, rangkuman, QC (sqlite3 atau Python) + ekspor CSV"
	@echo "analysis : statistik & grafik (R/06)   ml : random forest (R/07)"
	@echo "report   : knit laporan PDF   app : Shiny   mock/test : data sintetis + uji SQL"
install:  ; Rscript R/00_install.R
api:      ; bash cli/explore_apis.sh
fetch:    ; Rscript R/01_bvbrc.R && Rscript R/02_biosample.R && Rscript R/03_uniprot_pubmed.R
db:       ; Rscript R/04_bersihkan_sqlite.R
sql:      ; bash cli/run_pipeline.sh sql
analysis: ; Rscript R/06_analisis.R
ml:       ; Rscript R/07_machine_learning.R
report:   ; Rscript -e 'rmarkdown::render("report/AMR_Klebsiella_Project.Rmd", output_format = "pdf_document")'
app:      ; Rscript -e 'shiny::runApp("shiny")'
mock:     ; python3 tests/mock_db.py
queries:  ; python3 tools/run_queries.py db/amr_kp.sqlite output/queries
join:     ; python3 tools/export_full.py db/amr_kp.sqlite output/join
latih:    ; python3 tools/export_train.py db/amr_kp.sqlite output/ml && python3 tools/train_all.py output/ml
test:     ; python3 tests/mock_db.py && python3 tests/test_sql.py
all:      ; bash cli/run_pipeline.sh all
clean:    ; rm -f data/csv/*.csv data/raw/*.ndjson db/*.sqlite output/*.csv figures/*.png
