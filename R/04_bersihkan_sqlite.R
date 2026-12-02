# ======================================================================
# 04. Membersihkan dan menggabungkan 3 sumber ke SQLite
# (dihasilkan dari rmd/04_bersihkan_sqlite.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Apa yang dikerjakan? ----
source("R/00_setup.R")
baca <- function(f) {                       # baca CSV mentah sebagai teks; sel kosong -> NA
  p <- file.path("data/csv", f)
  if (file.exists(p)) read.csv(p, stringsAsFactors = FALSE, colClasses = "character", na.strings = c("", "NA")) else NULL
}
pastikan_kolom <- function(df, kolom) { for (k in setdiff(kolom, names(df))) df[[k]] <- NA_character_; df }
pertama_ada <- function(...) Reduce(function(a, b) ifelse(is.na(a), b, a), list(...))   # coalesce versi base R
ambil_tahun <- function(x) {                # "2015-03-04" -> 2015 ; di luar 1950..tahun ini -> NA
  y <- rep(NA_integer_, length(x)); ok <- !is.na(x) & grepl("(19|20)[0-9]{2}", x)
  y[ok] <- as.integer(sub(".*?((19|20)[0-9]{2}).*", "\\1", x[ok], perl = TRUE))
  y[!is.na(y) & (y < 1950 | y > CFG$tahun_maks)] <- NA
  y
}

## 4.1 Baca data mentah ----
g_raw  <- pastikan_kolom(baca("raw_bvbrc_genome.csv"), c("genome_id", "genome_name", "biosample_accession", "assembly_accession", "genome_status", "mlst", "isolation_country", "geographic_location", "collection_year", "collection_date", "host_name", "host_common_name", "isolation_source", "sequencing_platform", "genome_length", "contigs"))
amr_raw <- pastikan_kolom(baca("raw_bvbrc_genome_amr.csv"), c("genome_id", "antibiotic", "resistant_phenotype", "measurement_value", "measurement_unit", "laboratory_typing_method", "testing_standard", "computational_method", "evidence"))
sp_raw  <- pastikan_kolom(baca("raw_bvbrc_sp_gene.csv"), c("genome_id", "gene", "product", "source", "classification", "antibiotics", "identity", "query_coverage", "subject_coverage"))
bs_raw  <- baca("raw_biosample.csv")
if (is.null(bs_raw)) bs_raw <- data.frame(biosample_accession = character(), biosample_uid = character(), geo_loc_name = character(), collection_date = character(), host = character(), isolation_source = character(), strain = character())
up_raw  <- baca("raw_uniprot.csv"); pm_raw <- baca("raw_pubmed_trend.csv")
cat(nrow(g_raw), "genome |", nrow(amr_raw), "uji resistensi |", nrow(sp_raw), "gen AMR |", nrow(bs_raw), "BioSample\n")

## 4.2 Tabel `genome`: harmonisasi metadata dua sumber ----
# Maksud: nilai negara/tahun/inang diambil dari BV-BRC; kalau kosong, diisi dari
# BioSample. Kolom `meta_*_source` mencatat asal nilai, sehingga kualitas data bisa
# diaudit (dan dilaporkan sebagai bagian *veracity*).
g <- g_raw[!duplicated(g_raw$genome_id), ]
bs_ren <- data.frame(biosample_accession = bs_raw$biosample_accession, bs_geo = bs_raw$geo_loc_name,
                     bs_date = bs_raw$collection_date, bs_host = bs_raw$host, bs_source = bs_raw$isolation_source,
                     stringsAsFactors = FALSE)
bs_ren <- bs_ren[!duplicated(bs_ren$biosample_accession), ]
g <- merge(g, bs_ren, by = "biosample_accession", all.x = TRUE, sort = FALSE)

c_bv <- normalisasi_negara(g$isolation_country); c_gl <- normalisasi_negara(g$geographic_location); c_bs <- normalisasi_negara(g$bs_geo)
g$country <- pertama_ada(c_bv, c_gl, c_bs)
g$meta_country_source <- ifelse(!is.na(c_bv), "BV-BRC:isolation_country", ifelse(!is.na(c_gl), "BV-BRC:geographic_location",
                         ifelse(!is.na(c_bs), "NCBI-BioSample:geo_loc_name", NA)))
g$country_raw <- pertama_ada(bersih_teks(g$isolation_country), bersih_teks(g$geographic_location))

y_bv <- ambil_tahun(pertama_ada(bersih_teks(g$collection_year), bersih_teks(g$collection_date)))
y_bs <- ambil_tahun(bersih_teks(g$bs_date))
g$collection_year <- pertama_ada(y_bv, y_bs)
g$meta_year_source <- ifelse(!is.na(y_bv), "BV-BRC", ifelse(!is.na(y_bs), "NCBI-BioSample", NA))

h <- bersih_teks(pertama_ada(bersih_teks(g$host_common_name), pertama_ada(bersih_teks(g$host_name), bersih_teks(g$bs_host))))
g$host <- ifelse(is.na(h), NA, ifelse(grepl("homo sapiens|human|patient", tolower(h)), "Human", paste0(toupper(substr(h, 1, 1)), substring(tolower(h), 2))))
g$isolation_source <- pertama_ada(bersih_teks(g$isolation_source), bersih_teks(g$bs_source))
g$mlst <- ifelse(grepl("[0-9]", g$mlst), paste0("ST", sub(".*?([0-9]+).*", "\\1", g$mlst, perl = TRUE)), NA)
g$biosample_accession <- bersih_teks(g$biosample_accession)
g$assembly_accession  <- bersih_teks(g$assembly_accession)
g$sequencing_platform <- bersih_teks(g$sequencing_platform)
g$genome_length <- as.integer(ke_angka(g$genome_length)); g$contigs <- as.integer(ke_angka(g$contigs))
genome <- g[, c("genome_id", "genome_name", "biosample_accession", "assembly_accession", "genome_status", "mlst", "country_raw",
                "country", "collection_year", "host", "isolation_source", "sequencing_platform", "genome_length", "contigs",
                "meta_country_source", "meta_year_source")]
cat("negara terisi:", round(100 * mean(!is.na(genome$country)), 1), "% | tahun terisi:", round(100 * mean(!is.na(genome$collection_year)), 1), "%\n")
table(genome$meta_country_source, useNA = "ifany")     # dari sumber mana negara berhasil dilengkapi?

## 4.3 Tabel dimensi: `region_map`, `biosample`, `antibiotic_ref`, `gene_family_ref` ----
# Maksud: tabel kecil yang menjadi "induk" (target *foreign key*). `biosample` diberi
# baris *stub* (`fetched = 0`) untuk accession yang tidak ditemukan di NCBI supaya
# hubungan FK tidak putus.
negara_unik <- sort(unique(na.omit(genome$country)))
region_map <- data.frame(country = negara_unik, region = wilayah_dari_negara(negara_unik), stringsAsFactors = FALSE)
region_map$is_sea <- as.integer(region_map$region == "Southeast Asia")

biosample <- data.frame(biosample_accession = bs_raw$biosample_accession, biosample_uid = bs_raw$biosample_uid, geo_loc_name = bs_raw$geo_loc_name,
                        collection_date = bs_raw$collection_date, host = bs_raw$host, isolation_source = bs_raw$isolation_source,
                        strain = bs_raw$strain, fetched = rep(1L, nrow(bs_raw)), stringsAsFactors = FALSE)
stub <- setdiff(na.omit(genome$biosample_accession), biosample$biosample_accession)
if (length(stub)) biosample <- rbind(biosample, data.frame(biosample_accession = stub, biosample_uid = NA, geo_loc_name = NA, collection_date = NA,
                                                           host = NA, isolation_source = NA, strain = NA, fetched = 0L, stringsAsFactors = FALSE))
biosample <- biosample[!duplicated(biosample$biosample_accession), ]

antibiotic_ref <- ref_abx
ref_gen$ambler_class[ref_gen$ambler_class == ""] <- NA      # sel kosong di CSV -> NA

## 4.4 Tabel `genome_amr`: fenotipe resistensi ----
# Maksud: menyeragamkan tulisan fenotipe (`resistant`, `Resistant`, ...) menjadi 4
# kategori dan menentukan jenis bukti (laboratorium atau komputasi). Ini penting: prediksi
# komputasi bisa salah, jadi **analisis resistensi nanti hanya memakai bukti
# laboratorium**.
fen <- tolower(ifelse(is.na(amr_raw$resistant_phenotype), "", amr_raw$resistant_phenotype))
evd <- tolower(ifelse(is.na(amr_raw$evidence), "", amr_raw$evidence))
amr <- data.frame(
  genome_id  = amr_raw$genome_id,
  antibiotic = tolower(trimws(amr_raw$antibiotic)),
  phenotype  = ifelse(grepl("^resist", fen), "Resistant", ifelse(grepl("^suscept", fen), "Susceptible",
               ifelse(grepl("^intermed", fen), "Intermediate", "Other"))),
  evidence   = ifelse(grepl("lab", evd), "Laboratory", ifelse(grepl("comput", evd), "Computational",
               ifelse(!is.na(amr_raw$laboratory_typing_method), "Laboratory",
               ifelse(!is.na(amr_raw$computational_method), "Computational", "Unknown")))),
  lab_method = amr_raw$laboratory_typing_method, mic = ke_angka(amr_raw$measurement_value), mic_unit = amr_raw$measurement_unit,
  computational_method = amr_raw$computational_method, testing_standard = amr_raw$testing_standard,
  stringsAsFactors = FALSE)
amr <- amr[amr$genome_id %in% genome$genome_id & !is.na(amr$antibiotic), ]
amr <- amr[!duplicated(amr), ]
amr <- cbind(amr_row_id = seq_len(nrow(amr)), amr)
table(amr$phenotype, amr$evidence)
cat("Antibiotik belum punya kelas obat (tambahkan ke ref/antibiotic_ref.csv):\n"); print(setdiff(unique(amr$antibiotic), antibiotic_ref$antibiotic))

## 4.5 Tabel `amr_gene_hit`: gen resistensi per isolat ----
# Maksud: setiap alel dilipat ke famili gen (`famili_gen`), duplikat (genome, gen)
# dibuang. Famili yang belum ada di tabel referensi ditambahkan otomatis (kelas obat
# kosong) supaya FK utuh; Anda bisa melengkapinya di `ref/gene_family_ref.csv`.
sp <- sp_raw[sp_raw$genome_id %in% genome$genome_id & !is.na(sp_raw$gene), ]
hits <- data.frame(genome_id = sp$genome_id, gene = trimws(sp$gene), gene_family = famili_gen(sp$gene), source = sp$source,
                   product = sp$product, classification = sp$classification, antibiotics = sp$antibiotics,
                   identity = ke_angka(sp$identity), query_cov = ke_angka(sp$query_coverage), subject_cov = ke_angka(sp$subject_coverage),
                   stringsAsFactors = FALSE)
hits <- hits[!is.na(hits$gene_family) & !duplicated(hits[, c("genome_id", "gene")]), ]
hits <- cbind(hit_id = seq_len(nrow(hits)), hits)

tambahan <- setdiff(unique(hits$gene_family), ref_gen$gene_family)
gene_family_ref <- ref_gen
if (length(tambahan)) gene_family_ref <- rbind(ref_gen, data.frame(gene_family = tambahan, ambler_class = NA, carbapenemase = 0L, drug_class = NA,
                                                                  pubmed_term = NA, uniprot_query = NA, stringsAsFactors = FALSE))
cat(nrow(hits), "gen AMR |", length(unique(hits$gene_family)), "famili (", length(tambahan), "belum ada di referensi )\n")
head(sort(table(hits$gene_family), decreasing = TRUE), 10)

## 4.6 UniProt, PubMed, dan log ----
uniprot <- NULL
if (!is.null(up_raw)) {
  uniprot <- data.frame(uniprot_id = up_raw$uniprot_id, gene_family = up_raw$gene_family, entry_name = up_raw$entry_name,
                        reviewed = as.integer(tolower(up_raw$reviewed) == "reviewed"), gene_names = up_raw$gene_names,
                        protein_name = up_raw$protein_name, organism = up_raw$organism, length = as.integer(ke_angka(up_raw$length)),
                        mass_da = as.integer(ke_angka(up_raw$mass)),               # "43,653" -> 43653
                        ec_number = up_raw$ec_number, function_text = up_raw$function_text, protein_families = up_raw$protein_families,
                        stringsAsFactors = FALSE)
  uniprot <- uniprot[!duplicated(uniprot$uniprot_id) & uniprot$gene_family %in% gene_family_ref$gene_family, ]
}
pubmed <- NULL
if (!is.null(pm_raw)) {
  pubmed <- data.frame(gene_family = pm_raw$gene_family, year = as.integer(pm_raw$year), n_pubs = as.integer(pm_raw$n_pubs), stringsAsFactors = FALSE)
  pubmed <- pubmed[pubmed$gene_family %in% gene_family_ref$gene_family & !is.na(pubmed$n_pubs), ]
}
etl <- baca("etl_log.csv")
etl <- if (is.null(etl)) data.frame(ts = character(), source = character(), endpoint = character(), http_status = integer(), n_rows = integer(), secs = numeric(), note = character()) else
  data.frame(ts = etl$ts, source = etl$source, endpoint = etl$endpoint, http_status = as.integer(etl$http_status),
             n_rows = as.integer(etl$n_rows), secs = as.numeric(etl$secs), note = etl$note, stringsAsFactors = FALSE)

## 4.7 Simpan CSV bersih ----
# Maksud: CSV bersih adalah *deliverable* tambahan, dan juga bisa diimpor langsung lewat
# DB Browser for SQLite (File > Import > Table from CSV).
tabel <- list(antibiotic_ref = antibiotic_ref, region_map = region_map, gene_family_ref = gene_family_ref, biosample = biosample,
              genome = genome, genome_amr = amr, amr_gene_hit = hits, uniprot_protein = uniprot, pubmed_trend = pubmed, etl_log = etl)
for (nm in names(tabel)) if (!is.null(tabel[[nm]]))
  write.csv(tabel[[nm]], file.path("data/csv", paste0("clean_", nm, ".csv")), row.names = FALSE, na = "")
sapply(tabel, function(d) if (is.null(d)) 0L else nrow(d))

## 4.8 Bangun database SQLite ----
# Maksud: (1) buat skema dari `sql/01_schema.sql` (PK, FK, CHECK, indeks), (2) isi tabel
# **induk dulu** (urutan penting agar FK terpenuhi), (3) buat *view* (`02_views.sql`)
# tabel rangkuman (`04_summary_tables.sql`), serta kontrol kualitas dan tabel sensitivitas
# (`05_qc_dan_sensitivitas.sql`) dengan SQL murni, (4) cek integritas.
unlink(CFG$db_path)
con <- dbConnect(SQLite(), CFG$db_path)
dbExecute(con, "PRAGMA foreign_keys = ON")
jalankan_sql_file(con, "sql/01_schema.sql")
urutan <- c("antibiotic_ref", "region_map", "gene_family_ref", "biosample", "genome", "genome_amr", "amr_gene_hit", "uniprot_protein", "pubmed_trend", "etl_log")
for (nm in urutan) if (!is.null(tabel[[nm]]) && nrow(tabel[[nm]])) dbAppendTable(con, nm, tabel[[nm]])
jalankan_sql_file(con, "sql/02_views.sql")
jalankan_sql_file(con, "sql/04_summary_tables.sql")
jalankan_sql_file(con, "sql/05_qc_dan_sensitivitas.sql")

fk <- dbGetQuery(con, "PRAGMA foreign_key_check")
cat("Pelanggaran foreign key:", nrow(fk), "\n")
dbGetQuery(con, "SELECT name, type FROM sqlite_master WHERE type IN ('table','view') ORDER BY type, name")

## 4.9 Cek cepat dan ekspor tabel rangkuman ----
# Maksud: tabel rangkuman hasil SQL (JOIN + GROUP BY lintas 3 sumber) diekspor sebagai
# CSV, yaitu **tabel ringkasan akhir** yang diminta tugas.
dbGetQuery(con, "SELECT area, COUNT(*) AS n_isolat, SUM(n_gene_families > 0) AS n_beranotasi, SUM(mdr = 1) AS n_mdr FROM v_isolate GROUP BY area")
for (nm in c("summary_gene_overall", "summary_gene_area_period", "summary_class_area_period"))
  write.csv(dbGetQuery(con, paste("SELECT * FROM", nm)), file.path("output", paste0(nm, ".csv")), row.names = FALSE, na = "")
head(dbGetQuery(con, "SELECT gene_family, drug_class, k_all, prev_all_pct, prev_sea_pct, prev_world_pct, n_uniprot, n_pubs_total FROM summary_gene_overall"), 10)
dbDisconnect(con)
