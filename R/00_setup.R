# ======================================================================
# 00. Setup: paket, konfigurasi, dan fungsi pembantu
# (dihasilkan dari rmd/00_setup.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Apa yang dikerjakan file ini? ----
## 0.1 Pasang dan muat paket ----
# install.packages(c("httr", "jsonlite", "xml2", "DBI", "RSQLite", "ggplot2",
#                    "randomForest", "pROC", "shiny", "bslib", "DT"))
library(httr)      # GET() ke REST API
library(jsonlite)  # fromJSON() / toJSON()
library(xml2)      # membaca XML (BioSample)
library(DBI)       # antarmuka database
library(RSQLite)   # SQLite

## 0.2 Konfigurasi ----
# Maksud: semua "tombol" proyek ada di satu list `CFG`. Mau sampel lebih kecil untuk uji
# cepat? Ubah `max_genomes` jadi 500.
CFG <- list(
  seed               = 42,
  species            = "Klebsiella pneumoniae",
  taxon_id           = 573,        # ID taksonomi NCBI untuk K. pneumoniae
  max_genomes        = 8000,       # ukuran subset (semua isolat Asia Tenggara selalu diambil)
  year_min           = 2010,       # buang isolat sebelum tahun ini (Asia Tenggara hampir tidak ada sebelum 2010)
  year_max           = as.integer(format(Sys.Date(), "%Y")),  # sampai tahun berjalan (2026)
  sea_semua_fenotipe = TRUE,       # TRUE = isolat Asia Tenggara diambil walau tanpa panel lab (fenotipe komputasional)
  only_lab_phenotype = TRUE,       # TRUE = hanya genome yang punya uji resistensi laboratorium
  halaman            = 5000,       # baris per request (paginasi)
  batch_size         = 150,        # berapa genome_id per query
  amr_source         = "CARD",     # sumber anotasi gen di BV-BRC: CARD / NDARO / PATRIC
  uniprot_max        = 300,        # maks. protein diunduh per famili gen
  tahun_min          = 2010,
  tahun_maks         = as.integer(format(Sys.Date(), "%Y")),
  req_per_detik      = 3,          # sopan ke server: maks. 3 request per detik
  contact            = Sys.getenv("PROJECT_CONTACT", "isi-email-kalian@students.itb.ac.id"),
  db_path            = Sys.getenv("AMR_DB", "db/amr_kp.sqlite")
)
if (!exists("params")) params <- list(unduh_ulang = TRUE, pakai_pubmed = TRUE)   # dipakai saat knit; di script biasa selalu unduh

if (!file.exists("R/00_setup.R") && !file.exists("rmd/00_setup.Rmd"))
  stop("Jalankan dari folder ROOT proyek (yang berisi R/, sql/, ref/).")
for (d in c("data/raw", "data/csv", "db", "output", "figures")) dir.create(d, showWarnings = FALSE, recursive = TRUE)

## 0.3 Akses API yang sopan: `api_get()` ----
# Maksud: pembungkus `GET()` supaya setiap request
.log <- new.env(); .log$tabel <- data.frame()

catat_log <- function(sumber, endpoint, status, n_baris, detik, catatan = "") {
  .log$tabel <- rbind(.log$tabel, data.frame(
    ts = format(Sys.time(), "%Y-%m-%d %H:%M:%S"), source = sumber, endpoint = endpoint,
    http_status = status, n_rows = n_baris, secs = round(detik, 2), note = catatan,
    stringsAsFactors = FALSE))
}
simpan_log <- function(path = "data/csv/etl_log.csv") {
  if (!nrow(.log$tabel)) return(invisible(0))
  ada <- file.exists(path)
  write.table(.log$tabel, path, sep = ",", row.names = FALSE, col.names = !ada, append = ada, qmethod = "double")
  n <- nrow(.log$tabel); .log$tabel <- data.frame(); invisible(n)
}

api_get <- function(url, sumber, endpoint, accept = "application/json") {
  t0 <- Sys.time()
  r <- tryCatch(
    RETRY("GET", url, add_headers(Accept = accept),
          user_agent(paste0("BI4118-student-project (", CFG$contact, ")")), timeout(180),
          times = 5, pause_base = 2, pause_cap = 60, terminate_on = c(400, 401, 403, 404), quiet = TRUE),
    error = function(e) e)
  detik <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  if (inherits(r, "error")) {
    catat_log(sumber, endpoint, NA, 0, detik, substr(conditionMessage(r), 1, 200))
    warning(sprintf("[%s/%s] gagal: %s", sumber, endpoint, conditionMessage(r)), call. = FALSE)
    return(NULL)
  }
  if (status_code(r) >= 400) {
    catat_log(sumber, endpoint, status_code(r), 0, detik, "HTTP error")
    warning(sprintf("[%s/%s] HTTP %d", sumber, endpoint, status_code(r)), call. = FALSE)
    return(NULL)
  }
  Sys.sleep(1 / CFG$req_per_detik)
  r
}

## 0.4 Fungsi kecil untuk data frame ----
# Maksud: respons API sering punya kolom berbeda antar-halaman, dan sebagian kolom berupa
# *list*. `gabung_df()` menyamakan kolom lalu menggabungkan (`rbind`); `ratakan()`
# mengubah kolom list menjadi teks.
ratakan <- function(df) {
  if (!is.data.frame(df) || nrow(df) == 0) return(data.frame())
  df[] <- lapply(df, function(k) {
    if (is.list(k)) vapply(k, function(v) { v <- unlist(v); if (length(v)) paste(as.character(v), collapse = "; ") else NA_character_ }, character(1))
    else as.character(k)
  })
  df
}
gabung_df <- function(daftar) {
  daftar <- daftar[vapply(daftar, function(d) is.data.frame(d) && nrow(d) > 0, logical(1))]
  if (!length(daftar)) return(data.frame())
  semua <- unique(unlist(lapply(daftar, names)))
  do.call(rbind, lapply(daftar, function(d) { for (k in setdiff(semua, names(d))) d[[k]] <- NA_character_; d[semua] }))
}
isi_kosong <- function(a, b) ifelse(is.na(a) | a == "", b, a)     # a kalau ada, kalau tidak b
ke_angka   <- function(x) suppressWarnings(as.numeric(gsub(",", "", x)))   # "43,653" -> 43653

## 0.5 Arsip dokumen mentah (NDJSON) ----
# Maksud: respons JSON/XML mentah disimpan **apa adanya** di berkas `data/raw/*.ndjson`
# (satu dokumen per baris) sebagai bukti dan agar tahap pembersihan dapat diulang tanpa
# mengunduh lagi. Proyek ini tidak memakai basis data NoSQL: datanya berbentuk tabel dan
# berelasi, sehingga SQLite lebih tepat (alasan lengkap ada di laporan, subbab "Saran
# penggunaan NoSQL").
kosongkan_koleksi <- function(koleksi) {                 # hapus arsip lama sebelum unduh ulang
  f <- file.path("data/raw", paste0(koleksi, ".ndjson")); if (file.exists(f)) file.remove(f)
  invisible(TRUE)
}
simpan_mentah <- function(koleksi, teks_json) {          # teks_json: vektor string JSON (1 elemen = 1 dokumen)
  teks_json <- vapply(teks_json, function(s) as.character(minify(s)), character(1), USE.NAMES = FALSE)
  dir.create("data/raw", showWarnings = FALSE, recursive = TRUE)
  cat(paste0(teks_json, "\n"), file = file.path("data/raw", paste0(koleksi, ".ndjson")), sep = "", append = TRUE)
  invisible(length(teks_json))
}
catat_volume <- function(sumber, apa, populasi, diunduh, catatan = "") {   # populasi vs yang diunduh -> slide "Volume"
  p <- "output/volume_profile.csv"; ada <- file.exists(p)
  write.table(data.frame(source = sumber, what = apa, population_n = populasi, fetched_n = diunduh, note = catatan),
              p, sep = ",", row.names = FALSE, col.names = !ada, append = ada, qmethod = "double")
}

## 0.6 Pembersihan teks, negara, dan wilayah ----
NA_LIKE <- c("", "na", "n/a", "missing", "not applicable", "not collected", "not provided", "unknown",
             "none", "-", "restricted access", "not available")
bersih_teks <- function(x) { x <- trimws(gsub("\\s+", " ", as.character(x))); x[tolower(x) %in% NA_LIKE] <- NA_character_; x }

SEA <- c("Indonesia", "Malaysia", "Singapore", "Thailand", "Vietnam", "Philippines",
         "Cambodia", "Laos", "Myanmar", "Brunei", "Timor-Leste")
SINONIM <- c("usa" = "United States", "us" = "United States", "united states of america" = "United States",
             "uk" = "United Kingdom", "england" = "United Kingdom", "scotland" = "United Kingdom", "wales" = "United Kingdom",
             "northern ireland" = "United Kingdom", "viet nam" = "Vietnam", "lao pdr" = "Laos", "burma" = "Myanmar",
             "korea, south" = "South Korea", "republic of korea" = "South Korea", "korea" = "South Korea",
             "russian federation" = "Russia", "czech republic" = "Czechia", "the netherlands" = "Netherlands",
             "peoples republic of china" = "China", "p.r. china" = "China", "taiwan, province of china" = "Taiwan",
             "hong kong sar" = "Hong Kong", "east timor" = "Timor-Leste", "brunei darussalam" = "Brunei")
normalisasi_negara <- function(x) {
  x <- bersih_teks(sub(":.*$", "", as.character(x)))        # "USA: Michigan" -> "USA"
  hit <- unname(SINONIM[tolower(x)])
  out <- x
  ada <- !is.na(x)
  out[ada] <- gsub("\\b([a-z])", "\\U\\1", tolower(x[ada]), perl = TRUE)   # huruf awal kapital
  out[!is.na(hit)] <- hit[!is.na(hit)]
  out
}
WILAYAH <- list(
  "Southeast Asia" = SEA,
  "East Asia"      = c("China", "Japan", "South Korea", "Taiwan", "Hong Kong", "Mongolia"),
  "South Asia"     = c("India", "Pakistan", "Bangladesh", "Nepal", "Sri Lanka", "Bhutan", "Afghanistan", "Maldives"),
  "Middle East"    = c("Saudi Arabia", "Israel", "Iran", "Iraq", "Turkey", "Kuwait", "Lebanon", "Qatar", "United Arab Emirates", "Oman", "Jordan", "Yemen"),
  "Europe"         = c("United Kingdom", "Ireland", "France", "Germany", "Spain", "Italy", "Portugal", "Netherlands", "Belgium", "Switzerland", "Austria", "Sweden", "Norway", "Denmark", "Finland", "Poland", "Czechia", "Hungary", "Greece", "Romania", "Bulgaria", "Serbia", "Croatia", "Russia", "Ukraine", "Slovenia", "Slovakia", "Lithuania", "Latvia", "Estonia", "Luxembourg", "Iceland", "Cyprus"),
  "North America"  = c("United States", "Canada"),
  "Latin America"  = c("Mexico", "Brazil", "Argentina", "Chile", "Colombia", "Peru", "Ecuador", "Venezuela", "Uruguay", "Paraguay", "Bolivia", "Guatemala", "Panama", "Costa Rica", "Cuba", "Honduras", "Puerto Rico"),
  "Africa"         = c("South Africa", "Nigeria", "Kenya", "Egypt", "Ghana", "Tanzania", "Uganda", "Ethiopia", "Malawi", "Senegal", "Cameroon", "Gabon", "Morocco", "Tunisia", "Algeria", "Zambia", "Zimbabwe", "Mali", "Burkina Faso", "Madagascar", "Mozambique", "Rwanda", "Gambia", "Niger", "Sierra Leone"),
  "Oceania"        = c("Australia", "New Zealand", "Papua New Guinea", "Fiji"))
wilayah_dari_negara <- function(negara) {
  out <- rep("Other", length(negara))
  for (w in names(WILAYAH)) out[negara %in% WILAYAH[[w]]] <- w
  out[is.na(negara)] <- NA_character_
  out
}

## 0.7 Nama alel gen menjadi famili gen ----
# Maksud: BV-BRC menulis alel (`KPC-2`, `blaCTX-M-15`, `aac(6')-Ib-cr`). Untuk menghitung
# prevalensi dan **menghubungkan ke UniProt**, alel dilipat menjadi *famili gen* (`KPC`,
# `CTX-M`, `AAC`). Aturannya berupa daftar `pola regex -> famili`; urutannya penting
# karena aturan yang lebih bawah menimpa yang di atasnya (mis. `OXA-48-LIKE` menimpa `OXA-
# OTHER`). Nama yang tidak cocok dengan aturan mana pun dipakai apa adanya.
ATURAN_FAMILI <- c(
  "^OXA" = "OXA-OTHER", "^OXA-(48|162|163|181|204|232|244|245|370|484|519|547)([^0-9]|$)" = "OXA-48-LIKE",
  "^CTX-M" = "CTX-M", "^KPC" = "KPC", "^NDM" = "NDM", "^VIM" = "VIM", "^IMP" = "IMP", "^GES" = "GES",
  "^SHV" = "SHV", "^TEM" = "TEM", "^CMY" = "CMY", "^DHA" = "DHA", "^ACT" = "ACT", "^MIR" = "MIR", "^FOX" = "FOX",
  "^OMPK35" = "OMPK35", "^OMPK36" = "OMPK36", "^MGRB" = "MGRB", "^FOSA" = "FOSA", "^OQXA" = "OQXA", "^OQXB" = "OQXB",
  "^AAC" = "AAC", "^(AAD|ANT)" = "ANT", "^APH" = "APH", "^(ARMA|RMT)" = "RMT",
  "^QNR" = "QNR", "^SUL" = "SUL", "^DFR" = "DFR", "^TET" = "TET", "^CAT" = "CAT")
famili_gen <- function(g) {
  x <- toupper(trimws(as.character(g)))
  x <- sub("^BLA[-_ ]?", "", x)                 # buang awalan "bla"
  out <- x
  for (i in seq_along(ATURAN_FAMILI)) out[grepl(names(ATURAN_FAMILI)[i], x)] <- ATURAN_FAMILI[[i]]
  out
}
famili_gen(c("KPC-2", "blaCTX-M-15", "OXA-181", "OXA-23", "aac(6')-Ib-cr", "sul1", "qnrS1", "mgrB", "OmpK36"))

## 0.8 Tabel referensi dan fungsi SQL ----
# Maksud: dua tabel referensi (`ref/*.csv`) menyimpan pengetahuan domain di satu tempat:
# kelas obat tiap antibiotik, dan kelas obat + kueri UniProt tiap famili gen. Siapa pun
# bisa menambah baris tanpa mengubah kode.
ref_gen <- read.csv("ref/gene_family_ref.csv", stringsAsFactors = FALSE)
ref_abx <- read.csv("ref/antibiotic_ref.csv",   stringsAsFactors = FALSE)
cat(nrow(ref_gen), "famili gen |", nrow(ref_abx), "antibiotik |", length(unique(ref_abx$drug_class)), "kelas obat\n")

jalankan_sql_file <- function(con, path) {         # menjalankan file .sql statement demi statement
  # Pemisah memperhatikan tanda kutip: ";" dan "--" di dalam '...' tidak dianggap akhir statement atau komentar.
  ch <- strsplit(paste(readLines(path, warn = FALSE), collapse = "\n"), "")[[1]]
  stmt <- character(0); buf <- character(0); kutip <- FALSE; i <- 1; n <- length(ch)
  while (i <= n) {
    c <- ch[i]
    if (c == "'") { kutip <- !kutip; buf <- c(buf, c) }
    else if (!kutip && c == "-" && i < n && ch[i + 1] == "-") { while (i <= n && ch[i] != "\n") i <- i + 1; next }   # komentar
    else if (!kutip && c == ";") { stmt <- c(stmt, paste(buf, collapse = "")); buf <- character(0) }
    else buf <- c(buf, c)
    i <- i + 1
  }
  stmt <- trimws(c(stmt, paste(buf, collapse = "")))
  stmt <- stmt[nzchar(stmt)]
  for (k in seq_along(stmt)) {
    ok <- tryCatch({ if (grepl("^(SELECT|WITH|PRAGMA)", stmt[k], ignore.case = TRUE)) dbGetQuery(con, stmt[k]) else dbExecute(con, stmt[k]); TRUE },
                   error = function(e) { stop(sprintf("SQL gagal pada statement %d dari %d di %s:\n%s\n--> %s", k, length(stmt), path, substr(stmt[k], 1, 300), conditionMessage(e)), call. = FALSE) })
  }
  invisible(length(stmt))
}
