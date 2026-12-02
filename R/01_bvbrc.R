# ======================================================================
# 01. Sumber 1: BV-BRC (genome, uji resistensi, gen AMR)
# (dihasilkan dari rmd/01_bvbrc.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Tentang sumber ini ----
source("R/00_setup.R")
set.seed(CFG$seed)
BV <- "https://www.bv-brc.org/api"

## 1.1 Fungsi RQL: membangun URL ----
# Maksud: RQL ditulis di URL. Spasi dan tanda kutip harus di-*encode* (`%20`, `%22`), dan
# `+` pada `sort(+field)` harus ditulis `%2B` (kalau tidak, server membacanya sebagai
# spasi).
rql_url <- function(koleksi, query) {
  q <- gsub(" ", "%20", query, fixed = TRUE)
  q <- gsub('"', "%22", q, fixed = TRUE)
  paste0(BV, "/", koleksi, "/?", q)
}
rql_in <- function(field, nilai) sprintf('in(%s,(%s))', field, paste0('"', nilai, '"', collapse = ","))

# berapa banyak data di database? (populasi) -> cukup minta 1 baris, baca numFound
hitung_populasi <- function(koleksi, rql) {
  r <- api_get(rql_url(koleksi, paste0(rql, "&limit(1,0)")), "BV-BRC", paste0(koleksi, "/count"), "application/solr+json")
  if (is.null(r)) return(NA_real_)
  fromJSON(content(r, "text", encoding = "UTF-8"))$response$numFound
}

# unduh SEMUA halaman satu kueri (paginasi dengan limit(ukuran, offset))
unduh_bvbrc <- function(koleksi, rql, pilih, urut = "id", simpan_ke = NULL) {
  halaman <- list(); offset <- 0; total <- NA_real_; ok <- TRUE
  repeat {
    q <- sprintf("%s&select(%s)&sort(%%2B%s)&limit(%d,%d)", rql, pilih, urut, CFG$halaman, offset)
    r <- api_get(rql_url(koleksi, q), "BV-BRC", koleksi, "application/solr+json")
    if (is.null(r)) { ok <- FALSE; break }
    teks  <- content(r, "text", encoding = "UTF-8")
    js    <- fromJSON(teks)
    total <- js$response$numFound
    docs  <- ratakan(js$response$docs)
    catat_log("BV-BRC", koleksi, 200, nrow(docs), 0, sprintf("offset=%d numFound=%s", offset, total))
    if (nrow(docs) == 0) break
    if (!is.null(simpan_ke)) simpan_mentah(simpan_ke, teks)      # simpan respons mentah (arsip NDJSON)
    halaman[[length(halaman) + 1]] <- docs
    offset <- offset + CFG$halaman
    if (offset >= total) break
  }
  list(data = gabung_df(halaman), total = total, ok = ok)
}

## 1.2 Berapa besar populasinya? ----
# Maksud: sebelum mengunduh, kita ukur dulu ukuran database. Angka ini bahan slide
# **Volume** (populasi vs yang kita unduh).
if (params$unduh_ulang) {
  unlink("output/volume_profile.csv")
  for (k in c("raw_bvbrc_genome", "raw_bvbrc_genome_amr", "raw_bvbrc_sp_gene")) kosongkan_koleksi(k)

  rql_semua <- sprintf("eq(taxon_lineage_ids,%d)", CFG$taxon_id)
  rql_lab   <- sprintf('and(%s,eq(antimicrobial_resistance_evidence,"AMR Panel"))', rql_semua)
  pop_semua <- hitung_populasi("genome", rql_semua)
  pop_lab   <- hitung_populasi("genome", rql_lab)
  cat("Genome K. pneumoniae di BV-BRC :", format(pop_semua, big.mark = "."), "\n")
  cat("  - punya panel uji lab AMR     :", format(pop_lab, big.mark = "."), "\n")

  # jaga-jaga: kalau filter panel lab tidak cocok dengan nama field, jangan berhenti, lepas saja filternya
  rql_genome <- if (CFG$only_lab_phenotype && !is.na(pop_lab) && pop_lab > 0) rql_lab else rql_semua

  # Asia Tenggara: isolat dengan panel lab sangat sedikit (hanya beberapa negara). Agar bisa dibandingkan,
  # ambil juga semua genome Asia Tenggara TANPA panel lab (fenotipe komputasional). Nama negara di BV-BRC
  # bervariasi, jadi semua varian ejaan ditulis.
  nama_sea <- c("Indonesia", "Malaysia", "Singapore", "Thailand", "Vietnam", "Viet Nam", "Philippines", "Cambodia",
                "Laos", "Lao PDR", "Myanmar", "Burma", "Brunei", "Timor-Leste", "East Timor")
  rql_sea <- sprintf("and(%s,or(%s))", rql_semua, paste(sprintf('eq(isolation_country,"%s")', nama_sea), collapse = ","))
  pop_sea <- hitung_populasi("genome", rql_sea)
  cat("  - dari Asia Tenggara (semua)   :", format(pop_sea, big.mark = "."), "\n")
}

## 1.3 Unduh metadata genome ----
# Maksud: kolom yang diminta (`select`) dibatasi supaya ringan. Lalu **pemeriksaan anti-
# salah**: kalau lebih dari 5% nama genome bukan *Klebsiella pneumoniae*, berarti filter
# RQL tidak bekerja dan skrip berhenti (jangan sampai menganalisis spesies yang salah).
if (params$unduh_ulang) {
  pilih_genome <- paste("genome_id", "genome_name", "taxon_id", "biosample_accession", "assembly_accession",
                        "genome_status", "mlst", "isolation_country", "geographic_location", "collection_year",
                        "collection_date", "host_name", "host_common_name", "isolation_source",
                        "sequencing_platform", "genome_length", "contigs", sep = ",")
  g <- unduh_bvbrc("genome", rql_genome, pilih_genome, urut = "genome_id", simpan_ke = "raw_bvbrc_genome")
  genom <- g$data
  if (nrow(genom) == 0) stop("Tidak ada genome terunduh. Jalankan cli/explore_apis.sh untuk memeriksa endpoint.")

  bukan_kp <- mean(!startsWith(genom$genome_name, CFG$species), na.rm = TRUE)
  if (bukan_kp > 0.05) stop(sprintf("%.0f%% genome BUKAN %s -> filter RQL tidak bekerja.", 100 * bukan_kp, CFG$species))
  if (isTRUE(CFG$sea_semua_fenotipe) && !is.na(pop_sea) && pop_sea > 0) {
    g2 <- unduh_bvbrc("genome", rql_sea, pilih_genome, urut = "genome_id", simpan_ke = "raw_bvbrc_genome")
    genom <- rbind(genom, g2$data[, names(genom), drop = FALSE])      # gabungkan lalu buang duplikat
  }
  genom <- genom[!duplicated(genom$genome_id), ]
  # filter tahun di sisi R (lebih aman daripada di RQL): 2010 sampai tahun berjalan; tahun kosong dibuang
  th <- suppressWarnings(as.integer(genom$collection_year))
  genom <- genom[!is.na(th) & th >= CFG$year_min & th <= CFG$year_max, ]
  cat(nrow(genom), "genome terunduh, tahun", CFG$year_min, "-", CFG$year_max, "\n")
}

## 1.4 Sampling: semua Asia Tenggara + sampel acak dunia ----
# Maksud: Asia Tenggara biasanya jauh lebih sedikit daripada dunia. Kalau kita sampel acak
# murni, isolat Asia Tenggara bisa terlalu sedikit untuk dibandingkan. Maka **semua**
# isolat Asia Tenggara diambil, sisa kuota diisi sampel acak dari wilayah lain (`set.seed`
# membuat hasil bisa diulang). Ini bias yang disengaja, jadi catat di bagian keterbatasan
# laporan: prevalensi dunia dari sampel ini bukan estimasi populasi sebenarnya.
if (params$unduh_ulang) {
  negara <- normalisasi_negara(isi_kosong(genom$isolation_country, genom$geographic_location))
  sea    <- genom$genome_id[negara %in% SEA & !is.na(negara)]
  lain   <- setdiff(genom$genome_id, sea)
  if (length(genom$genome_id) > CFG$max_genomes) {
    kuota <- max(0, CFG$max_genomes - length(sea))
    pilih <- c(sea, sample(lain, min(length(lain), kuota)))
    genom <- genom[genom$genome_id %in% pilih, ]
  }
  cat("Subset:", nrow(genom), "genome |", length(sea), "dari Asia Tenggara (semua diambil)\n")
  write.csv(genom, "data/csv/raw_bvbrc_genome.csv", row.names = FALSE, na = "")
  catat_volume("BV-BRC", "genome K. pneumoniae (semua)", pop_semua, nrow(genom), "populasi vs subset terunduh")
  catat_volume("BV-BRC", "genome dengan panel AMR lab", pop_lab, nrow(genom))
}

## 1.5 Unduh uji resistensi (`genome_amr`) dan gen AMR (`sp_gene`) per batch ----
# Maksud: satu kueri tidak bisa memuat ribuan `genome_id`, jadi dipecah per 150 genome
# (*batch*). Setiap batch memanggil dua koleksi:
if (params$unduh_ulang) {
  pilih_amr <- "genome_id,antibiotic,resistant_phenotype,measurement_value,measurement_unit,laboratory_typing_method,testing_standard,computational_method,evidence"
  pilih_sp  <- "genome_id,gene,product,source,classification,antibiotics,identity,query_coverage,subject_coverage"
  batch <- split(genom$genome_id, ceiling(seq_along(genom$genome_id) / CFG$batch_size))
  hasil_amr <- vector("list", length(batch)); hasil_sp <- vector("list", length(batch))
  pop_amr <- 0; pop_sp <- 0; gagal <- c()

  unduh_batch <- function(i) {
    b  <- batch[[i]]
    r1 <- unduh_bvbrc("genome_amr", rql_in("genome_id", b), pilih_amr, simpan_ke = "raw_bvbrc_genome_amr")
    r2 <- unduh_bvbrc("sp_gene", sprintf('and(%s,eq(property,"Antibiotic Resistance"),eq(source,%s))', rql_in("genome_id", b), CFG$amr_source),
                      pilih_sp, simpan_ke = "raw_bvbrc_sp_gene")
    if (!r1$ok || !r2$ok) return(FALSE)
    hasil_amr[[i]] <<- r1$data; hasil_sp[[i]] <<- r2$data
    pop_amr <<- pop_amr + r1$total; pop_sp <<- pop_sp + r2$total
    TRUE
  }
  for (i in seq_along(batch)) {
    message(sprintf("[batch %d/%d] %d genome", i, length(batch), length(batch[[i]])))
    if (!unduh_batch(i)) gagal <- c(gagal, i)
  }
  if (length(gagal)) {                                  # ulangi batch yang gagal satu kali
    message("Mengulang batch gagal: ", paste(gagal, collapse = ", ")); Sys.sleep(10)
    gagal <- gagal[!sapply(gagal, unduh_batch)]
    if (length(gagal)) warning("Batch tetap gagal: ", paste(gagal, collapse = ", "), " (lihat data/csv/etl_log.csv)")
  }
  amr_df <- gabung_df(hasil_amr); sp_df <- gabung_df(hasil_sp)
}

## 1.6 Simpan hasil ----
# Maksud: CSV mentah ini adalah masukan untuk langkah pembersihan (`04`). Log akses API
# ikut disimpan.
if (params$unduh_ulang) {
  write.csv(amr_df, "data/csv/raw_bvbrc_genome_amr.csv", row.names = FALSE, na = "")
  write.csv(sp_df,  "data/csv/raw_bvbrc_sp_gene.csv",    row.names = FALSE, na = "")
  catat_volume("BV-BRC", "genome_amr (baris uji resistensi)", pop_amr, nrow(amr_df))
  catat_volume("BV-BRC", paste0("sp_gene AMR (", CFG$amr_source, ")"), pop_sp, nrow(sp_df))
  simpan_log()
}

## 1.7 Ringkasan cepat (selalu jalan) ----
g  <- read.csv("data/csv/raw_bvbrc_genome.csv",      stringsAsFactors = FALSE)
a  <- read.csv("data/csv/raw_bvbrc_genome_amr.csv",  stringsAsFactors = FALSE)
sp <- read.csv("data/csv/raw_bvbrc_sp_gene.csv",     stringsAsFactors = FALSE)
cat(nrow(g), "genome |", nrow(a), "baris uji resistensi |", nrow(sp), "baris gen AMR\n")
head(g[, c("genome_id", "genome_name", "isolation_country", "collection_year", "mlst")])
table(a$evidence, useNA = "ifany")          # laboratorium vs komputasi
head(sort(table(sp$gene), decreasing = TRUE), 10)   # alel gen terbanyak (mentah)
