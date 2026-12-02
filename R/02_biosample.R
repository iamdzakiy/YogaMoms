# ======================================================================
# 02. Sumber 2: NCBI BioSample (metadata sampel)
# (dihasilkan dari rmd/02_biosample.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Tentang sumber ini ----
source("R/00_setup.R")
EU  <- "https://eutils.ncbi.nlm.nih.gov/entrez/eutils"
key <- Sys.getenv("NCBI_API_KEY")
tambah_key <- if (nzchar(key)) paste0("&api_key=", key) else ""

## 2.1 Daftar accession dari genome BV-BRC ----
# Maksud: ambil nomor BioSample unik dari tabel genome yang baru diunduh (hanya yang
# berformat `SAMN/SAME/SAMD`).
genom <- read.csv("data/csv/raw_bvbrc_genome.csv", stringsAsFactors = FALSE)
acc <- sort(unique(na.omit(genom$biosample_accession)))
acc <- acc[grepl("^SAM[NED]", acc)]
batch <- split(acc, ceiling(seq_along(acc) / 40))
cat(length(acc), "accession BioSample ->", length(batch), "batch\n")

## 2.2 Fungsi pembaca XML ----
# Maksud: satu record BioSample berisi daftar `<Attribute>` (nama = nilai). Fungsi ini
# mengambil atribut yang kita butuhkan (`geo_loc_name`, `collection_date`, `host`,
# `isolation_source`, `strain`) menjadi satu baris `data.frame`.
parse_biosample <- function(teks_xml) {
  rec <- xml_find_all(read_xml(teks_xml), "//BioSample")
  baris <- lapply(rec, function(r) {
    at   <- xml_find_all(r, ".//Attributes/Attribute")
    nama <- xml_attr(at, "harmonized_name")
    nama <- ifelse(is.na(nama), xml_attr(at, "attribute_name"), nama)
    kv   <- setNames(xml_text(at), nama)
    ambil <- function(k) { v <- unname(kv[k]); if (is.na(v)) NA_character_ else v }
    data.frame(biosample_accession = xml_attr(r, "accession"), biosample_uid = xml_attr(r, "id"),
               geo_loc_name = ambil("geo_loc_name"), collection_date = ambil("collection_date"),
               host = ambil("host"), isolation_source = ambil("isolation_source"), strain = ambil("strain"),
               stringsAsFactors = FALSE)
  })
  gabung_df(baris)
}

## 2.3 Loop per batch: esearch lalu efetch ----
# Maksud: untuk tiap batch (1) `esearch` mengubah accession menjadi UID NCBI, (2) `efetch`
# mengambil XML-nya, (3) XML mentah disimpan ke arsip NDJSON, (4) XML di-*parse* menjadi
# tabel.
if (params$unduh_ulang) {
  kosongkan_koleksi("raw_biosample")
  hasil <- list()
  for (i in seq_along(batch)) {
    b <- batch[[i]]
    term <- paste0(b, "[Accession]", collapse = " OR ")
    r1 <- api_get(paste0(EU, "/esearch.fcgi?db=biosample&retmode=json&retmax=", length(b) + 5,
                         "&term=", URLencode(term, reserved = TRUE), tambah_key), "NCBI-BioSample", "esearch")
    if (is.null(r1)) next
    uid <- fromJSON(content(r1, "text", encoding = "UTF-8"))$esearchresult$idlist
    if (!length(uid)) { catat_log("NCBI-BioSample", "esearch", 200, 0, 0, "0 hasil"); next }
    r2 <- api_get(paste0(EU, "/efetch.fcgi?db=biosample&retmode=xml&id=", paste(uid, collapse = ","), tambah_key),
                  "NCBI-BioSample", "efetch")
    if (is.null(r2)) next
    xml_teks <- content(r2, "text", encoding = "UTF-8")
    simpan_mentah("raw_biosample", toJSON(list(batch = i, accessions = b, xml = xml_teks), auto_unbox = TRUE))
    hasil[[i]] <- parse_biosample(xml_teks)
    catat_log("NCBI-BioSample", "esearch+efetch", 200, nrow(hasil[[i]]), 0, sprintf("batch %d/%d", i, length(batch)))
    if (i %% 10 == 0) message(sprintf("  batch %d/%d", i, length(batch)))
  }
  bs <- gabung_df(hasil)
  bs <- bs[!duplicated(bs$biosample_accession), ]
  write.csv(bs, "data/csv/raw_biosample.csv", row.names = FALSE, na = "")
  catat_volume("NCBI BioSample", "record BioSample", length(acc), nrow(bs), "populasi = accession unik dari BV-BRC")
  simpan_log()
}

## 2.4 Hasil ----
bs <- read.csv("data/csv/raw_biosample.csv", stringsAsFactors = FALSE)
cat(nrow(bs), "record BioSample\n")
head(bs)
# berapa % isolat yang negaranya terlengkapi dari BioSample?
cat("geo_loc_name terisi:", round(100 * mean(!is.na(bs$geo_loc_name) & bs$geo_loc_name != ""), 1), "%\n")
head(sort(table(bs$geo_loc_name), decreasing = TRUE), 10)
