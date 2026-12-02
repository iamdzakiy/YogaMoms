# ======================================================================
# 03. Sumber 3: UniProt (protein) + PubMed (literatur, opsional)
# (dihasilkan dari rmd/03_uniprot_pubmed.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Tentang sumber ini ----
source("R/00_setup.R")
kolom_api  <- c("accession", "id", "reviewed", "gene_names", "protein_name", "organism_name", "length", "mass", "ec", "cc_function", "protein_families")
kolom_baru <- c("uniprot_id", "entry_name", "reviewed", "gene_names", "protein_name", "organism", "length", "mass", "ec_number", "function_text", "protein_families")

## 3.1 Fungsi pencarian dengan paginasi cursor ----
# Maksud: kirim kueri, baca TSV-nya, lalu selama header `Link` masih menunjuk halaman
# berikutnya (dan kuota `maks` belum tercapai), ikuti linknya. Fungsi mengembalikan data
# dan total populasi.
cari_uniprot <- function(kueri, maks = CFG$uniprot_max, ukuran = 500) {
  url <- paste0("https://rest.uniprot.org/uniprotkb/search?query=", URLencode(kueri, reserved = TRUE),
                "&fields=", paste(kolom_api, collapse = ","), "&format=tsv&size=", min(ukuran, maks))
  hasil <- list(); n <- 0; total <- NA_real_
  repeat {
    r <- api_get(url, "UniProt", "uniprotkb/search", "text/plain")
    if (is.null(r)) break
    if (is.na(total)) total <- suppressWarnings(as.numeric(headers(r)[["x-total-results"]]))
    teks <- content(r, "text", encoding = "UTF-8")
    if (!nzchar(teks)) break
    df <- read.delim(text = teks, quote = "", stringsAsFactors = FALSE, check.names = FALSE, colClasses = "character")
    if (nrow(df) == 0) break
    names(df)[seq_along(kolom_baru)] <- kolom_baru
    hasil[[length(hasil) + 1]] <- df; n <- n + nrow(df)
    catat_log("UniProt", "uniprotkb/search", 200, nrow(df), 0, substr(kueri, 1, 80))
    link <- headers(r)[["link"]]                                   # <url>; rel="next"
    if (is.null(link) || !grepl('rel="next"', link) || n >= maks) break
    url <- sub('^<([^>]+)>.*$', "\\1", link)
  }
  list(data = gabung_df(hasil), total = total)
}

## 3.2 Loop per famili gen ----
# Maksud: satu kueri per famili. Famili yang menghasilkan 0 entri diberi peringatan:
# biasanya kueri di `ref/gene_family_ref.csv` perlu diperbaiki (uji dulu dengan
# `cli/explore_apis.sh`).
if (params$unduh_ulang) {
  kosongkan_koleksi("raw_uniprot")
  semua <- list()
  for (i in seq_len(nrow(ref_gen))) {
    fam <- ref_gen$gene_family[i]
    r   <- cari_uniprot(ref_gen$uniprot_query[i])
    message(sprintf("%-12s populasi UniProt = %s | diunduh = %d", fam, ifelse(is.na(r$total), "?", format(r$total, big.mark = ".")), nrow(r$data)))
    if (is.na(r$total) || r$total == 0) warning("0 hasil untuk ", fam, ": periksa uniprot_query di ref/gene_family_ref.csv", call. = FALSE)
    catat_volume("UniProt", paste("famili", fam), r$total, nrow(r$data))
    if (nrow(r$data)) {
      simpan_mentah("raw_uniprot", toJSON(list(gene_family = fam, query = ref_gen$uniprot_query[i], docs = r$data), auto_unbox = TRUE, dataframe = "rows"))
      r$data$gene_family <- fam
      semua[[fam]] <- r$data
    }
  }
  up <- gabung_df(semua)
  write.csv(up, "data/csv/raw_uniprot.csv", row.names = FALSE, na = "")
  simpan_log()
}

## 3.3 Hasil UniProt ----
up <- read.csv("data/csv/raw_uniprot.csv", stringsAsFactors = FALSE)
cat(nrow(up), "entri protein untuk", length(unique(up$gene_family)), "famili gen\n")
head(up[, c("uniprot_id", "gene_family", "reviewed", "length", "mass")])
table(up$gene_family, up$reviewed)      # berapa yang sudah dikurasi (reviewed)

## 3.4 (Opsional) Tren publikasi di PubMed ----
# Maksud: jumlah artikel per famili gen per tahun, sumber ketiga untuk melihat apakah
# "ramai diteliti" sejalan dengan "ramai ditemukan". Cukup baca `Count` dari `esearch`
# (`retmax=0`), jadi sangat ringan.
if (params$unduh_ulang && params$pakai_pubmed) {
  fam_pubmed <- c("KPC", "NDM", "VIM", "IMP", "OXA-48-LIKE", "CTX-M", "SHV", "TEM", "CMY", "QNR", "MGRB", "AAC")
  tahun <- CFG$tahun_min:CFG$tahun_maks
  key <- Sys.getenv("NCBI_API_KEY"); tambah_key <- if (nzchar(key)) paste0("&api_key=", key) else ""
  pm <- data.frame()
  for (fam in fam_pubmed) {
    istilah <- ref_gen$pubmed_term[ref_gen$gene_family == fam]
    for (th in tahun) {
      term <- sprintf('(%s[tiab]) AND ("Klebsiella pneumoniae"[tiab]) AND (%d[dp])', istilah, th)
      r <- api_get(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi?db=pubmed&retmax=0&retmode=json&term=",
                          URLencode(term, reserved = TRUE), tambah_key), "PubMed", "esearch")
      if (is.null(r)) next
      n <- as.integer(fromJSON(content(r, "text", encoding = "UTF-8"))$esearchresult$count)
      pm <- rbind(pm, data.frame(gene_family = fam, year = th, n_pubs = n))
    }
  }
  write.csv(pm, "data/csv/raw_pubmed_trend.csv", row.names = FALSE)
  catat_volume("PubMed", "artikel (Kp x famili gen x tahun)", sum(pm$n_pubs), sum(pm$n_pubs), "jumlah hit, bukan record yang diunduh")
  simpan_log()
}

if (file.exists("data/csv/raw_pubmed_trend.csv")) {
  pm <- read.csv("data/csv/raw_pubmed_trend.csv")
  head(pm[order(-pm$n_pubs), ], 10)
}
