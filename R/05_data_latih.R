# ======================================================================
# 05. Menyiapkan data latih dan data uji untuk machine learning
# (dihasilkan dari rmd/05_data_latih.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Mengapa data dibagi dua? ----
## 5.1 Susun matriks fitur dan label ----
# Maksud: membuat tabel satu baris per isolat berisi kolom gen 0/1 (`g_*`), label per
# target (`y_*`: 1 resisten, 0 sensitif, kosong bila tidak diuji atau intermediate), dan
# penanda pembagian (`split_acak`, `split_temporal`).
source("R/00_setup.R")
set.seed(CFG$seed)
TARGET <- c("cephalosporin", "fluoroquinolone", "aminoglycoside", "carbapenem", "MDR")
dir.create("output/ml", showWarnings = FALSE, recursive = TRUE)
con  <- dbConnect(SQLite(), CFG$db_path, flags = SQLITE_RO)
iso  <- dbGetQuery(con, "SELECT genome_id, area, collection_year AS tahun, mdr FROM v_isolate WHERE n_gene_families > 0")
pres <- dbGetQuery(con, "SELECT genome_id, gene_family FROM v_gene_presence")
st   <- dbGetQuery(con, "SELECT genome_id, drug_class, class_status FROM v_class_status")
ref  <- dbGetQuery(con, "SELECT gene_family, drug_class FROM gene_family_ref")
dbDisconnect(con)
X <- unclass(table(factor(pres$genome_id, levels = iso$genome_id), pres$gene_family)); X[X > 0] <- 1
X <- X[, colSums(X) >= 10, drop = FALSE]             # buang famili yang ada pada < 10 isolat
colnames(X) <- paste0("g_", colnames(X))
for (tg in TARGET) {
  iso[[paste0("y_", tg)]] <- if (tg == "MDR") iso$mdr else {
    s <- st[st$drug_class == tg, ]; v <- s$class_status[match(iso$genome_id, s$genome_id)]
    ifelse(v == "R", 1L, ifelse(v == "S", 0L, NA_integer_))
  }
}
iso$split_acak     <- ifelse(seq_len(nrow(iso)) %in% sample(nrow(iso), round(0.7 * nrow(iso))), "latih", "uji")
iso$split_temporal <- ifelse(is.na(iso$tahun), NA, ifelse(iso$tahun <= 2014, "latih", "uji"))
master <- cbind(iso[, c("genome_id", "area", "tahun", paste0("y_", TARGET), "split_acak", "split_temporal")], X)
write.csv(master, "output/ml/data_latih_master.csv", row.names = FALSE)
cat(nrow(master), "isolat x", ncol(X), "fitur gen\n")

## 5.2 Tulis pasangan berkas latih dan uji ----
# Maksud: untuk tiap target, skenario, dan cara validasi, simpan satu berkas latih dan
# satu berkas uji yang siap dibaca model (kolom `y` dan kolom gen).
for (tg in TARGET) for (sk in c("A", "B")) {
  if (sk == "B" && tg == "MDR") next
  buang <- if (sk == "B") paste0("g_", ref$gene_family[ref$drug_class %in% tg]) else character(0)
  fit   <- setdiff(colnames(X), buang)
  for (vl in c("acak", "temporal")) for (bg in c("latih", "uji")) {
    d <- master[!is.na(master[[paste0("y_", tg)]]) & master[[paste0("split_", vl)]] %in% bg, ]
    out <- cbind(genome_id = d$genome_id, y = d[[paste0("y_", tg)]], d[, fit, drop = FALSE])
    write.csv(out, sprintf("output/ml/%s_%s_%s_%s.csv", bg, tg, sk, vl), row.names = FALSE)
  }
}
