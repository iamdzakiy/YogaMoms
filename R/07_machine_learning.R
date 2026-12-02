# ======================================================================
# 07. Random forest: memprediksi resistensi dari profil gen dan menafsirkan gen penentunya
# (dihasilkan dari rmd/07_machine_learning.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Apa yang diprediksi? ----
source("R/00_setup.R")
library(randomForest); library(pROC); library(ggplot2)
set.seed(CFG$seed)
target_list <- c("cephalosporin", "fluoroquinolone", "aminoglycoside", "carbapenem", "MDR")
target_utama <- "cephalosporin"        # target untuk gambar ROC dan fitur penting

## 7.1 Siapkan data ----
# Maksud: matriks fitur `X` (isolat x famili gen, nilai 0/1) dan label `y` per target.
# Famili yang sangat jarang (< 10 isolat) dibuang agar model stabil.
con <- dbConnect(SQLite(), CFG$db_path, flags = SQLITE_RO)
iso  <- dbGetQuery(con, "SELECT genome_id, area, collection_year, mdr FROM v_isolate WHERE n_gene_families > 0")
pres <- dbGetQuery(con, "SELECT genome_id, gene_family FROM v_gene_presence")
st   <- dbGetQuery(con, "SELECT genome_id, drug_class, class_status FROM v_class_status")
ref  <- dbGetQuery(con, "SELECT gene_family, drug_class FROM gene_family_ref")
dbDisconnect(con)

X_all <- unclass(table(factor(pres$genome_id, levels = iso$genome_id), pres$gene_family)); X_all[X_all > 0] <- 1
X_all <- X_all[, colSums(X_all) >= 10, drop = FALSE]
cat(nrow(X_all), "isolat x", ncol(X_all), "famili gen\n")

siapkan <- function(target) {                       # mengembalikan data.frame (genome_id, y, tahun)
  if (target == "MDR") {
    d <- iso[!is.na(iso$mdr), c("genome_id", "mdr", "collection_year")]; names(d)[2] <- "y"
  } else {
    d <- st[st$drug_class == target & st$class_status %in% c("R", "S"), ]
    d <- merge(d, iso[, c("genome_id", "collection_year")], by = "genome_id")
    d$y <- as.integer(d$class_status == "R")
  }
  merge(d[, c("genome_id", "y", "collection_year")], iso[, c("genome_id", "area")], by = "genome_id")
}

## 7.2 Fungsi latih dan nilai ----
# Maksud: `latih_nilai()` melatih RF pada data latih, memprediksi data uji, lalu
# menghitung **AUC** (kemampuan membedakan R vs S; 0,5 = acak, 1 = sempurna), serta
# **sensitivitas** dan **spesifisitas** pada ambang optimal Youden. Fungsi mengembalikan
# juga kurva ROC dan peringkat fitur.
metrik <- function(y, p) {
  r  <- roc(y, p, quiet = TRUE, direction = "<")
  cc <- as.data.frame(coords(r, "best", best.method = "youden", ret = c("sensitivity", "specificity")))[1, ]
  list(auc = as.numeric(auc(r)), sens = cc$sensitivity, spes = cc$specificity, roc = r)
}
latih_nilai <- function(Xtr, ytr, Xte, yte) {
  if (length(unique(ytr)) < 2 || length(unique(yte)) < 2) return(NULL)
  Xtr <- Xtr[, colSums(Xtr) > 0, drop = FALSE]; Xte <- Xte[, colnames(Xtr), drop = FALSE]
  rf  <- randomForest(x = Xtr, y = factor(ytr), ntree = 500, nodesize = 2, importance = TRUE)
  p_r <- predict(rf, Xte, type = "prob")[, "1"]
  list(rf = metrik(yte, p_r),
       imp = data.frame(fitur = rownames(importance(rf)),
                        turun_akurasi = importance(rf)[, "MeanDecreaseAccuracy"],
                        gini = importance(rf)[, "MeanDecreaseGini"],
                        pct_gen_pada_R = 100 * colMeans(Xtr[ytr == 1, , drop = FALSE]),
                        pct_gen_pada_S = 100 * colMeans(Xtr[ytr == 0, , drop = FALSE])))
}

## 7.3 Jalankan untuk semua target, skenario, dan cara validasi ----
# Maksud: tiga loop bersarang (target, skenario A/B, validasi acak/temporal/geografis).
# Tiap kombinasi menghasilkan satu baris metrik. Target dengan kurang dari 30 isolat
# positif dilewati.
semua <- list(); simpan <- list()
for (tg in target_list) {
  d <- siapkan(tg)
  if (sum(d$y == 1) < 30 || sum(d$y == 0) < 30) { message("Lewati ", tg, ": kelas terlalu sedikit (", sum(d$y == 1), " R / ", sum(d$y == 0), " S)"); next }
  fam_target <- if (tg == "MDR") character(0) else ref$gene_family[ref$drug_class == tg & !is.na(ref$drug_class)]
  for (skenario in c("A", "B")) {
    if (skenario == "B" && !length(fam_target)) next
    X <- X_all[d$genome_id, , drop = FALSE]
    if (skenario == "B") X <- X[, setdiff(colnames(X), fam_target), drop = FALSE]
    # --- validasi acak 70/30
    idx <- sample(seq_len(nrow(d)), size = round(0.7 * nrow(d)))
    # --- validasi temporal: latih <= 2014, uji >= 2015
    tr_t <- which(!is.na(d$collection_year) & d$collection_year <= 2014)
    te_t <- which(!is.na(d$collection_year) & d$collection_year >= 2015)
    # --- validasi geografis: latih dunia, uji Asia Tenggara
    tr_g <- which(d$area == "Rest of world"); te_g <- which(d$area == "Southeast Asia")
    skema <- list(acak = list(tr = idx, te = setdiff(seq_len(nrow(d)), idx)), temporal = list(tr = tr_t, te = te_t), geografis = list(tr = tr_g, te = te_g))
    for (vl in names(skema)) {
      s <- skema[[vl]]
      if (length(s$tr) < 50 || length(s$te) < 20) next
      h <- latih_nilai(X[s$tr, , drop = FALSE], d$y[s$tr], X[s$te, , drop = FALSE], d$y[s$te])
      if (is.null(h)) next
      semua[[length(semua) + 1]] <- data.frame(target = tg, skenario = skenario, validasi = vl, n_latih = length(s$tr), n_uji = length(s$te),
                                               AUC = round(h$rf$auc, 3), sensitivitas = round(h$rf$sens, 3), spesifisitas = round(h$rf$spes, 3))
      simpan[[paste(tg, skenario, vl, sep = "|")]] <- h
    }
  }
}
metrik_tabel <- do.call(rbind, semua)
write.csv(metrik_tabel, "output/ml_metrik.csv", row.names = FALSE)
metrik_tabel

## 7.4 Kurva ROC (target utama) ----
# Maksud: kurva yang makin melengkung ke kiri atas = model makin baik. Dibandingkan
# skenario A dan B pada validasi temporal (latih <= 2014, uji >= 2015).
kunci <- paste(target_utama, c("A", "B"), "temporal", sep = "|")
kunci <- kunci[kunci %in% names(simpan)]
if (length(kunci)) {
  rc <- do.call(rbind, lapply(kunci, function(k) {
    r <- simpan[[k]]$rf$roc
    data.frame(spes = 1 - r$specificities, sens = r$sensitivities, skenario = strsplit(k, "|", fixed = TRUE)[[1]][2], AUC = round(as.numeric(auc(r)), 3))
  }))
  rc$label <- paste0("RF skenario ", rc$skenario, " (AUC ", rc$AUC, ")")
  ggplot(rc, aes(spes, sens, color = label)) + geom_line(linewidth = 1) + geom_abline(linetype = 2, color = "grey50") +
    labs(x = "1 - spesifisitas", y = "Sensitivitas", color = NULL, title = paste("ROC:", target_utama, "(validasi temporal)")) + theme_minimal(base_size = 12)
  ggsave("figures/fig8_roc.png", width = 7, height = 5, dpi = 150)
}

## 7.5 Gen mana yang paling berpengaruh? ----
# Maksud: peringkat fitur dari random forest. `turun_akurasi` (penurunan akurasi saat gen
# diacak, setara importansi permutasi) dan `gini` (*MeanDecreaseGini*) dibaca bersama dua
# kolom `pct_gen_pada_R` dan `pct_gen_pada_S` (persen isolat berbawa gen pada kelompok
# resisten vs rentan di data latih). Gen dengan selisih besar dan peringkat tinggi di
# kedua ukuran adalah kandidat penentu; selisih kecil tetapi peringkat tinggi biasanya
# penanda klon atau gen yang ikut terbawa.
k <- paste(target_utama, "A", "acak", sep = "|")
if (k %in% names(simpan)) {
  im <- head(simpan[[k]]$imp[order(-simpan[[k]]$imp$turun_akurasi), ], 15)
  write.csv(im, "output/ml_fitur_rf.csv", row.names = FALSE)
  print(im)
  ggplot(im, aes(reorder(fitur, turun_akurasi), turun_akurasi)) + geom_col(fill = "steelblue") + coord_flip() +
    labs(x = NULL, y = "Penurunan akurasi saat gen diacak", title = paste("Fitur terpenting random forest:", target_utama)) + theme_minimal(base_size = 12)
  ggsave("figures/fig9_fitur_penting.png", width = 7, height = 5, dpi = 150)
}

## 7.6 Cara membaca hasil ----
