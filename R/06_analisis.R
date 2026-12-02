# ======================================================================
# 06. Analisis: gen resistensi tersering, Asia Tenggara vs dunia, dan tren antar-tahun
# (dihasilkan dari rmd/06_analisis.Rmd; edit file .Rmd lalu jalankan tools/purl.py)
# ======================================================================

## Pertanyaan riset ----
source("R/00_setup.R")
library(ggplot2)
tema <- theme_minimal(base_size = 12)
con  <- dbConnect(SQLite(), CFG$db_path, flags = SQLITE_RO)
iso  <- dbGetQuery(con, "SELECT * FROM v_isolate")
pres <- dbGetQuery(con, "SELECT genome_id, gene_family FROM v_gene_presence")
ref  <- dbGetQuery(con, "SELECT gene_family, drug_class, carbapenemase FROM gene_family_ref")
ov   <- dbGetQuery(con, "SELECT * FROM summary_gene_overall")
tr   <- dbGetQuery(con, "SELECT * FROM summary_gene_area_period")
cls  <- dbGetQuery(con, "SELECT * FROM summary_class_area_period")
dbDisconnect(con)

ann <- iso[iso$n_gene_families > 0, ]                       # isolat beranotasi gen = penyebut prevalensi
cat(nrow(iso), "isolat total |", nrow(ann), "punya anotasi gen |", sum(ann$area == "Southeast Asia"), "dari Asia Tenggara\n")

## 6.1 Gen apa yang paling sering? ----
# Maksud: prevalensi = persen isolat beranotasi yang membawa minimal satu gen dari famili
# itu. Gen "rumah tangga" yang nyaris universal (mis. `SHV`, `OqxAB`) adalah resistensi
# intrinsik/kromosomal; gen yang **didapat** (mis. `CTX-M`, `KPC`, `NDM`) lebih bermakna
# klinis.
top <- head(ov[order(-ov$k_all), c("gene_family", "drug_class", "k_all", "n_all", "prev_all_pct")], 15)
top
ggplot(top, aes(reorder(gene_family, prev_all_pct), prev_all_pct, fill = drug_class)) +
  geom_col() + coord_flip() + labs(x = NULL, y = "% isolat membawa gen", fill = "Kelas obat",
  title = "Famili gen resistensi tersering pada K. pneumoniae") + tema
ggsave("figures/fig1_gen_tersering.png", width = 8, height = 5, dpi = 150)

## 6.2 Asia Tenggara vs dunia: uji Fisher ----
# Maksud: untuk tiap famili gen dibuat tabel 2x2 (membawa gen / tidak, Asia Tenggara /
# dunia), lalu **uji Fisher** menguji apakah proporsinya berbeda. Karena kita menguji
# puluhan gen sekaligus, p-value dikoreksi dengan **Benjamini-Hochberg** (`p.adjust(...,
# "BH")`) untuk mengendalikan temuan palsu. *Odds ratio* (OR) > 1 berarti gen lebih sering
# di Asia Tenggara.
uji <- ov[ov$k_all >= 20 & ov$n_sea > 0 & ov$n_world > 0, ]
hasil <- do.call(rbind, lapply(seq_len(nrow(uji)), function(i) {
  u <- uji[i, ]
  f <- fisher.test(matrix(c(u$k_sea, u$n_sea - u$k_sea, u$k_world, u$n_world - u$k_world), nrow = 2, byrow = TRUE))
  data.frame(gene_family = u$gene_family, drug_class = u$drug_class, prev_sea = u$prev_sea_pct, prev_world = u$prev_world_pct,
             odds_ratio = unname(f$estimate), ci_low = f$conf.int[1], ci_high = f$conf.int[2], p = f$p.value)
}))
hasil$p_adj <- p.adjust(hasil$p, "BH")
hasil$signifikan <- hasil$p_adj < 0.05
hasil <- hasil[order(hasil$p_adj), ]
write.csv(hasil, "output/fisher_sea_vs_world.csv", row.names = FALSE)
head(hasil, 12)

d <- head(hasil[order(-pmax(hasil$prev_sea, hasil$prev_world)), ], 15)
dl <- rbind(data.frame(gene_family = d$gene_family, area = "Southeast Asia", prev = d$prev_sea, sig = d$signifikan),
            data.frame(gene_family = d$gene_family, area = "Rest of world", prev = d$prev_world, sig = d$signifikan))
ggplot(dl, aes(prev, reorder(paste0(gene_family, ifelse(sig, " *", "")), prev), color = area)) +
  geom_point(size = 3) + labs(x = "% isolat membawa gen", y = NULL, color = NULL,
  title = "Asia Tenggara vs dunia", subtitle = "* = beda nyata (Fisher, BH < 0,05)") + tema
ggsave("figures/fig2_sea_vs_dunia.png", width = 8, height = 5, dpi = 150)

## 6.3 Tren antar-tahun ----
# Maksud: dua pandangan. (a) Grafik prevalensi per periode 5 tahun (dari tabel rangkuman
# SQL). (b) **Regresi logistik** `ada gen ~ tahun` per famili: koefisien `OR per tahun` >
# 1 berarti gen makin sering dari tahun ke tahun. Interaksi `tahun x Asia Tenggara`
# menguji apakah **lajunya berbeda** di Asia Tenggara.
top8 <- head(ov$gene_family[order(-ov$k_all)], 8)
t8 <- tr[tr$gene_family %in% top8 & tr$n_isolates >= 10, ]       # buang periode dengan isolat terlalu sedikit
ggplot(t8, aes(period, prevalence_pct, color = area, group = area)) +
  geom_line() + geom_point() + facet_wrap(~gene_family, scales = "free_y") +
  labs(x = "Periode", y = "% isolat membawa gen", color = NULL, title = "Tren prevalensi gen per periode") +
  tema + theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave("figures/fig3_tren_periode.png", width = 10, height = 6, dpi = 150)

dt <- ann[!is.na(ann$collection_year) & ann$area %in% c("Southeast Asia", "Rest of world"), ]
dt$tahun <- dt$collection_year - 2010
dt$sea   <- as.integer(dt$area == "Southeast Asia")
cat(nrow(dt), "isolat dengan tahun | rentang tahun:", range(dt$collection_year), "\n")

hasil_tren <- do.call(rbind, lapply(ov$gene_family[ov$k_all >= 30], function(f) {
  dt$ada <- as.integer(dt$genome_id %in% pres$genome_id[pres$gene_family == f])
  if (length(unique(dt$ada)) < 2) return(NULL)
  m1 <- glm(ada ~ tahun, data = dt, family = binomial)
  m2 <- glm(ada ~ tahun * sea, data = dt, family = binomial)
  data.frame(gene_family = f, or_per_tahun = exp(coef(m1)["tahun"]), p_tren = summary(m1)$coefficients["tahun", 4],
             p_beda_laju_sea = summary(m2)$coefficients["tahun:sea", 4])
}))
rownames(hasil_tren) <- NULL
hasil_tren$p_tren_adj <- p.adjust(hasil_tren$p_tren, "BH")
hasil_tren$p_beda_laju_adj <- p.adjust(hasil_tren$p_beda_laju_sea, "BH")
hasil_tren <- hasil_tren[order(hasil_tren$p_tren_adj), ]
write.csv(hasil_tren, "output/tren_regresi_logistik.csv", row.names = FALSE)
head(hasil_tren, 12)

## 6.4 Fenotipe: % isolat resisten per kelas obat ----
# Maksud: sisi **fenotipe** (hasil uji laboratorium), pelengkap sisi gen. Dihitung dari
# tabel `summary_class_area_period`.
agg <- aggregate(cbind(n_tested, n_resistant) ~ drug_class + area, data = cls, sum)
agg$pct_r <- round(100 * agg$n_resistant / agg$n_tested, 1)
agg <- agg[agg$area %in% c("Southeast Asia", "Rest of world") & agg$n_tested >= 20, ]
ggplot(agg, aes(reorder(drug_class, pct_r), pct_r, fill = area)) + geom_col(position = "dodge") + coord_flip() +
  labs(x = NULL, y = "% isolat resisten (uji laboratorium)", fill = NULL, title = "Resistensi per kelas obat") + tema
ggsave("figures/fig4_fenotipe_kelas.png", width = 8, height = 5, dpi = 150)
agg[order(agg$drug_class), ]

## 6.5 Hubungan gen dan antibiotik (heatmap) ----
# Maksud: pada isolat yang membawa gen X, berapa persen yang resisten terhadap antibiotik
# Y? Warna gelap = gen itu "menjelaskan" resistensi terhadap obat tersebut. Hanya sel
# dengan >= 20 isolat teruji yang ditampilkan.
con <- dbConnect(SQLite(), CFG$db_path, flags = SQLITE_RO)
hm <- dbGetQuery(con, "SELECT p.gene_family, a.antibiotic, COUNT(*) AS n_teruji,
                        100.0 * SUM(a.phenotype = 'Resistant') / COUNT(*) AS pct_resisten
                 FROM v_gene_presence p JOIN genome_amr a ON a.genome_id = p.genome_id AND a.evidence = 'Laboratory'
                 GROUP BY p.gene_family, a.antibiotic HAVING COUNT(*) >= 20")
dbDisconnect(con)
hm <- hm[hm$gene_family %in% head(ov$gene_family[order(-ov$k_all)], 20), ]
ggplot(hm, aes(antibiotic, gene_family, fill = pct_resisten)) + geom_tile() +
  scale_fill_gradient(low = "white", high = "firebrick", name = "% resisten") +
  labs(x = NULL, y = NULL, title = "Gen x antibiotik (bukti laboratorium)") + tema +
  theme(axis.text.x = element_text(angle = 60, hjust = 1))
ggsave("figures/fig5_heatmap_gen_antibiotik.png", width = 9, height = 6, dpi = 150)

## 6.6 Pola gen antar-isolat: klaster dan PCoA ----
# Maksud: tiap isolat = vektor 0/1 (ada/tidaknya tiap famili gen). Jarak **Jaccard**
# (`dist(method = "binary")`) mengukur kemiripan profil gen; `hclust` mengelompokkan;
# **PCoA** (`cmdscale`) memproyeksikan ke 2 dimensi. Kalau titik Asia Tenggara dan dunia
# terpisah, profil gennya memang berbeda. Dipakai sampel maks. 1500 isolat agar ringan.
set.seed(CFG$seed)
ids <- ann$genome_id; if (length(ids) > 1500) ids <- sample(ids, 1500)
sub <- pres[pres$genome_id %in% ids & pres$gene_family %in% head(ov$gene_family[order(-ov$k_all)], 25), ]
M <- unclass(table(factor(sub$genome_id, levels = ids), sub$gene_family)); M[M > 0] <- 1
M <- M[rowSums(M) > 0, , drop = FALSE]
D <- dist(M, method = "binary")
pc <- cmdscale(D, k = 2)
tabel_pc <- data.frame(PC1 = pc[, 1], PC2 = pc[, 2], genome_id = rownames(M))
tabel_pc <- merge(tabel_pc, ann[, c("genome_id", "area", "mlst")], by = "genome_id")
ggplot(tabel_pc[tabel_pc$area != "Unknown", ], aes(PC1, PC2, color = area)) + geom_point(alpha = 0.4, size = 1.2) +
  labs(color = NULL, title = "PCoA profil gen AMR (jarak Jaccard)") + tema
ggsave("figures/fig6_pcoa.png", width = 7, height = 5, dpi = 150)

hc <- hclust(D, "average")                                # UPGMA
klaster <- cutree(hc, k = 5)
table(klaster, area = ann$area[match(names(klaster), ann$genome_id)])    # komposisi wilayah per klaster

## 6.7 Uji kualitas data (veracity): laboratorium vs komputasi ----
# Maksud: BV-BRC mencampur hasil uji lab dan **prediksi komputasi**. Untuk pasangan
# (isolat, antibiotik) yang punya keduanya, seberapa sering sama? Kesesuaian rendah =
# alasan kuat memakai bukti laboratorium saja.
con <- dbConnect(SQLite(), CFG$db_path, flags = SQLITE_RO)
ver <- dbGetQuery(con, "SELECT l.antibiotic, COUNT(*) AS n_pasang, ROUND(100.0 * SUM(l.phenotype = c.phenotype) / COUNT(*), 1) AS pct_sama
                        FROM genome_amr l JOIN genome_amr c ON c.genome_id = l.genome_id AND c.antibiotic = l.antibiotic
                        AND l.evidence = 'Laboratory' AND c.evidence = 'Computational'
                        GROUP BY l.antibiotic HAVING COUNT(*) >= 10 ORDER BY n_pasang DESC")
dbDisconnect(con)
write.csv(ver, "output/veracity_lab_vs_komputasi.csv", row.names = FALSE)
ver

## 6.8 Kerangka interpretasi biologis (isi dengan hasil Anda) ----
