-- =====================================================================
-- 06_analisis_lanjut.sql | Query lanjutan di SQL editor (DB Browser for SQLite -> Execute SQL)
-- Prasyarat: 01 -> (data) -> 02 -> 04 -> 05 sudah dijalankan. Jalankan SATU blok per kali.
-- Setiap query diberi tujuan (T), konsep SQL (K), dan cara membaca hasil (B).
-- Dipetakan ke 5 tujuan penelitian: T1 gen tersering, T2 Asia Tenggara vs dunia, T3 antartahun,
-- T4 gen vs fenotipe, T5 kualitas data dan pemetaan.
-- =====================================================================

--- Q19 [T5] Kualitas data: ringkasan semua pemeriksaan integritas (nilai 0 = lolos)
SELECT pemeriksaan, n_masalah, CASE WHEN n_masalah = 0 THEN 'OK' ELSE 'PERIKSA' END AS status
FROM qc_pemeriksaan;

--- Q20 [T5] Kedalaman anotasi per wilayah: apakah penyebut prevalensi adil? (K: GROUP BY + persen dalam grup dengan window)
SELECT area, kelas_kedalaman, COUNT(*) AS n_isolat,
       ROUND(100.0 * COUNT(*) / SUM(COUNT(*)) OVER (PARTITION BY area), 1) AS pct_dalam_wilayah
FROM v_annot_depth WHERE area <> 'Unknown'
GROUP BY area, kelas_kedalaman ORDER BY area, kelas_kedalaman;

--- Q21 [T1] Gen paling sering beserta peringkat, persen kumulatif, dan kelas obat (K: window RANK, SUM OVER)
SELECT RANK() OVER (ORDER BY k_all DESC) AS peringkat, gene_family, drug_class, k_all, prev_all_pct,
       ROUND(100.0 * SUM(k_all) OVER (ORDER BY k_all DESC ROWS UNBOUNDED PRECEDING) / SUM(k_all) OVER (), 1) AS pct_kumulatif_kejadian
FROM summary_gene_overall ORDER BY peringkat LIMIT 25;

--- Q22 [T1] Gen bawaan (intrinsik) vs perolehan (acquired): bagi ambang 90% (K: CASE, GROUP BY, subquery)
SELECT CASE WHEN prev_all_pct >= 90 THEN 'bawaan/hampir universal (>=90%)'
            WHEN prev_all_pct >= 30 THEN 'sering (30-90%)'
            WHEN prev_all_pct >= 5  THEN 'sedang (5-30%)' ELSE 'jarang (<5%)' END AS kelompok,
       COUNT(*) AS n_famili, GROUP_CONCAT(gene_family, ', ') AS daftar_famili
FROM summary_gene_overall GROUP BY 1 ORDER BY MIN(prev_all_pct) DESC;

--- Q23 [T1] Kelas obat dengan paling banyak famili gen terdeteksi (K: JOIN dimensi, agregasi dua tingkat)
SELECT COALESCE(drug_class, '(tak terklasifikasi)') AS kelas_obat, COUNT(*) AS n_famili,
       SUM(k_all) AS total_kejadian, MAX(prev_all_pct) AS prevalensi_tertinggi
FROM summary_gene_overall GROUP BY 1 ORDER BY total_kejadian DESC;

--- Q24 [T2] Perbandingan Asia Tenggara vs dunia lengkap dengan OR Haldane dan arah (K: CASE, ekspresi aritmetika)
SELECT gene_family, drug_class, prev_sea_pct, prev_world_pct,
       ROUND(((k_sea + 0.5) * (n_world - k_world + 0.5)) / ((n_sea - k_sea + 0.5) * (k_world + 0.5)), 2) AS odds_ratio,
       CASE WHEN prev_sea_pct - prev_world_pct >= 10  THEN 'lebih tinggi di Asia Tenggara'
            WHEN prev_sea_pct - prev_world_pct <= -10 THEN 'lebih rendah di Asia Tenggara'
            ELSE 'selisih kecil (<10 poin)' END AS arah
FROM summary_gene_overall WHERE k_all >= 30 ORDER BY ABS(prev_sea_pct - prev_world_pct) DESC LIMIT 20;

--- Q25 [T2] Gen yang ada di satu wilayah tetapi tidak di wilayah lain (K: operasi himpunan EXCEPT - boleh kosong = semua gen ada di kedua wilayah)
SELECT 'hanya di Asia Tenggara' AS kelompok, gene_family FROM (
  SELECT gene_family FROM summary_gene_overall WHERE k_sea > 0 EXCEPT SELECT gene_family FROM summary_gene_overall WHERE k_world > 0)
UNION ALL
SELECT 'hanya di luar Asia Tenggara', gene_family FROM (
  SELECT gene_family FROM summary_gene_overall WHERE k_world > 0 EXCEPT SELECT gene_family FROM summary_gene_overall WHERE k_sea > 0);

--- Q26 [T2] Hasil sensitivitas: prevalensi hanya pada isolat beranotasi dalam (>= 40 famili) (K: JOIN dua tabel rangkuman - boleh kosong bila tak ada isolat >= 40 famili)
SELECT s.gene_family, s.prev_sea_pct AS sea_seragam, s.prev_world_pct AS dunia_seragam,
       o.prev_sea_pct AS sea_semua, o.prev_world_pct AS dunia_semua,
       ROUND(s.prev_sea_pct - o.prev_sea_pct, 1) AS geser_sea, ROUND(s.prev_world_pct - o.prev_world_pct, 1) AS geser_dunia
FROM summary_gene_overall_seragam s JOIN summary_gene_overall o ON o.gene_family = s.gene_family
ORDER BY ABS(s.prev_sea_pct - s.prev_world_pct) DESC LIMIT 20;

--- Q27 [T3] Jumlah isolat per tahun dan pertumbuhan tahunan (K: LAG window)
SELECT tahun, n_isolat, LAG(n_isolat) OVER (ORDER BY tahun) AS tahun_sebelumnya,
       n_isolat - LAG(n_isolat) OVER (ORDER BY tahun) AS selisih,
       SUM(n_isolat) OVER (ORDER BY tahun ROWS UNBOUNDED PRECEDING) AS kumulatif
FROM summary_tahun ORDER BY tahun;

--- Q28 [T3] Tahun tanpa data di antara tahun pertama dan terakhir (K: CTE rekursif membuat deret tahun - boleh kosong = tidak ada tahun yang terlewat)
WITH RECURSIVE deret(tahun) AS (
  SELECT MIN(tahun) FROM summary_tahun UNION ALL SELECT tahun + 1 FROM deret WHERE tahun < (SELECT MAX(tahun) FROM summary_tahun))
SELECT d.tahun AS tahun_kosong FROM deret d LEFT JOIN summary_tahun s ON s.tahun = d.tahun WHERE s.tahun IS NULL ORDER BY d.tahun;

--- Q29 [T3] Tren 8 gen terbanyak per periode, dibalik menjadi kolom (K: pivot dengan agregasi bersyarat)
SELECT period,
       ROUND(AVG(CASE WHEN gene_family = 'CTX-M'  THEN prevalence_pct END), 1) AS ctx_m,
       ROUND(AVG(CASE WHEN gene_family = 'KPC'    THEN prevalence_pct END), 1) AS kpc,
       ROUND(AVG(CASE WHEN gene_family = 'NDM'    THEN prevalence_pct END), 1) AS ndm,
       ROUND(AVG(CASE WHEN gene_family = 'OXA-48' THEN prevalence_pct END), 1) AS oxa48,
       ROUND(AVG(CASE WHEN gene_family = 'qnr'    THEN prevalence_pct END), 1) AS qnr
FROM summary_gene_area_period WHERE area = 'Rest of world' GROUP BY period ORDER BY period;

--- Q30 [T3] Perubahan prevalensi tiap gen antarperiode berurutan di luar Asia Tenggara (K: LAG partisi per gen)
SELECT gene_family, period, prevalence_pct,
       ROUND(prevalence_pct - LAG(prevalence_pct) OVER (PARTITION BY gene_family ORDER BY period), 1) AS perubahan_poin
FROM summary_gene_area_period WHERE area = 'Rest of world' AND n_isolates >= 30
ORDER BY gene_family, period LIMIT 60;

--- Q31 [T3] Gen dengan kenaikan terbesar dari periode paling awal ke paling akhir (K: CTE, FIRST_VALUE/LAST_VALUE)
WITH t AS (
  SELECT gene_family, period, prevalence_pct,
         FIRST_VALUE(prevalence_pct) OVER (PARTITION BY gene_family ORDER BY period) AS awal,
         LAST_VALUE(prevalence_pct)  OVER (PARTITION BY gene_family ORDER BY period ROWS BETWEEN UNBOUNDED PRECEDING AND UNBOUNDED FOLLOWING) AS akhir
  FROM summary_gene_area_period WHERE area = 'Rest of world' AND n_isolates >= 30)
SELECT DISTINCT gene_family, awal, akhir, ROUND(akhir - awal, 1) AS naik_poin FROM t ORDER BY naik_poin DESC LIMIT 10;

--- Q32 [T4] Sensitivitas dan spesifisitas gen karbapenemase terhadap fenotipe karbapenem (K: CTE, tabel kontingensi 2x2)
WITH fen AS (SELECT genome_id, class_status FROM v_class_status WHERE drug_class = 'carbapenem' AND class_status IN ('R','S')),
gen AS (SELECT DISTINCT p.genome_id FROM v_gene_presence p JOIN gene_family_ref f ON f.gene_family = p.gene_family WHERE f.carbapenemase = 1),
tab AS (
  SELECT SUM(fen.class_status = 'R' AND gen.genome_id IS NOT NULL) AS tp, SUM(fen.class_status = 'S' AND gen.genome_id IS NOT NULL) AS fp,
         SUM(fen.class_status = 'R' AND gen.genome_id IS NULL)     AS fn, SUM(fen.class_status = 'S' AND gen.genome_id IS NULL)     AS tn
  FROM fen LEFT JOIN gen ON gen.genome_id = fen.genome_id)
SELECT tp, fp, fn, tn, ROUND(100.0 * tp / NULLIF(tp + fn, 0), 1) AS sensitivitas_pct, ROUND(100.0 * tn / NULLIF(tn + fp, 0), 1) AS spesifisitas_pct,
       ROUND(100.0 * tp / NULLIF(tp + fp, 0), 1) AS npp_pct, ROUND(100.0 * tn / NULLIF(tn + fn, 0), 1) AS npn_pct
FROM tab;

--- Q33 [T4] Sensitivitas gen karbapenemase per wilayah (K: join + agregasi bersyarat per grup)
WITH fen AS (SELECT s.genome_id, s.class_status, i.area FROM v_class_status s JOIN v_isolate i ON i.genome_id = s.genome_id
             WHERE s.drug_class = 'carbapenem' AND s.class_status IN ('R','S') AND i.area <> 'Unknown'),
gen AS (SELECT DISTINCT p.genome_id FROM v_gene_presence p JOIN gene_family_ref f ON f.gene_family = p.gene_family WHERE f.carbapenemase = 1)
SELECT fen.area, SUM(fen.class_status = 'R') AS n_resisten,
       ROUND(100.0 * SUM(fen.class_status = 'R' AND gen.genome_id IS NOT NULL) / NULLIF(SUM(fen.class_status = 'R'), 0), 1) AS sensitivitas_pct,
       ROUND(100.0 * SUM(fen.class_status = 'S' AND gen.genome_id IS NULL) / NULLIF(SUM(fen.class_status = 'S'), 0), 1)     AS spesifisitas_pct
FROM fen LEFT JOIN gen ON gen.genome_id = fen.genome_id GROUP BY fen.area;

--- Q34 [T4] Isolat resisten karbapenem TANPA gen karbapenemase: mekanisme lain? (K: anti-join NOT EXISTS)
SELECT i.area, COUNT(*) AS n_isolat, ROUND(AVG(i.n_gene_families), 1) AS rata_famili_gen
FROM v_class_status s JOIN v_isolate i ON i.genome_id = s.genome_id
WHERE s.drug_class = 'carbapenem' AND s.class_status = 'R'
  AND NOT EXISTS (SELECT 1 FROM v_gene_presence p JOIN gene_family_ref f ON f.gene_family = p.gene_family
                  WHERE p.genome_id = s.genome_id AND f.carbapenemase = 1)
GROUP BY i.area;

--- Q35 [T4] Sensitivitas dan spesifisitas semua kelas obat sekaligus (K: join kelas obat gen dengan kelas fenotipe)
WITH gen AS (SELECT DISTINCT p.genome_id, f.drug_class FROM v_gene_presence p JOIN gene_family_ref f ON f.gene_family = p.gene_family WHERE f.drug_class IS NOT NULL),
fen AS (SELECT genome_id, drug_class, class_status FROM v_class_status WHERE class_status IN ('R','S') AND drug_class <> 'other')
SELECT fen.drug_class, COUNT(*) AS n,
       ROUND(100.0 * SUM(fen.class_status = 'R' AND gen.genome_id IS NOT NULL) / NULLIF(SUM(fen.class_status = 'R'), 0), 1) AS sensitivitas_pct,
       ROUND(100.0 * SUM(fen.class_status = 'S' AND gen.genome_id IS NULL)     / NULLIF(SUM(fen.class_status = 'S'), 0), 1) AS spesifisitas_pct
FROM fen LEFT JOIN gen ON gen.genome_id = fen.genome_id AND gen.drug_class = fen.drug_class
GROUP BY fen.drug_class ORDER BY n DESC;

--- Q36 [T2] Klon dominan dan peran masing-masing dalam selisih wilayah (K: tabel rangkuman klon, window persen)
SELECT mlst, n_isolat, n_sea, ROUND(100.0 * n_sea / n_isolat, 1) AS pct_di_sea, pct_mdr, pct_karbapenemase,
       ROUND(100.0 * n_isolat / SUM(n_isolat) OVER (), 1) AS pct_dari_semua_klon
FROM summary_klon WHERE n_isolat >= 20 ORDER BY n_isolat DESC LIMIT 15;

--- Q37 [T5] Seberapa jauh data terbagi per studi/sumber (bias komposisi): isolat per negara dan persen kumulatif (K: window)
SELECT country, COUNT(*) AS n_isolat,
       ROUND(100.0 * COUNT(*) / SUM(COUNT(*)) OVER (), 1) AS pct,
       ROUND(100.0 * SUM(COUNT(*)) OVER (ORDER BY COUNT(*) DESC ROWS UNBOUNDED PRECEDING) / SUM(COUNT(*)) OVER (), 1) AS pct_kumulatif
FROM genome WHERE country IS NOT NULL GROUP BY country ORDER BY n_isolat DESC LIMIT 15;

--- Q38 [T5] Ko-okurens: pasangan gen karbapenemase dan gen lain yang berada pada isolat sama (K: self-join)
SELECT a.gene_family AS gen_a, b.gene_family AS gen_b, COUNT(*) AS n_isolat
FROM v_gene_presence a JOIN v_gene_presence b ON a.genome_id = b.genome_id AND a.gene_family < b.gene_family
JOIN gene_family_ref fa ON fa.gene_family = a.gene_family AND fa.carbapenemase = 1
GROUP BY a.gene_family, b.gene_family HAVING COUNT(*) >= 20 ORDER BY n_isolat DESC LIMIT 20;

--- Q39 [T5] Kamus data: kolom dan tipe setiap tabel (K: fungsi tabel pragma_table_info, SQLite >= 3.16)
SELECT m.name AS tabel, p.cid AS no, p.name AS kolom, p.type AS tipe, p."notnull" AS wajib, p.pk AS kunci_utama
FROM sqlite_master m JOIN pragma_table_info(m.name) p WHERE m.type = 'table' AND m.name NOT LIKE 'sqlite_%'
ORDER BY m.name, p.cid;

--- Q40 [T5] Kunci asing antartabel: dari tabel mana ke tabel mana (K: pragma_foreign_key_list)
SELECT m.name AS tabel_anak, f."from" AS kolom_fk, f."table" AS tabel_induk, f."to" AS kolom_pk
FROM sqlite_master m JOIN pragma_foreign_key_list(m.name) f WHERE m.type = 'table' ORDER BY m.name;

--- Q41 [T5] Pemeriksaan kunci asing resmi SQLite: hasil kosong = tidak ada pelanggaran
PRAGMA foreign_key_check;
