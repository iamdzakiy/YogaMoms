-- =====================================================================
-- 05_qc_dan_sensitivitas.sql | Kontrol kualitas data (QC) + tabel sensitivitas
-- Urutan: 01_schema -> (isi data) -> 02_views -> 04_summary_tables -> 05_qc_dan_sensitivitas -> 03/06 (query)
-- File ini AMAN dijalankan berulang (semua DROP IF EXISTS lalu CREATE). Hanya membaca tabel, tidak mengubah data mentah.
-- Gunanya: menjawab "seberapa bisa data ini dipercaya?" sebelum angka prevalensi dipakai.
-- =====================================================================

DROP VIEW  IF EXISTS v_annot_depth;
DROP VIEW  IF EXISTS qc_pemeriksaan;
DROP TABLE IF EXISTS summary_gene_overall_seragam;
DROP TABLE IF EXISTS summary_klon;
DROP TABLE IF EXISTS summary_tahun;

-- (1) Kedalaman anotasi gen per isolat: penyebab bias antarwilayah bila penyebut tidak seragam
CREATE VIEW v_annot_depth AS
SELECT g.genome_id,
       COALESCE(i.area, 'Unknown')                               AS area,
       COUNT(h.hit_id)                                           AS n_baris_gen,
       COUNT(DISTINCT h.gene_family)                             AS n_famili,
       CASE WHEN COUNT(h.hit_id) = 0                  THEN '0 (tanpa anotasi)'
            WHEN COUNT(DISTINCT h.gene_family) < 10   THEN '1-9 famili'
            WHEN COUNT(DISTINCT h.gene_family) < 40   THEN '10-39 famili'
            ELSE '40+ famili' END                                AS kelas_kedalaman
FROM genome g
LEFT JOIN amr_gene_hit h ON h.genome_id = g.genome_id
LEFT JOIN v_isolate i    ON i.genome_id = g.genome_id
GROUP BY g.genome_id, i.area;

-- (2) Daftar pemeriksaan integritas dalam satu tampilan: status OK bila nilai = 0
CREATE VIEW qc_pemeriksaan AS
SELECT 'FK: hit gen tanpa genom induk' AS pemeriksaan, COUNT(*) AS n_masalah
  FROM amr_gene_hit h LEFT JOIN genome g ON g.genome_id = h.genome_id WHERE g.genome_id IS NULL
UNION ALL SELECT 'FK: fenotipe tanpa genom induk', COUNT(*)
  FROM genome_amr a LEFT JOIN genome g ON g.genome_id = a.genome_id WHERE g.genome_id IS NULL
UNION ALL SELECT 'Antibiotik tanpa kelas obat', COUNT(DISTINCT a.antibiotic)
  FROM genome_amr a LEFT JOIN antibiotic_ref r ON r.antibiotic = a.antibiotic WHERE r.antibiotic IS NULL
UNION ALL SELECT 'Negara tanpa pemetaan wilayah', COUNT(*)
  FROM genome g LEFT JOIN region_map r ON r.country = g.country WHERE g.country IS NOT NULL AND r.country IS NULL
UNION ALL SELECT 'Hit gen duplikat (genom, gen)', COUNT(*) FROM (
    SELECT genome_id, gene FROM amr_gene_hit GROUP BY genome_id, gene HAVING COUNT(*) > 1)
UNION ALL SELECT 'Tahun di luar 1950-2035', COUNT(*)
  FROM genome WHERE collection_year IS NOT NULL AND collection_year NOT BETWEEN 1950 AND 2035
UNION ALL SELECT 'Identitas gen di luar 0-100', COUNT(*)
  FROM amr_gene_hit WHERE identity IS NOT NULL AND identity NOT BETWEEN 0 AND 100
UNION ALL SELECT 'Isolat tanpa negara (tidak ikut analisis wilayah)', COUNT(*) FROM genome WHERE country IS NULL
UNION ALL SELECT 'Isolat tanpa tahun (tidak ikut analisis tren)',    COUNT(*) FROM genome WHERE collection_year IS NULL
UNION ALL SELECT 'Isolat tanpa satu pun anotasi gen',                COUNT(*) FROM v_annot_depth WHERE n_baris_gen = 0
UNION ALL SELECT 'Fenotipe bukti non-laboratorium (dikeluarkan)',    COUNT(*) FROM genome_amr WHERE evidence <> 'Laboratory';

-- (3) Sensitivitas penyebut: prevalensi hanya pada isolat dengan anotasi dalam (>= 40 famili)
CREATE TABLE summary_gene_overall_seragam AS
WITH iso AS (
  SELECT d.genome_id, d.area FROM v_annot_depth d
  WHERE d.n_famili >= 40 AND d.area IN ('Southeast Asia', 'Rest of world')
),
tot AS (
  SELECT SUM(area = 'Southeast Asia') AS n_sea, SUM(area = 'Rest of world') AS n_world FROM iso
),
g AS (
  SELECT p.gene_family, SUM(iso.area = 'Southeast Asia') AS k_sea, SUM(iso.area = 'Rest of world') AS k_world
  FROM iso JOIN v_gene_presence p ON p.genome_id = iso.genome_id
  GROUP BY p.gene_family
)
SELECT g.gene_family, f.drug_class, tot.n_sea, g.k_sea,
       ROUND(100.0 * g.k_sea / NULLIF(tot.n_sea, 0), 1)     AS prev_sea_pct,
       tot.n_world, g.k_world,
       ROUND(100.0 * g.k_world / NULLIF(tot.n_world, 0), 1) AS prev_world_pct,
       ROUND(((g.k_sea + 0.5) * (tot.n_world - g.k_world + 0.5)) /
             ((tot.n_sea - g.k_sea + 0.5) * (g.k_world + 0.5)), 2) AS or_haldane_dibalik
FROM g CROSS JOIN tot JOIN gene_family_ref f ON f.gene_family = g.gene_family;

-- (4) Klon (sequence type): jumlah, wilayah, persen MDR dan karbapenemase
CREATE TABLE summary_klon AS
SELECT i.mlst,
       COUNT(*)                                              AS n_isolat,
       SUM(i.area = 'Southeast Asia')                        AS n_sea,
       SUM(i.mdr IS NOT NULL)                                AS n_mdr_teruji,
       SUM(i.mdr = 1)                                        AS n_mdr,
       ROUND(100.0 * SUM(i.mdr = 1) / NULLIF(SUM(i.mdr IS NOT NULL), 0), 1) AS pct_mdr,
       ROUND(100.0 * SUM(i.genome_id IN (SELECT p.genome_id FROM v_gene_presence p
                                         JOIN gene_family_ref f ON f.gene_family = p.gene_family
                                         WHERE f.carbapenemase = 1)) / COUNT(*), 1) AS pct_karbapenemase
FROM v_isolate i
WHERE i.mlst IS NOT NULL
GROUP BY i.mlst;

-- (5) Ringkasan per tahun (bahan grafik tren dan uji kecukupan data)
CREATE TABLE summary_tahun AS
SELECT collection_year AS tahun,
       COUNT(*)                                  AS n_isolat,
       SUM(area = 'Southeast Asia')              AS n_sea,
       SUM(area = 'Rest of world')               AS n_world,
       SUM(mdr IS NOT NULL)                      AS n_mdr_teruji,
       ROUND(100.0 * SUM(mdr = 1) / NULLIF(SUM(mdr IS NOT NULL), 0), 1) AS pct_mdr
FROM v_isolate WHERE collection_year IS NOT NULL
GROUP BY collection_year;
