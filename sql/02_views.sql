-- =====================================================================
-- 02_views.sql  |  View: "lapisan analisis" di atas tabel mentah
-- Status resistensi dihitung per KELAS OBAT dari bukti LABORATORIUM saja:
--   R = resisten >=1 antibiotik di kelas itu | I = intermediate | S = semua susceptible
-- MDR (multidrug-resistant) = resisten pada >=3 kelas obat (dari >=3 kelas yang diuji)
-- =====================================================================

-- 1 baris per (isolat, kelas obat)
DROP VIEW IF EXISTS v_isolate;
DROP VIEW IF EXISTS v_gene_presence;
DROP VIEW IF EXISTS v_resistance_profile;
DROP VIEW IF EXISTS v_carbapenem_status;
DROP VIEW IF EXISTS v_class_status;

CREATE VIEW v_class_status AS
SELECT a.genome_id,
       COALESCE(r.drug_class, 'other')   AS drug_class,
       COUNT(*)                          AS n_tested,
       SUM(a.phenotype = 'Resistant')    AS n_r,
       SUM(a.phenotype = 'Intermediate') AS n_i,
       SUM(a.phenotype = 'Susceptible')  AS n_s,
       CASE WHEN SUM(a.phenotype = 'Resistant')    > 0 THEN 'R'
            WHEN SUM(a.phenotype = 'Intermediate') > 0 THEN 'I'
            ELSE 'S' END                 AS class_status
FROM genome_amr a
LEFT JOIN antibiotic_ref r ON r.antibiotic = a.antibiotic
WHERE a.evidence = 'Laboratory' AND a.phenotype IN ('Resistant','Intermediate','Susceptible')
GROUP BY a.genome_id, COALESCE(r.drug_class, 'other');

-- subanalisis karbapenem (CR/CI/CS) -- tetap tersedia untuk perbandingan
CREATE VIEW v_carbapenem_status AS
SELECT genome_id, n_tested AS n_tested_carbapenems,
       CASE class_status WHEN 'R' THEN 'CR' WHEN 'I' THEN 'CI' ELSE 'CS' END AS cr_status
FROM v_class_status WHERE drug_class = 'carbapenem';

-- ringkasan resistensi per isolat
CREATE VIEW v_resistance_profile AS
SELECT genome_id,
       COUNT(*)                         AS n_classes_tested,
       SUM(class_status = 'R')          AS n_classes_r,
       CASE WHEN COUNT(*) >= 3 THEN (CASE WHEN SUM(class_status = 'R') >= 3 THEN 1 ELSE 0 END) END AS mdr
FROM v_class_status
WHERE drug_class <> 'other'
GROUP BY genome_id;

-- 1 baris per (isolat, famili gen): dasar untuk presence/absence
CREATE VIEW v_gene_presence AS
SELECT DISTINCT genome_id, gene_family FROM amr_gene_hit;

-- tabel analisis utama: 1 baris per isolat, metadata sudah bersih
CREATE VIEW v_isolate AS
SELECT g.genome_id,
       g.genome_name,
       g.mlst,
       g.country,
       COALESCE(r.region, 'Unknown') AS region,
       CASE WHEN g.country IS NULL THEN 'Unknown'
            WHEN r.is_sea = 1      THEN 'Southeast Asia'
            ELSE 'Rest of world' END AS area,
       g.collection_year,
       CASE WHEN g.collection_year IS NULL THEN NULL
            ELSE (g.collection_year / 5 * 5) || '-' || (g.collection_year / 5 * 5 + 4) END AS period,
       g.host,
       p.n_classes_tested,
       p.n_classes_r,
       p.mdr,
       c.cr_status,
       (SELECT COUNT(DISTINCT h.gene_family) FROM amr_gene_hit h WHERE h.genome_id = g.genome_id) AS n_gene_families
FROM genome g
LEFT JOIN region_map r          ON r.country   = g.country
LEFT JOIN v_resistance_profile p ON p.genome_id = g.genome_id
LEFT JOIN v_carbapenem_status c  ON c.genome_id = g.genome_id;
