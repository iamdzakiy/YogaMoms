-- =====================================================================
-- 04_summary_tables.sql  |  TABEL RANGKUMAN AKHIR (deliverable C: CSV)
-- Menggabungkan 3 sumber: BV-BRC (+BioSample) -> prevalensi, UniProt -> protein, PubMed -> publikasi
-- Penyebut (denominator) gen = SEMUA isolat yang punya anotasi gen AMR (n_gene_families > 0).
-- Tidak dibatasi pada resisten karbapenem: pertanyaan berlaku untuk seluruh K. pneumoniae.
-- =====================================================================

-- (1) Prevalensi gen per wilayah x periode 5 tahun (untuk grafik tren)
DROP TABLE IF EXISTS summary_gene_area_period;
CREATE TABLE summary_gene_area_period AS
WITH iso AS (
  SELECT genome_id, area, period
  FROM v_isolate
  WHERE n_gene_families > 0 AND area <> 'Unknown' AND period IS NOT NULL
),
denom AS (
  SELECT area, period, COUNT(*) AS n_isolates FROM iso GROUP BY area, period
),
num AS (
  SELECT iso.area, iso.period, p.gene_family, COUNT(*) AS n_with_gene
  FROM iso JOIN v_gene_presence p ON p.genome_id = iso.genome_id
  GROUP BY iso.area, iso.period, p.gene_family
)
SELECT num.gene_family, f.drug_class, f.carbapenemase, f.ambler_class,
       num.area, num.period, d.n_isolates, num.n_with_gene,
       ROUND(100.0 * num.n_with_gene / d.n_isolates, 1) AS prevalence_pct
FROM num
JOIN denom d           ON d.area = num.area AND d.period = num.period
JOIN gene_family_ref f ON f.gene_family = num.gene_family;

-- (2) Ringkasan per famili gen: SEA vs dunia vs total + UniProt + PubMed
DROP TABLE IF EXISTS summary_gene_overall;
CREATE TABLE summary_gene_overall AS
WITH iso AS (
  SELECT genome_id, area
  FROM v_isolate
  WHERE n_gene_families > 0 AND area IN ('Southeast Asia','Rest of world')
),
tot AS (
  SELECT COALESCE(SUM(area = 'Southeast Asia'), 0) AS n_sea,
         COALESCE(SUM(area = 'Rest of world'), 0)  AS n_world,
         COUNT(*)                                   AS n_all
  FROM iso
),
g AS (
  SELECT p.gene_family,
         SUM(iso.area = 'Southeast Asia') AS k_sea,
         SUM(iso.area = 'Rest of world')  AS k_world,
         COUNT(*)                         AS k_all
  FROM iso JOIN v_gene_presence p ON p.genome_id = iso.genome_id
  GROUP BY p.gene_family
),
up AS (
  SELECT gene_family, COUNT(*) AS n_uniprot, SUM(reviewed) AS n_reviewed,
         ROUND(AVG(length), 1) AS avg_length_aa,
         ROUND(AVG(mass_da) / 1000.0, 1) AS avg_mass_kda
  FROM uniprot_protein GROUP BY gene_family
),
pm AS (
  SELECT gene_family, SUM(n_pubs) AS n_pubs_total FROM pubmed_trend GROUP BY gene_family
)
SELECT f.gene_family, f.drug_class, f.ambler_class, f.carbapenemase,
       tot.n_all, g.k_all, ROUND(100.0 * g.k_all / NULLIF(tot.n_all, 0), 1) AS prev_all_pct,
       tot.n_sea, g.k_sea,
       ROUND(100.0 * g.k_sea / NULLIF(tot.n_sea, 0), 1)     AS prev_sea_pct,
       tot.n_world, g.k_world,
       ROUND(100.0 * g.k_world / NULLIF(tot.n_world, 0), 1) AS prev_world_pct,
       up.n_uniprot, up.n_reviewed, up.avg_length_aa, up.avg_mass_kda,
       pm.n_pubs_total
FROM gene_family_ref f
JOIN g ON g.gene_family = f.gene_family
CROSS JOIN tot
LEFT JOIN up ON up.gene_family = f.gene_family
LEFT JOIN pm ON pm.gene_family = f.gene_family
ORDER BY g.k_all DESC;

-- (3) Fenotipe: % isolat resisten per kelas obat x wilayah x periode (bukti laboratorium)
DROP TABLE IF EXISTS summary_class_area_period;
CREATE TABLE summary_class_area_period AS
SELECT s.drug_class, i.area, i.period,
       COUNT(*)                                     AS n_tested,
       SUM(s.class_status = 'R')                    AS n_resistant,
       ROUND(100.0 * SUM(s.class_status = 'R') / COUNT(*), 1) AS pct_resistant
FROM v_class_status s
JOIN v_isolate i ON i.genome_id = s.genome_id
WHERE s.drug_class <> 'other' AND i.area <> 'Unknown' AND i.period IS NOT NULL
GROUP BY s.drug_class, i.area, i.period;
