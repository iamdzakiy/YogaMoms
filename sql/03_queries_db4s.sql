-- =====================================================================
-- 03_queries_db4s.sql | Kumpulan query analisis (SQL editor)
-- Pertanyaan: gen resistensi apa yang paling sering pada K. pneumoniae, dan apakah polanya
--             berbeda antara Asia Tenggara vs dunia serta antar-tahun? (SEMUA isolat, bukan hanya CR)
-- Buka db/amr_kp.sqlite di DB Browser for SQLite -> tab "Execute SQL".
-- Jalankan SATU query per kali: blok query, lalu Ctrl+Enter (atau Ctrl+Return).
-- Simpan hasil: tombol "Save the results view" -> Export to CSV / Save as view.
-- Urutan: pemeriksaan data (Q1-Q4) -> jawaban inti (Q5-Q10) -> genotipe vs fenotipe (Q11-Q13)
--         -> veracity & integrasi 3 sumber (Q14-Q16) -> integritas & performa (Q17-Q18).
-- =====================================================================

--- Q1. Ukuran database: jumlah baris tiap tabel (bahan slide "Volume")
SELECT 'genome' AS tabel, COUNT(*) AS n_baris FROM genome
UNION ALL SELECT 'genome_amr',      COUNT(*) FROM genome_amr
UNION ALL SELECT 'amr_gene_hit',    COUNT(*) FROM amr_gene_hit
UNION ALL SELECT 'biosample',       COUNT(*) FROM biosample
UNION ALL SELECT 'uniprot_protein', COUNT(*) FROM uniprot_protein
UNION ALL SELECT 'pubmed_trend',    COUNT(*) FROM pubmed_trend
UNION ALL SELECT 'etl_log',         COUNT(*) FROM etl_log;

--- Q2. Kualitas metadata: berapa % isolat yang punya negara/tahun/host/ST? (bahan "Veracity"/tantangan)
SELECT COUNT(*) AS n_isolat,
       ROUND(100.0 * SUM(country IS NOT NULL)         / COUNT(*), 1) AS pct_negara,
       ROUND(100.0 * SUM(collection_year IS NOT NULL) / COUNT(*), 1) AS pct_tahun,
       ROUND(100.0 * SUM(host IS NOT NULL)            / COUNT(*), 1) AS pct_host,
       ROUND(100.0 * SUM(mlst IS NOT NULL)            / COUNT(*), 1) AS pct_mlst
FROM genome;

--- Q2b. Dari sumber mana nilai negara berhasil dilengkapi? (harmonisasi BV-BRC + BioSample)
SELECT COALESCE(meta_country_source, '(tetap kosong)') AS sumber_negara, COUNT(*) AS n
FROM genome GROUP BY 1 ORDER BY n DESC;

--- Q3. Cakupan data: jumlah isolat per wilayah x periode (apakah tren cukup didukung data?)
SELECT period, SUM(area = 'Southeast Asia') AS n_sea, SUM(area = 'Rest of world') AS n_world,
       SUM(area = 'Unknown') AS n_tanpa_negara
FROM v_isolate WHERE period IS NOT NULL
GROUP BY period ORDER BY period;

--- Q4. 10 negara terbanyak + persen MDR (resisten >=3 kelas obat)
SELECT country, COUNT(*) AS n_isolat, SUM(mdr IS NOT NULL) AS n_teruji,
       ROUND(100.0 * SUM(mdr = 1) / NULLIF(SUM(mdr IS NOT NULL), 0), 1) AS pct_mdr
FROM v_isolate
WHERE country IS NOT NULL
GROUP BY country ORDER BY n_isolat DESC LIMIT 10;

--- Q5. JAWABAN INTI 1: famili gen resistensi apa yang paling sering? (semua isolat beranotasi)
SELECT gene_family, drug_class, k_all AS n_isolat_dengan_gen, n_all AS n_isolat, prev_all_pct AS prevalensi_pct
FROM summary_gene_overall ORDER BY k_all DESC LIMIT 20;

--- Q5b. Pada tingkat alel: 15 alel gen terbanyak (mis. KPC-2 vs KPC-3)
SELECT gene, gene_family, COUNT(DISTINCT genome_id) AS n_isolat
FROM amr_gene_hit GROUP BY gene, gene_family ORDER BY n_isolat DESC LIMIT 15;

--- Q6. JAWABAN INTI 2: Asia Tenggara vs dunia (prevalensi gen, format lebar)
SELECT gene_family, drug_class,
       k_sea,   n_sea,   prev_sea_pct,
       k_world, n_world, prev_world_pct,
       ROUND(prev_sea_pct - prev_world_pct, 1) AS selisih_poin
FROM summary_gene_overall
ORDER BY k_all DESC LIMIT 20;

--- Q7. Odds ratio kasar SEA vs dunia (koreksi Haldane +0,5, uji Fisher lengkap di R)
SELECT gene_family, drug_class,
       ROUND( ((k_sea + 0.5) * (n_world - k_world + 0.5)) /
              ((n_sea - k_sea + 0.5) * (k_world + 0.5)), 2) AS odds_ratio_sea_vs_world
FROM summary_gene_overall
WHERE n_sea > 0 AND n_world > 0 AND k_all >= 20
ORDER BY odds_ratio_sea_vs_world DESC LIMIT 20;

--- Q8. JAWABAN INTI 3: tren antar-periode untuk 8 famili gen terbanyak
SELECT t.gene_family, t.area, t.period, t.n_with_gene, t.n_isolates, t.prevalence_pct
FROM summary_gene_area_period t
WHERE t.gene_family IN (SELECT gene_family FROM summary_gene_overall ORDER BY k_all DESC LIMIT 8)
ORDER BY t.gene_family, t.area, t.period;

--- Q9. Window function: peringkat gen dalam tiap wilayah (RANK ... OVER PARTITION BY)
SELECT area, gene_family, n_with_gene, prevalensi_pct, peringkat
FROM (
  SELECT i.area, p.gene_family, COUNT(*) AS n_with_gene,
         ROUND(100.0 * COUNT(*) / (SELECT COUNT(*) FROM v_isolate v
                                    WHERE v.n_gene_families > 0 AND v.area = i.area), 1) AS prevalensi_pct,
         RANK() OVER (PARTITION BY i.area ORDER BY COUNT(*) DESC) AS peringkat
  FROM v_isolate i JOIN v_gene_presence p ON p.genome_id = i.genome_id
  WHERE i.area IN ('Southeast Asia','Rest of world')
  GROUP BY i.area, p.gene_family
)
WHERE peringkat <= 5 ORDER BY area, peringkat;

--- Q10. Fenotipe: % isolat resisten per kelas obat, Asia Tenggara vs dunia (bukti laboratorium)
SELECT drug_class,
       SUM(CASE WHEN area = 'Southeast Asia' THEN n_tested END)    AS n_sea,
       ROUND(100.0 * SUM(CASE WHEN area = 'Southeast Asia' THEN n_resistant END) / SUM(CASE WHEN area = 'Southeast Asia' THEN n_tested END), 1) AS pct_r_sea,
       SUM(CASE WHEN area = 'Rest of world' THEN n_tested END)     AS n_world,
       ROUND(100.0 * SUM(CASE WHEN area = 'Rest of world' THEN n_resistant END) / SUM(CASE WHEN area = 'Rest of world' THEN n_tested END), 1) AS pct_r_world
FROM summary_class_area_period
GROUP BY drug_class ORDER BY n_sea DESC;

--- Q11. Genotipe vs fenotipe per kelas obat: apakah punya >=1 gen kelas itu menjelaskan resistensi?
WITH ph AS (
  SELECT s.genome_id, s.drug_class, s.class_status
  FROM v_class_status s JOIN v_isolate i ON i.genome_id = s.genome_id
  WHERE s.class_status IN ('R','S') AND i.n_gene_families > 0 AND s.drug_class <> 'other'
),
gn AS (
  SELECT DISTINCT h.genome_id, f.drug_class
  FROM amr_gene_hit h JOIN gene_family_ref f ON f.gene_family = h.gene_family
),
x AS (
  SELECT ph.drug_class, ph.class_status, (gn.genome_id IS NOT NULL) AS ada_gen
  FROM ph LEFT JOIN gn ON gn.genome_id = ph.genome_id AND gn.drug_class = ph.drug_class
)
SELECT drug_class,
       SUM(class_status = 'R' AND ada_gen = 1) AS TP, SUM(class_status = 'S' AND ada_gen = 1) AS FP,
       SUM(class_status = 'R' AND ada_gen = 0) AS FN, SUM(class_status = 'S' AND ada_gen = 0) AS TN,
       ROUND(100.0 * SUM(class_status = 'R' AND ada_gen = 1) / NULLIF(SUM(class_status = 'R'), 0), 1) AS sensitivitas_pct,
       ROUND(100.0 * SUM(class_status = 'S' AND ada_gen = 0) / NULLIF(SUM(class_status = 'S'), 0), 1) AS spesifisitas_pct
FROM x GROUP BY drug_class ORDER BY (TP + FP + FN + TN) DESC;

--- Q12. Ko-okurens: pasangan famili gen yang sering muncul bersama (self-join, a < b agar tidak ganda)
SELECT a.gene_family AS gen_a, b.gene_family AS gen_b, COUNT(*) AS n_isolat
FROM v_gene_presence a
JOIN v_gene_presence b ON a.genome_id = b.genome_id AND a.gene_family < b.gene_family
GROUP BY a.gene_family, b.gene_family
HAVING COUNT(*) >= 10
ORDER BY n_isolat DESC LIMIT 20;

--- Q13. Heatmap gen x antibiotik (data): % resisten pada isolat yang membawa gen (bukti lab)
SELECT p.gene_family, a.antibiotic, COUNT(*) AS n_teruji,
       SUM(a.phenotype = 'Resistant') AS n_resisten,
       ROUND(100.0 * SUM(a.phenotype = 'Resistant') / COUNT(*), 1) AS pct_resisten
FROM v_gene_presence p
JOIN genome_amr a ON a.genome_id = p.genome_id AND a.evidence = 'Laboratory'
GROUP BY p.gene_family, a.antibiotic
HAVING COUNT(*) >= 20
ORDER BY p.gene_family, pct_resisten DESC;

--- Q14. VERACITY: kesesuaian fenotipe laboratorium vs prediksi komputasi (per antibiotik)
SELECT l.antibiotic, COUNT(*) AS n_pasang,
       SUM(l.phenotype = c.phenotype) AS n_sama,
       ROUND(100.0 * SUM(l.phenotype = c.phenotype) / COUNT(*), 1) AS pct_sama
FROM genome_amr l
JOIN genome_amr c ON c.genome_id = l.genome_id AND c.antibiotic = l.antibiotic
                 AND l.evidence = 'Laboratory' AND c.evidence = 'Computational'
GROUP BY l.antibiotic HAVING COUNT(*) >= 10
ORDER BY n_pasang DESC;

--- Q15. Klon dominan: sequence type (ST) terbanyak dan persen MDR-nya
SELECT i.mlst, COUNT(*) AS n_isolat, SUM(i.mdr = 1) AS n_mdr,
       ROUND(100.0 * SUM(i.mdr = 1) / NULLIF(SUM(i.mdr IS NOT NULL), 0), 1) AS pct_mdr
FROM v_isolate i
WHERE i.mlst IS NOT NULL
GROUP BY i.mlst ORDER BY n_isolat DESC LIMIT 10;

--- Q16. INTEGRASI 3 SUMBER: genomik (BV-BRC) + protein (UniProt) + literatur (PubMed) per famili gen
SELECT gene_family, drug_class, k_all AS n_isolat_dengan_gen,
       n_uniprot, n_reviewed, avg_length_aa, avg_mass_kda, n_pubs_total
FROM summary_gene_overall
ORDER BY k_all DESC LIMIT 20;

--- Q17. Integritas data: yatim piatu, duplikat, antibiotik tanpa kelas, dan cek foreign key
SELECT 'hit tanpa genome' AS cek, COUNT(*) AS n FROM amr_gene_hit h LEFT JOIN genome g ON g.genome_id = h.genome_id WHERE g.genome_id IS NULL
UNION ALL SELECT 'amr tanpa genome', COUNT(*) FROM genome_amr a LEFT JOIN genome g ON g.genome_id = a.genome_id WHERE g.genome_id IS NULL
UNION ALL SELECT 'hit duplikat (genome,gen)', COUNT(*) FROM (SELECT genome_id, gene FROM amr_gene_hit GROUP BY genome_id, gene HAVING COUNT(*) > 1)
UNION ALL SELECT 'genome tanpa anotasi gen', COUNT(*) FROM v_isolate WHERE n_gene_families = 0
UNION ALL SELECT 'antibiotik tanpa kelas (tambahkan ke ref/antibiotic_ref.csv)', COUNT(DISTINCT antibiotic) FROM genome_amr WHERE antibiotic NOT IN (SELECT antibiotic FROM antibiotic_ref);

PRAGMA foreign_key_check;

--- Q18. Performa: bandingkan rencana eksekusi dengan indeks (lihat "SEARCH ... USING INDEX")
EXPLAIN QUERY PLAN
SELECT COUNT(*) FROM amr_gene_hit WHERE gene_family = 'KPC';
