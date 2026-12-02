-- =====================================================================
-- 01_schema.sql  |  Skema database SQLite: amr_kp.sqlite
-- Cara pakai (pilih salah satu):
--   * DB Browser for SQLite: tab "Execute SQL" -> tempel -> Ctrl+Enter -> Ctrl+S
--   * Terminal:  sqlite3 db/amr_kp.sqlite < sql/01_schema.sql
--   * R: dijalankan otomatis oleh rmd/04_bersihkan_sqlite.Rmd (R/04_bersihkan_sqlite.R)
-- PERINGATAN: file ini MENGHAPUS semua tabel lalu membuatnya ulang (data hilang). Jangan dijalankan di database yang sudah terisi.
-- URUTAN: 01_schema -> (isi data lewat R/04 atau mock_db.py) -> 02_views -> 04_summary_tables -> baru 03_queries_db4s (Q4-Q10 memakai tabel summary_*).
-- Model data: "star-ish". Tabel pusat = genome (1 baris per isolat).
--   genome 1--N genome_amr        (fenotipe lab per antibiotik)
--   genome 1--N amr_gene_hit      (gen AMR terdeteksi)
--   amr_gene_hit N--1 gene_family_ref 1--N uniprot_protein   (jembatan ke UniProt)
--   gene_family_ref 1--N pubmed_trend                        (jembatan ke PubMed)
--   genome N--1 region_map, genome N--1 biosample
-- =====================================================================
PRAGMA foreign_keys = ON;

-- bersihkan (urutan: view dulu, lalu tabel anak -> induk)
DROP VIEW IF EXISTS v_isolate;
DROP VIEW IF EXISTS v_gene_presence;
DROP VIEW IF EXISTS v_carbapenem_status;
DROP VIEW IF EXISTS v_resistance_profile;
DROP VIEW IF EXISTS v_class_status;
DROP TABLE IF EXISTS summary_class_area_period;
DROP TABLE IF EXISTS summary_gene_area_period;
DROP TABLE IF EXISTS summary_gene_overall;
DROP TABLE IF EXISTS etl_log;
DROP TABLE IF EXISTS pubmed_trend;
DROP TABLE IF EXISTS uniprot_protein;
DROP TABLE IF EXISTS amr_gene_hit;
DROP TABLE IF EXISTS genome_amr;
DROP TABLE IF EXISTS genome;
DROP TABLE IF EXISTS biosample;
DROP TABLE IF EXISTS gene_family_ref;
DROP TABLE IF EXISTS antibiotic_ref;
DROP TABLE IF EXISTS region_map;

-- ---------- dimensi ----------
CREATE TABLE region_map (
  country TEXT PRIMARY KEY,
  region  TEXT NOT NULL,
  is_sea  INTEGER NOT NULL CHECK (is_sea IN (0,1))      -- 1 = Asia Tenggara
);

CREATE TABLE antibiotic_ref (
  antibiotic  TEXT PRIMARY KEY,                          -- nama huruf kecil seperti di BV-BRC
  drug_class  TEXT NOT NULL                              -- kelas obat (kosakata sama dengan gene_family_ref.drug_class)
);

CREATE TABLE gene_family_ref (
  gene_family   TEXT PRIMARY KEY,                        -- kunci penghubung NCBI/BV-BRC <-> UniProt
  ambler_class  TEXT,                                    -- A/B/C/D (hanya beta-laktamase)
  carbapenemase INTEGER NOT NULL DEFAULT 0 CHECK (carbapenemase IN (0,1)),
  drug_class    TEXT,                                    -- kelas obat yang dipengaruhi (cocok dengan antibiotic_ref)
  pubmed_term   TEXT,
  uniprot_query TEXT
);

-- ---------- sumber NCBI BioSample ----------
CREATE TABLE biosample (
  biosample_accession TEXT PRIMARY KEY,
  biosample_uid       TEXT,
  geo_loc_name        TEXT,
  collection_date     TEXT,
  host                TEXT,
  isolation_source    TEXT,
  strain              TEXT,
  fetched             INTEGER NOT NULL DEFAULT 1 CHECK (fetched IN (0,1))  -- 0 = stub (tidak ditemukan di NCBI)
);

-- ---------- sumber BV-BRC ----------
CREATE TABLE genome (
  genome_id            TEXT PRIMARY KEY,                 -- contoh: 573.12345
  genome_name          TEXT NOT NULL,
  biosample_accession  TEXT REFERENCES biosample(biosample_accession),
  assembly_accession   TEXT,
  genome_status        TEXT,
  mlst                 TEXT,                             -- sequence type, mis. ST258
  country_raw          TEXT,
  country              TEXT REFERENCES region_map(country),
  collection_year      INTEGER CHECK (collection_year IS NULL OR collection_year BETWEEN 1950 AND 2035),
  host                 TEXT,
  isolation_source     TEXT,
  sequencing_platform  TEXT,
  genome_length        INTEGER,
  contigs              INTEGER,
  meta_country_source  TEXT,                             -- asal nilai negara (jejak harmonisasi metadata)
  meta_year_source     TEXT
);

CREATE TABLE genome_amr (
  amr_row_id           INTEGER PRIMARY KEY,
  genome_id            TEXT NOT NULL REFERENCES genome(genome_id),
  antibiotic           TEXT NOT NULL,
  phenotype            TEXT NOT NULL CHECK (phenotype IN ('Resistant','Susceptible','Intermediate','Other')),
  evidence             TEXT NOT NULL CHECK (evidence IN ('Laboratory','Computational','Unknown')),
  lab_method           TEXT,
  mic                  REAL,
  mic_unit             TEXT,
  computational_method TEXT,
  testing_standard     TEXT
);

CREATE TABLE amr_gene_hit (
  hit_id         INTEGER PRIMARY KEY,
  genome_id      TEXT NOT NULL REFERENCES genome(genome_id),
  gene           TEXT NOT NULL,                          -- nama asli, mis. KPC-2
  gene_family    TEXT NOT NULL REFERENCES gene_family_ref(gene_family),
  source         TEXT,                                   -- CARD / NDARO / PATRIC
  product        TEXT,
  classification TEXT,
  antibiotics    TEXT,
  identity       REAL,
  query_cov      REAL,
  subject_cov    REAL
);

-- ---------- sumber UniProt ----------
CREATE TABLE uniprot_protein (
  uniprot_id        TEXT PRIMARY KEY,
  gene_family       TEXT NOT NULL REFERENCES gene_family_ref(gene_family),
  entry_name        TEXT,
  reviewed          INTEGER NOT NULL CHECK (reviewed IN (0,1)),   -- 1 = Swiss-Prot, 0 = TrEMBL
  gene_names        TEXT,
  protein_name      TEXT,
  organism          TEXT,
  length            INTEGER,                              -- asam amino
  mass_da           INTEGER,                              -- ingat: di UniProt berupa teks "43,653" -> sudah dibersihkan
  ec_number         TEXT,
  function_text     TEXT,
  protein_families  TEXT
);

-- ---------- sumber PubMed (opsional) ----------
CREATE TABLE pubmed_trend (
  gene_family TEXT NOT NULL REFERENCES gene_family_ref(gene_family),
  year        INTEGER NOT NULL,
  n_pubs      INTEGER NOT NULL,
  PRIMARY KEY (gene_family, year)
);

-- ---------- jejak akses REST API (bukti error handling) ----------
CREATE TABLE etl_log (
  ts          TEXT,
  source      TEXT,
  endpoint    TEXT,
  http_status INTEGER,
  n_rows      INTEGER,
  secs        REAL,
  note        TEXT
);

-- ---------- indeks (penting untuk volume besar) ----------
CREATE INDEX ix_genome_country  ON genome(country);
CREATE INDEX ix_genome_year     ON genome(collection_year);
CREATE INDEX ix_genome_bsample  ON genome(biosample_accession);
CREATE INDEX ix_amr_genome      ON genome_amr(genome_id, antibiotic);
CREATE INDEX ix_amr_evidence    ON genome_amr(evidence, antibiotic);
CREATE INDEX ix_hit_genome      ON amr_gene_hit(genome_id);
CREATE INDEX ix_hit_family      ON amr_gene_hit(gene_family);
CREATE INDEX ix_uniprot_family  ON uniprot_protein(gene_family);
