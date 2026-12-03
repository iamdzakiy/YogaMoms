# Gen resistensi antibiotik *Klebsiella pneumoniae*: Asia Tenggara vs dunia dan antar-tahun

Proyek analisis big data untuk mata kuliah BI4118 Pengantar Analisis Big Data (Sarjana Mikrobiologi, SITH ITB). Pertanyaannya: gen resistensi apa yang paling sering ditemukan pada *K. pneumoniae*, apakah polanya berbeda antara Asia Tenggara dan dunia, bagaimana perubahannya antar-tahun, dan seberapa kuat jawaban itu bila diuji terhadap bias data.

Alurnya: R mengambil data dari API publik BV-BRC dan NCBI BioSample, mengarsipkannya sebagai NDJSON, membersihkannya, dan memuatnya ke SQLite (kunci utama dan kunci asing). Ringkasan dan kontrol kualitas dikerjakan dengan SQL, statistik dengan Python dan R, dan satu model pembelajaran mesin (random forest) dipakai untuk menafsirkan gen penentu fenotipe. Hasilnya tersaji sebagai laporan, dashboard Shiny, dan gambar di `figures/laporan/`.

Penulis: Dzakiy Muhammad Urwah, Cantika Damayanti Putri, Ida Ayu Purnabawati. Korespondensi: 10423020@mahasiswa.itb.ac.id.

## Temuan utama

Data diambil 1 Desember 2026: 5.643 genom (2010–2025; 51 negara), 340.971 baris fenotipe (80.074 laboratorium, 260.897 komputasi), dan 205.894 baris gen resistensi. Genom Asia Tenggara berjumlah 909 (892 beranotasi gen) dan genom dunia 4.734 (1.780 beranotasi).

| Pertanyaan | Hasil |
|---|---|
| Gen tersering | Gen bawaan kromosom (UHPT, PARC, EMRB, GYRB, FOSA; 94–96%) dan efluks/porin (OQXA, OQXB, SHV, OMPK35; 84–86%). Gen perolehan terbanyak: SUL 61,7%, AAC 60,1%, CTX-M 45,1%. Karbapenemase: OXA-48-like 18,6%, KPC 15,9%, NDM 11,9% |
| Asia Tenggara vs dunia | NDM 26,7% vs 4,4% (OR 7,8), OXA-48-like 33,4% vs 11,2% (OR 4,0), TET 57,4% vs 29,6% (OR 3,2), mcr-1 4,6% vs 0%. Keempatnya bertahan pada lima analisis ketahanan |
| Temuan yang rapuh | KPC tampak lebih jarang di Asia Tenggara (OR 0,28) tetapi berbalik arah setelah stratifikasi periode (OR Mantel–Haenszel 0,88). CTX-M hilang setelah deduplikasi klon |
| Tren | NDM Asia Tenggara 9,0% (2010–14) → 29,5% (2015–19) → 24,2%; OR 1,15 per tahun tidak menggambarkan bentuk naik-turun itu. Tren dunia mencerminkan komposisi studi |
| Gen vs fenotipe | Sensitivitas gen karbapenemase 55,5% secara keseluruhan, 60,2% di dunia, 21,7% di Asia Tenggara (10 dari 46 isolat resisten); spesifisitas 95,8% |
| Random forest | AUC 0,91–0,98 (acak), 0,83–0,93 (temporal), tidak stabil (geografis). Kinerja bertahan tanpa gen sasaran, jadi model memakai gen pendamping |
| Bias data | Hanya 37,6% genom dunia beranotasi (98,1% di Asia Tenggara). Prediksi komputasi BV-BRC cocok dengan laboratorium 86,3% di dunia tetapi 47,9% di Asia Tenggara |

Hasil bersifat deskriptif dan tidak menyatakan hubungan sebab-akibat. Tafsir lengkap tiap tabel dan rumus ada di bagian akhir README ini.

## Isi repositori

```
R/                 skrip R per tahap (dihasilkan dari rmd/ oleh tools/purl.py; jangan diedit langsung)
rmd/               sumber utama: R Markdown per tahap, berisi penjelasan "Maksud: ..." dan kode
sql/               01 skema, 02 view, 03 dan 06 query analisis (41 query), 04 tabel ringkasan, 05 QC dan sensitivitas
ref/               pengetahuan domain: 27 famili gen terkurasi dan 45 antibiotik beserta kelas obatnya
cli/               explore_apis.sh (uji endpoint dengan curl + jq), run_pipeline.sh
tools/             purl, run_sql, run_queries, export_full, export_train, train_demo, train_all (Python)
tools/analisis_laporan/   analisis yang menghasilkan angka laporan: analysis.py, analysis2.py, analysis3.py, mk_gambar.py
tools/klaster_pcoa/       PCoA dan klaster Ward (run.py, fig.py) beserta hasilnya
shiny/app.R        dashboard Shiny
report/            kerangka laporan R Markdown (PDF atau HTML)
tests/             mock_db.py (data sintetis untuk menguji kode) dan test_sql.py
db/                amr_kp.sqlite.gz: basis data asli, 94 MB setelah dibuka
data/csv/          hasil pembersihan (clean_*.csv) dan jejak akses API (clean_etl_log.csv)
output/            CSV hasil R (fisher_sea_vs_world, tren_regresi_logistik, veracity_lab_vs_komputasi, volume_profile, summary_*)
output/laporan/    CSV dan res.json hasil analisis Python (t_*.csv) yang dipakai untuk tabel dan gambar laporan
figures/laporan/   15 gambar laporan (F1–F13, M1, M2)
Makefile           perintah singkat untuk semua tahap
```

Arsip mentah NDJSON (`data/raw/`) tidak disertakan karena ukurannya besar dan diabaikan oleh `.gitignore`; berkas itu dibuat ulang oleh `R/01_bvbrc.R` dan `R/02_biosample.R`.

## Prasyarat

| Kebutuhan | Dipakai untuk |
|---|---|
| R 4.1 atau lebih baru | akuisisi API, pembersihan, analisis R, Shiny. Paket: httr, jsonlite, xml2, DBI, RSQLite, ggplot2, randomForest, pROC, shiny, bslib, DT, dplyr, rmarkdown, knitr (`Rscript R/00_install.R`) |
| Python 3.9 atau lebih baru | analisis laporan, klaster, ekspor data latih. Paket: pandas, numpy, scipy, scikit-learn, matplotlib |
| `sqlite3` dan DB Browser for SQLite | menjalankan SQL secara interaktif (opsional; `tools/run_sql.py` cukup untuk terminal) |
| `curl` dan `jq` | `cli/explore_apis.sh` |

Dua variabel lingkungan opsional di `~/.Renviron`: `NCBI_API_KEY` (menaikkan batas NCBI dari 3 ke 10 permintaan per detik) dan `PROJECT_CONTACT` (email yang dikirim pada User-Agent; bawaannya 10423020@mahasiswa.itb.ac.id). Semua skrip dijalankan dari folder akar repositori.

## Mereproduksi hasil

### Jalur A: dari basis data yang sudah ada (tanpa API)

Ini jalur yang menghasilkan ulang angka laporan. Data tertanggal 1 Desember 2026 sudah ada di `db/`.

```bash
git clone https://github.com/iamdzakiy/YogaMoms.git && cd YogaMoms
gunzip -k db/amr_kp.sqlite.gz                          # menghasilkan db/amr_kp.sqlite
pip install pandas numpy scipy scikit-learn matplotlib
python3 tools/run_sql.py db/amr_kp.sqlite              # view, tabel ringkasan, QC; ekspor CSV ke output/
mkdir -p output/laporan figures/laporan
python3 tools/analisis_laporan/analysis.py            # Fisher, OR, Mantel-Haenszel, tren, sens/spes
python3 tools/analisis_laporan/analysis2.py            # bias anotasi, random forest (66 model, beberapa menit)
python3 tools/analisis_laporan/analysis3.py            # prevalensi per periode dan tahun
python3 tools/analisis_laporan/mk_gambar.py            # 15 gambar ke figures/laporan/
(cd tools/klaster_pcoa && AMR_DB=../../db/amr_kp.sqlite python3 run.py)   # PCoA dan klaster Ward (opsional)
Rscript R/06_analisis.R                                # versi R: Fisher, tren, fenotipe -> output/*.csv
```

Urutan penting: `analysis.py` menulis `output/laporan/res.json`, yang dibaca dan diperluas oleh `analysis2.py`, dan keduanya (bersama `analysis3.py`) harus selesai sebelum `mk_gambar.py`. Skrip klaster ditulis untuk dijalankan dari foldernya sendiri karena menulis `clusters.csv` dan `stats.json` di folder kerja.

### Jalur B: dari API (data baru)

```bash
bash cli/explore_apis.sh        # uji endpoint dan catat numFound
Rscript R/run_all.R             # 01 BV-BRC, 02 BioSample, 03 UniProt+PubMed, 04 bersihkan+SQLite, 05 data latih, 06 analisis, 07 random forest
bash cli/run_pipeline.sh sql    # jalankan ulang lapisan SQL
```

`Rscript R/run_all.R --skip-fetch` memakai `data/csv/raw_*.csv` yang sudah ada. Hasil jalur B tidak akan identik dengan laporan karena BV-BRC dan NCBI terus diperbarui; itulah sebabnya tiap permintaan dicatat (tanggal, jam, kode HTTP, jumlah baris) di tabel `etl_log`. `make help` menampilkan semua target Makefile.

## Konfigurasi akuisisi (`CFG` di `R/00_setup.R`)

Semua parameter akuisisi ada di satu daftar supaya ukuran sampel dan sumber anotasi bisa diubah tanpa menyentuh kode analisis.

| Parameter | Nilai | Arti |
|---|---|---|
| `seed` | 42 | benih acak |
| `taxon_id` | 573 | ID takson NCBI *K. pneumoniae*; filter spesies BV-BRC |
| `max_genomes` | 8000 | batas subset; tidak tercapai (5.643 genom memenuhi syarat), jadi tidak ada pengambilan sampel acak |
| `year_min`, `year_max` | 2010, tahun berjalan | isolat di luar rentang dibuang; data terbaru bertahun 2025 |
| `sea_semua_fenotipe` | TRUE | isolat Asia Tenggara ikut walau tanpa panel laboratorium |
| `only_lab_phenotype` | TRUE | genom dunia hanya yang berpanel resistensi laboratorium |
| `halaman`, `batch_size` | 5000, 150 | baris per permintaan, jumlah `genome_id` per kueri |
| `amr_source` | "CARD" | sumber anotasi gen di BV-BRC |
| `req_per_detik` | 3 | batas laju; gagal diulang sampai 5 kali (jeda awal 2 detik, maksimum 60 detik), kecuali HTTP 400, 401, 403, 404 |

Hasil akuisisi pada 1 Desember 2026 (20.14–20.34 WIB): 361 permintaan, seluruhnya HTTP 200 (BV-BRC 222, NCBI 139), 915.668 baris mentah dari BV-BRC dan 5.597 catatan BioSample. UniProt dan PubMed dijalankan terpisah pada 3 Desember 2026 (`R/03`): 27 permintaan UniProt (seluruhnya HTTP 200) menghasilkan 1.820 entri protein dari 27 famili gen (30 Swiss-Prot, 587 dari *K. pneumoniae*), dan 204 kueri PubMed (12 famili × 17 tahun, 2010–2026) menghitung 16.781 artikel. Kedua hasil itu dimuat ke `uniprot_protein` dan `pubmed_trend`; permintaan UniProt dan kueri PubMed tidak tercatat di `etl_log`, yang tetap berisi 361 permintaan BV-BRC dan NCBI.

## Tahap dan berkas

| Tahap | Berkas | Keluaran |
|---|---|---|
| 0. Setup | `rmd/00_setup.Rmd` → `R/00_setup.R` | `CFG`, `api_get()` (retry, jeda, log), `famili_gen()` (alel → famili), `simpan_mentah()` |
| 1. BV-BRC | `01_bvbrc` | `raw_genome`, `raw_genome_amr`, `raw_sp_gene`; NDJSON di `data/raw/` |
| 2. BioSample | `02_biosample` | `raw_biosample` (XML → tabel) |
| 3. UniProt, PubMed | `03_uniprot_pubmed` | `data/csv/clean_uniprot_protein.csv` (1.820 entri), `clean_pubmed_trend.csv` (204 baris) |
| 4. Bersihkan dan muat | `04_bersihkan_sqlite` | `data/csv/clean_*.csv` dan `db/amr_kp.sqlite` |
| 5. Data latih | `05_data_latih` | `output/ml/` (lihat tahap ML di bawah) |
| 6. Analisis | `06_analisis` | `output/fisher_sea_vs_world.csv`, `tren_regresi_logistik.csv`, `veracity_lab_vs_komputasi.csv`, grafik |
| 7. Random forest | `07_machine_learning` | metrik dan importansi gen |

Skrip `R/*.R` dibuat dari `rmd/*.Rmd` dengan `python3 tools/purl.py` (atau `source("tools/purl.R")`). Ubah `.Rmd`, lalu buat ulang skrip R; jangan sebaliknya.

Pembersihan (tahap 4) menyeragamkan nama negara (misalnya Viet Nam menjadi Vietnam) dan memetakannya ke area lewat `region_map` (51 negara), mengambil tahun dari `collection_year`, menormalkan tipe MLST, mengkodekan fenotipe R/I/S, membuang baris tanpa `genome_id`, dan memetakan simbol gen CARD ke 583 famili. Bila negara atau tahun kosong di BV-BRC, nilai diisi dari BioSample dan asalnya dicatat di `meta_country_source`.

## Basis data

SQLite dengan `PRAGMA foreign_keys=ON`: 10 tabel dasar, 6 tabel ringkasan, dan 7 view.

| Tabel | Kunci utama | Kunci asing | Baris |
|---|---|---|---|
| `region_map` | country | | 51 |
| `antibiotic_ref` | antibiotic | | 45 |
| `gene_family_ref` | gene_family | | 583 |
| `biosample` | biosample_accession | | 5.597 |
| `genome` | genome_id | country, biosample_accession | 5.643 |
| `genome_amr` | amr_row_id | genome_id | 340.971 |
| `amr_gene_hit` | hit_id | genome_id, gene_family | 205.894 |
| `uniprot_protein` | uniprot_id | gene_family | 1.820 |
| `pubmed_trend` | gene_family, year | gene_family | 204 |
| `etl_log` | | | 361 |

**View:** `v_isolate` (satu baris per isolat: area, periode, jumlah famili gen, status MDR), `v_gene_presence`, `v_class_status` (R/I/S per isolat dan kelas obat), `v_resistance_profile`, `v_carbapenem_status`, `v_annot_depth`, dan `qc_pemeriksaan`.

**Tabel ringkasan** (dibuat `sql/04_summary_tables.sql`): `summary_gene_overall`, `summary_gene_overall_seragam`, `summary_gene_area_period`, `summary_class_area_period`, `summary_klon`, `summary_tahun`.

**Kontrol kualitas** (`qc_pemeriksaan`, 11 pemeriksaan; nilai 0 berarti lolos): tidak ada hit gen atau fenotipe tanpa genom induk, tidak ada hit ganda, tidak ada tahun di luar 1950–2035, tidak ada identitas gen di luar 0–100, dan semua isolat punya negara dan tahun. Dua temuan perlu dicatat: 2.971 isolat tidak punya satu pun baris anotasi gen (hanya 37,6% genom dunia beranotasi), dan kedalaman anotasi berbeda antarisolat (median 79,5 famili di Asia Tenggara, 72 di dunia).

**Query analisis** (`sql/03_queries_db4s.sql` dan `sql/06_analisis_lanjut.sql`, 41 query): pemeriksaan data, gen tersering, Asia Tenggara vs dunia, tren, fenotipe per kelas, ko-okurensi gen (self-join), sensitivitas dan spesifisitas, fungsi jendela (`RANK`, `LAG`, `FIRST_VALUE`), CTE rekursif, `EXCEPT`, tabel pivot, dan kamus data dari `PRAGMA`. Urutan menjalankan bila muncul `no such table` atau `no such view`: 01 → muat data (`R/04`) → 02 → 04 → 05 → baru 03 dan 06. Setiap berkas diawali `DROP ... IF EXISTS` sehingga aman diulang. `python3 tools/run_queries.py db/amr_kp.sqlite output/queries` menyimpan tiap query sebagai satu CSV.

## Definisi operasional

| Istilah | Definisi |
|---|---|
| Gen hadir | Sedikitnya satu baris anotasi CARD pada famili itu. Penyebut prevalensi = isolat beranotasi (punya sedikitnya satu baris gen) |
| Famili terkurasi | 27 famili yang punya kelas obat; 6 di antaranya karbapenemase (KPC, NDM, VIM, IMP, OXA-48-like, GES). Famili lain hanya dihitung kehadirannya |
| Resisten per kelas | Sedikitnya satu antibiotik di kelas itu berfenotipe R (bukti laboratorium); I tidak dihitung R |
| MDR | Resisten pada sedikitnya 3 kelas, dari sedikitnya 3 kelas yang diuji |
| Area | Asia Tenggara (9 negara) atau dunia (42 negara lain), dari `region_map` |
| Periode | 2010–2014, 2015–2019, 2020–2025, dari `collection_year` |
| Kedalaman anotasi | Jumlah famili gen per isolat; ambang 40 dan 60 famili |
| Dedup. klon | Satu isolat per kombinasi ST, negara, dan tahun |
| Bukti fenotipe | Analisis utama memakai uji laboratorium (80.074 baris); prediksi komputasi BV-BRC (260.897 baris) hanya pembanding |

## Analisis statistik dan random forest

Perbandingan Asia Tenggara dan dunia memakai tabel 2×2 per famili, uji Fisher dua sisi, rasio odds dengan selang Woolf, dan koreksi Benjamini–Hochberg (q < 0,05). Karena kedua wilayah berasal dari periode berbeda, OR dihitung juga terstrata dengan Mantel–Haenszel. Temuan diuji pada lima analisis: (a) semua isolat beranotasi, (b) Mantel–Haenszel per periode, (c) dunia dibatasi 2015–2019, (d) deduplikasi klon, (e) isolat beranotasi dalam (sedikitnya 60 famili).

Random forest (500 pohon, daun minimal 2 isolat, bobot kelas seimbang) memakai 250 famili gen sebagai fitur (ada pada sedikitnya 10 isolat beranotasi) dan label R/S per kelas obat (sefalosporin, fluorokuinolon, aminoglikosida, karbapenem) atau MDR. Tiga pembagian: acak 70/30 (benih 42), temporal (latih ≤ 2014, uji ≥ 2015; batas 2014 dipilih karena hanya 129 genom dunia bertahun 2018 atau lebih), dan geografis (latih dunia, uji Asia Tenggara). Skenario A memakai semua famili; skenario B membuang famili terkurasi kelas sasaran. Ambang keputusan dipilih dari OOB data latih (Youden), selang AUC dari bootstrap 500 kali, dan gen penentu dari importansi permutasi (10 ulangan, AUC).

Data latih dan uji untuk model di luar skrip laporan dibuat dengan `python3 tools/export_train.py db/amr_kp.sqlite output/ml`: satu baris per isolat, fitur `g_<famili>` (0/1), label `y`. Melatih sepasang berkas: `python3 tools/train_demo.py output/ml cephalosporin A acak`; semua pasangan sekaligus: `python3 tools/train_all.py output/ml`.

## Dashboard Shiny

`Rscript -e 'shiny::runApp("shiny")'` (atau `make app`). Tab: Ringkasan, Prevalensi gen, Tren, Fenotipe per kelas obat, Gen × antibiotik, Isolat, SQL editor (hanya `SELECT`), dan Sumber data (jejak `etl_log`). Filter: tahun, wilayah, dan MDR. Basis data dibaca dari `AMR_DB` (bawaan `db/amr_kp.sqlite`).

## Laporan

`report/AMR_Klebsiella_Project.Rmd` membaca basis data dan CSV di atas, lalu dapat di-knit ke HTML atau PDF (PDF memerlukan LaTeX, misalnya `tinytex::install_tinytex()`): `make report`. Dengan `refresh_data: false` knit tidak memanggil API.

## Pengujian

`python3 tests/mock_db.py` membuat `db/amr_kp_mock.sqlite` dari 3.000 isolat sintetis, dan `python3 tests/test_sql.py` menjalankan tiap query di `sql/03_queries_db4s.sql` terhadapnya (`make test`). Data sintetis hanya untuk menguji kode; semua angka di dalamnya rekaan dan tidak dipakai di laporan. Bila ingin menjalankan analisis R pada data sintetis: `AMR_DB=db/amr_kp_mock.sqlite`.

Status verifikasi: seluruh `sql/*.sql` dijalankan pada basis data asli dan data sintetis; analisis Python di `tools/` menghasilkan semua angka laporan; skrip R akuisisi (`R/01`, `R/02`, `R/03`) dijalankan pada data nyata. `R/07_machine_learning.R` belum diverifikasi pada data nyata.

## Keterbatasan

1. Sampel tidak acak: sekitar 75% isolat Asia Tenggara berasal dari Thailand, hanya 15 genom dari Indonesia, dan 75,6% bertahun 2015–2019, sedangkan genom dunia didominasi Amerika Serikat dan 2010–2014. Genom publik cenderung berasal dari studi wabah, sehingga prevalensi karbapenemase kemungkinan lebih tinggi dari populasi klinis umum.
2. Isolat tidak independen. Klon seperti ST16, ST147, ST11, dan ST258 membawa gen yang sama; hanya deduplikasi sederhana yang diterapkan dan tidak ada penyesuaian untuk studi atau negara, sehingga OR bersifat deskriptif.
3. Anotasi gen tersedia untuk 47,4% genom dan kedalamannya berbeda antarisolat. Sensitivitas gen terhadap fenotipe karena itu diremehkan pada isolat beranotasi dangkal, dan 556 dari 583 famili tidak punya kelas obat sehingga tidak masuk analisis per kelas.
4. Isolat Asia Tenggara berfenotipe laboratorium sedikit (48–120 per kelas); selang kepercayaannya lebar dan beberapa perbandingan (misalnya polimiksin, n = 11) tidak dapat ditafsirkan.
5. Kehadiran gen tidak sama dengan ekspresi. Mutasi kromosom (gyrA, parC, mgrB) dan lokasi plasmid tidak tertangkap oleh hitungan famili.
6. Random forest hanya memakai kehadiran gen, importansi permutasi tidak menunjukkan sebab-akibat, dan kinerja geografis tidak stabil.
7. UniProt dan PubMed hanya pelengkap. Jumlah entri UniProt dan jumlah artikel PubMed mencerminkan minat riset, bukan prevalensi (korelasi Spearman antara jumlah artikel dan prevalensi: rho 0,22, p = 0,48), dan hitungan PubMed berbasis istilah pencarian sehingga memuat artikel yang tidak relevan.

## Masalah yang sering muncul

| Gejala | Penyebab dan perbaikan |
|---|---|
| Genom terunduh bukan *Klebsiella* | Filter RQL salah; skrip berhenti sendiri dengan pesan jelas. Periksa `rql_semua` di `rmd/01_bvbrc.Rmd` |
| HTTP 429 atau 5xx | Retry bertingkat sudah ada. Turunkan `req_per_detik` di `CFG` |
| Semua fenotipe `Unknown` atau kolom `evidence` kosong | Nama field berubah di BV-BRC. Periksa bagian 1d `cli/explore_apis.sh`; resistensi hanya memakai bukti `Laboratory` |
| Isolat Asia Tenggara terlalu sedikit | Naikkan `max_genomes` atau setel `only_lab_phenotype = FALSE`, lalu tulis keterbatasannya |
| Antibiotik atau famili gen tanpa kelas obat | Tambahkan baris di `ref/antibiotic_ref.csv` atau `ref/gene_family_ref.csv` (dan pola di `ATURAN_FAMILI` pada `rmd/00_setup.Rmd`), lalu `python3 tools/purl.py` dan ulangi `R/04` |
| Galat foreign key saat memuat database | Cari nilai tanpa induk di `data/csv/clean_*.csv` |
| `no such table` atau `no such view` | Urutan SQL salah; lihat bagian Basis data |

## Sumber data

BV-BRC (genome, genome_amr, sp_gene; anotasi gen dari CARD) dan NCBI BioSample (metadata sampel) lewat REST API publik tanpa kunci wajib. Repositori ini belum memuat berkas lisensi kode; data mengikuti ketentuan penggunaan BV-BRC dan NCBI.

---

# Rumus, sintaks, dan keluaran

Bagian ini menjelaskan tiap rumus yang dipakai di laporan: rumusnya, sintaks yang menghitungnya (SQL, R, atau Python), keluaran yang muncul, dan apa yang diubah bila analisis ingin diulang atau divariasikan. Semua angka contoh berasal dari data nyata di repositori ini (5.643 genom *K. pneumoniae*; 892 isolat Asia Tenggara dan 1.780 isolat dunia yang beranotasi gen).

**Dua implementasi, angka sedikit berbeda.** Angka di laporan dihitung dengan Python (`tools/analisis_laporan/`). Skrip R (`R/06_analisis.R`, `R/07_machine_learning.R`) memakai fungsi bawaan R dan menulis CSV ke `output/`. Perbedaannya wajar dan dijelaskan di tiap rumus (misalnya OR NDM 7,80 di laporan vs 7,83 dari `fisher.test`).

**Yang menentukan hasil sama persis:** berkas basis data yang sama, benih acak 42 (`random_state=42`, `set.seed(42)`), versi paket (`scikit-learn`, `randomForest`), dan parameter berikut yang semuanya tertulis di kode: ambang minimum isolat (`k_all >= 20` di R, `>= 10` isolat untuk fitur RF), batas tahun temporal (`collection_year <= 2014`), ambang kedalaman anotasi (40 dan 60 famili), dan jumlah pohon (500).

### 1. Prevalensi

**Rumus:** prevalensi = k / n × 100%. k = isolat beranotasi yang membawa famili gen, n = isolat beranotasi di kelompok itu.

**SQL (SQLite):**
```sql
SELECT i.area,
       COUNT(DISTINCT i.genome_id) AS n_beranotasi,
       COUNT(DISTINCT CASE WHEN p.gene_family='NDM' THEN i.genome_id END) AS k_ndm,
       ROUND(100.0*COUNT(DISTINCT CASE WHEN p.gene_family='NDM' THEN i.genome_id END)
                  /COUNT(DISTINCT i.genome_id),1) AS prev_pct
FROM v_isolate i LEFT JOIN v_gene_presence p ON p.genome_id=i.genome_id
WHERE i.n_gene_families>0          -- penyebut hanya isolat beranotasi
GROUP BY i.area;                   -- satu baris keluaran per wilayah
```
**Keluaran nyata:**

| area | n_beranotasi | k_ndm | prev_pct |
|---|---|---|---|
| Rest of world | 1780 | 79 | 4.4 |
| Southeast Asia | 892 | 238 | 26.7 |

**Mengapa sintaksnya begitu.** `WHERE i.n_gene_families>0` membuang 2.971 genom tanpa anotasi dari penyebut (tanpa itu prevalensi dunia terlihat jauh lebih kecil). `LEFT JOIN` menjaga isolat yang tidak membawa NDM tetap terhitung di penyebut. `COUNT(DISTINCT ...)` mencegah isolat dengan beberapa hit NDM terhitung dobel. `GROUP BY i.area` melipat baris isolat menjadi satu baris per wilayah. `CASE WHEN ... END` membuat hitungan bersyarat: hanya isolat NDM yang dihitung.

**Yang diubah:** `'NDM'` diganti famili lain; hapus `WHERE` untuk melihat efek penyebut; ganti `i.area` dengan `i.period` untuk per periode. Versi siap pakai: tabel `summary_gene_overall` (per wilayah) dan `summary_gene_area_period` (per wilayah dan periode) dari `sql/04_summary_tables.sql`.

```sql
SELECT gene_family, prev_sea_pct, prev_world_pct FROM summary_gene_overall WHERE gene_family IN ('NDM','KPC','CTX-M');
-- CTX-M 54.7 | 40.3 ;  KPC 6.7 | 20.6 ;  NDM 26.7 | 4.4
```

**Pola `GROUP BY ... COUNT(*)`** (gen terbanyak): `SELECT gene_family, COUNT(*) AS n_isolat FROM v_gene_presence GROUP BY gene_family ORDER BY n_isolat DESC LIMIT 5;` memberi UHPT 2555, PARC 2553, EMRB 2543, CRP 2516, GYRB 2514. `GROUP BY` mengelompokkan baris bernilai `gene_family` sama; `COUNT(*)` menghitung baris tiap kelompok; `ORDER BY ... DESC LIMIT 5` mengambil lima teratas.

### 2. Selang Wilson

**Rumus:** (p̂ + z²/2n ± z·√(p̂(1−p̂)/n + z²/4n²)) / (1 + z²/n), z = 1,96.

**Python** (`analysis.py`): `wilson(k,n,z=1.96)` mengembalikan (batas bawah %, batas atas %). **R:** `binom::binom.confint(k, n, methods="wilson")` atau `prop.test(k, n, correct=FALSE)$conf.int` (identik dengan Wilson tanpa koreksi kontinuitas).

**Keluaran:** `wilson(10, 46)` menghasilkan (12,3; 35,6), yaitu sensitivitas karbapenem Asia Tenggara 21,7% dengan IK 95% 12,3–35,6%. **Yang diubah:** `z=1.645` untuk IK 90%, `z=2.576` untuk 99%.

### 3. Rasio odds, selang Woolf, dan uji Fisher

**Rumus:** OR = (a·d)/(b·c); SE(ln OR) = √(1/a+1/b+1/c+1/d); IK = exp(ln OR ± 1,96·SE). a,b = Asia Tenggara membawa/tidak; c,d = dunia membawa/tidak.

**Python** (`analysis.py`):
```python
def orci(a,b,c_,d):                       # koreksi Haldane-Anscombe: +0,5 di setiap sel
    A,B,C,D=[x+0.5 for x in (a,b,c_,d)]
    o=A*D/(B*C); se=math.sqrt(1/A+1/B+1/C+1/D)
    return o, o*math.exp(-1.96*se), o*math.exp(1.96*se)
p = scipy.stats.fisher_exact([[a,b],[c_,d]])[1]   # uji Fisher dua sisi
```
**R** (`R/06_analisis.R`):
```r
f <- fisher.test(matrix(c(k_sea, n_sea-k_sea, k_world, n_world-k_world), nrow=2, byrow=TRUE))
f$estimate; f$conf.int; f$p.value        # OR, IK 95%, nilai p
```
**Keluaran NDM (a=238, b=654, c=79, d=1701):**

| Implementasi | OR | IK 95% | Catatan |
|---|---|---|---|
| Python `orci` (laporan, Tabel 8) | 7,80 | 5,96–10,21 | +0,5 pada semua sel; selang Woolf |
| R `fisher.test` (`output/fisher_sea_vs_world.csv`) | 7,83 | 5,94–10,40 | OR kondisional (MLE); selang eksak |
| OR mentah a·d/(b·c) | 7,84 | – | tanpa koreksi |

Ketiganya sama kesimpulannya: gen NDM sekitar 7–8 kali lebih mungkin di Asia Tenggara, selang tidak memuat 1, p < 0,001. **Yang diubah:** mengganti `+0.5` dengan `0` (hasilnya tak terhingga bila ada sel nol, seperti mcr-1: Python memberi OR 173,6 dengan koreksi); mengganti `alternative="greater"` pada `fisher.test` bila hipotesisnya satu arah.

### 4. Koreksi Benjamini–Hochberg (BH)

**Rumus:** q₍ᵢ₎ = min over j ≥ i dari (m/j)·p₍ⱼ₎, p diurutkan menaik, m = jumlah uji (219 famili).

**R:** `p.adjust(p, "BH")`. **Python** (`analysis.py`, fungsi `bh`): mengurutkan p, mengalikan p dengan m/peringkat, lalu `np.minimum.accumulate` dari belakang agar q monoton. **Keluaran:** kolom `p_adj` di `output/fisher_sea_vs_world.csv` dan `q` di `output/laporan/t_screen.csv`; kolom `signifikan`/`sig` benar bila q < 0,05 (178 dari 219 famili). **Yang diubah:** ambang 0,05, `"bonferroni"` untuk koreksi yang lebih ketat, atau syarat `k_all >= 20` yang menentukan m.

### 5. Mantel–Haenszel (MH)

**Rumus:** OR_MH = Σ(aᵢdᵢ/nᵢ) / Σ(bᵢcᵢ/nᵢ), sumasi per periode i (2010–14, 2015–19, 2020–25); varians ln OR_MH memakai Robins–Breslow–Greenland.

**Python:** fungsi `mh(f, mask)` di `analysis.py` mengakumulasi `R_`, `S_`, `PR`, `PS_`, `QS` per periode lalu `o=R_/S_` dan `v=PR/(2*R_**2)+PS_/(2*R_*S_)+QS/(2*S_**2)`. **R:** `mantelhaen.test(array_2x2xperiode)` memberi OR dan IK Mantel–Haenszel (selang Sato/Robins; hampir sama). **Keluaran:** `output/laporan/t_sens.csv`, kolom `OR_MH`, `lo1`, `hi1` (KPC: OR utama 0,28 menjadi 0,88). **Yang diubah:** pemotong periode `pd.cut(ann.collection_year,[2009,2014,2019,2100])`; ganti ke strata lain (negara, ST) bila ingin mengendalikan perancu lain.

### 6. Regresi logistik tren

**Model:** logit P(gen ada) = β₀ + β₁·tahun; OR per tahun = exp(β₁). Diselesaikan dengan IRLS: ulangi β ← β + (XᵀWX)⁻¹Xᵀ(y−p), W = p(1−p).

**R** (`R/06_analisis.R`):
```r
m1 <- glm(ada ~ tahun, data = dt, family = binomial)        # tren
m2 <- glm(ada ~ tahun * sea, data = dt, family = binomial)  # apakah laju beda di Asia Tenggara
exp(coef(m1)["tahun"])                                      # OR per tahun
```
**Python:** `irls(x,y)` mengembalikan β₁ dan galat bakunya (`cov=np.linalg.inv(H)`). **Keluaran NDM:** Asia Tenggara OR 1,155 per tahun (IK 1,087–1,226; q < 0,001), dunia 0,914 (0,817–1,023; q = 0,159) di `output/laporan/t_trend.csv`; versi R di `output/tren_regresi_logistik.csv`. **Yang diubah:** `tahun <- collection_year - 2010` menentukan titik nol intersep (tidak mengubah OR); tambah `+ I(tahun^2)` untuk tren non-monoton (NDM naik lalu turun).

### 7. Sensitivitas, spesifisitas, dan kedalaman anotasi

**Rumus:** sensitivitas = TP/(TP+FN); spesifisitas = TN/(TN+FP); PPV = TP/(TP+FP). Positif = gen kelas obat hadir; benar = resisten di laboratorium.

**SQL:**
```sql
WITH g AS (SELECT genome_id, MAX(gene_family IN ('KPC','NDM','VIM','IMP','OXA-48-LIKE')) AS has
           FROM v_gene_presence GROUP BY genome_id)
SELECT i.area,
  SUM(c.class_status='R' AND COALESCE(g.has,0)=1) AS tp, SUM(c.class_status='R' AND COALESCE(g.has,0)=0) AS fn,
  SUM(c.class_status='S' AND COALESCE(g.has,0)=1) AS fp, SUM(c.class_status='S' AND COALESCE(g.has,0)=0) AS tn
FROM v_class_status c JOIN v_isolate i USING(genome_id) LEFT JOIN g USING(genome_id)
WHERE c.drug_class='carbapenem' AND i.n_gene_families>0 AND c.class_status IN ('R','S')
GROUP BY i.area;
```
**Keluaran nyata:**

| area | tp | fn | fp | tn | sensitivitas | spesifisitas |
|---|---|---|---|---|---|---|
| Rest of world | 198 | 131 | 22 | 455 | 198/329 = 60,2% | 455/477 = 95,4% |
| Southeast Asia | 10 | 36 | 1 | 73 | 10/46 = 21,7% | 73/74 = 98,6% |

`MAX(gene_family IN (...))` per isolat bernilai 1 bila ada gen karbapenemase apa pun; `COALESCE(g.has,0)` memberi 0 untuk isolat tanpa gen itu. Kategori `I` (intermediate) dikeluarkan lewat `IN ('R','S')`. Versi Python dengan IK Wilson ada di `output/laporan/t_conc.csv`; menurut kedalaman anotasi di `t_class.csv`/`t_sens.csv` (kolom `min_famili` 0, 40, 60). **Yang diubah:** daftar gen di `IN (...)`, kelas obat di `c.drug_class`, dan `i.n_gene_families>=60` untuk subset anotasi dalam.

### 8. Random forest

**Konsep:** tiap pohon dilatih pada sampel bootstrap isolat dan hanya melihat sebagian fitur di tiap pemisahan; keputusan akhir adalah rata-rata suara 500 pohon. Pemisahan memilih fitur yang menurunkan **ketidakmurnian Gini** G = 1 − Σpₖ² (dua kelas seimbang: G = 0,5; murni: G = 0).

**Python** (`analysis2.py`, fungsi `run`):
```python
rf = RandomForestClassifier(n_estimators=500, min_samples_leaf=2, class_weight='balanced_subsample',
                            oob_score=True, random_state=42, n_jobs=-1).fit(X_train, y_train)
p   = rf.predict_proba(X_test)[:,1]          # peluang resisten per isolat uji
auc = roc_auc_score(y_test, p)               # AUC
th  = youden(y_train, rf.oob_decision_function_[:,1])   # ambang Youden dari out-of-bag
pi  = permutation_importance(rf, X_test, y_test, scoring='roc_auc', n_repeats=10, random_state=42)
```
**R** (`R/07_machine_learning.R`): `randomForest(x=Xtr, y=factor(ytr), ntree=500, nodesize=2, importance=TRUE)`; `pROC::roc()` untuk AUC. Hasil R bisa berbeda tipis dari Python karena pengacakan bootstrap dan pemilihan fitur berbeda.

**Arti tiap argumen:** `n_estimators=500` jumlah pohon (lebih banyak = lebih stabil, tidak overfit); `min_samples_leaf=2` daun minimal 2 isolat; `class_weight='balanced_subsample'` membobot kelas jarang agar tidak diabaikan; `oob_score=True` menilai tiap isolat dengan pohon yang tidak memakainya (validasi internal gratis); `random_state=42` mengunci hasil.

**Keluaran (karbapenem, skenario A; `output/laporan/t_rf.csv`):**

| Pembagian | n latih / uji | AUC (IK 95%) | AUC OOB | Sens. | Spes. |
|---|---|---|---|---|---|
| acak 70/30 | 648 / 278 | 0,955 (0,934–0,975) | 0,967 | 87,6% | 90,9% |
| temporal | 370 / 556 | 0,899 (0,860–0,933) | 0,979 | 85,0% | 85,3% |
| geografis | 806 / 120 | 0,838 (0,734–0,939) | 0,964 | 91,3% | 6,8% |

**AUC** = peluang model memberi skor lebih tinggi pada isolat resisten dibanding rentan (0,5 tebakan; 1,0 sempurna). **Importansi permutasi** = penurunan AUC data uji setelah kolom satu gen diacak (rata-rata 10 ulangan), tersimpan di `t_imp.csv` dengan persentase pembawa pada kelompok R vs S. **Skenario B** membuang famili kelas sasaran (`drop_B`) untuk menguji apakah model memakai gen pendamping.

**Yang diubah untuk variasi:** `test_size=0.3` (rasio pembagian); `meta.collection_year<=2014` (batas temporal); `feat_all` memakai ambang `P[f].sum()>=10` (jumlah fitur); `n_estimators`, `min_samples_leaf`, `random_state`; `n_repeats` untuk kestabilan importansi; target dalam `cl_names` (tambah kelas obat lain).

### 9. PCoA dan klaster Ward (`tools/klaster_pcoa/`)

**Rumus:** jarak Jaccard antarisolat d = 1 − |A∩B|/|A∪B| dari profil 19 famili gen perolehan; PCoA: B = −½·J·D²·J (J = I − 1/n), lalu eigendekomposisi dan koordinat = vektor eigen × √nilai eigen; klaster Ward pada 5 sumbu PCoA, k = 6; silhouette = (b − a)/max(a, b).

**Python:** `pdist(X,'jaccard')` → `squareform` → `pcoa(D)` (di `core.py`) → `linkage(pc[:,:5],'ward')` → `fcluster(Z,6,'maxclust')` → `silhouette_score(D,lab,metric='precomputed')`. **Keluaran:** `tools/klaster_pcoa/clusters.csv` (klaster tiap isolat), `stats.json` (silhouette 0,255; varians sumbu 1 = 35,7%, sumbu 2 = 9,2%), `figA.png`, `figB.png`. Silhouette 0,255 berarti struktur klaster lemah, jadi pembagian k = 6 bersifat deskriptif. **Yang diubah:** `K=6` jumlah klaster, `pc[:,:5]` jumlah sumbu, daftar `intr` (gen bawaan yang dibuang), dan ambang `M.sum(axis=0)>=10`.
