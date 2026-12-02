# Panduan step-by-step: Gen resistensi antibiotik Klebsiella pneumoniae (SQL + CLI + R + machine learning)

> **Hasil nyata dan cara mereproduksi:** lihat bagian [Rumus, sintaks, keluaran, dan cara mereproduksi](#rumus-sintaks-keluaran-dan-cara-mereproduksi) di bagian bawah. Basis data asli ada di `db/amr_kp.sqlite.gz`, output di `output/`, gambar laporan di `figures/laporan/`.

**Pertanyaan riset (umum, semua kelas antibiotik):** gen resistensi apa yang paling sering muncul pada isolat *K. pneumoniae*, dan apakah polanya berbeda antara Asia Tenggara dan dunia serta antar-tahun?

Resistensi karbapenem, sefalosporin (ESBL), fluorokuinolon, aminoglikosida, dan seterusnya semuanya ikut dianalisis. Karbapenem tinggal satu kelas obat di antara kelas lain, dan tersedia sebagai subanalisis (view `v_carbapenem_status`).

## Gambaran alur

```
curl + jq (CLI)  ->  R (httr + jsonlite): paginasi, retry, throttle
        |                      |
        |                      +--> arsip mentah NDJSON (data/raw/, 1 dokumen per baris)
        v                      v
   uji endpoint        R: bersihkan + gabung  ->  SQLite (PK/FK, view)
                                                     |
                      DB Browser for SQLite  <-------+--> sqlite3 CLI
                                                     v
                      tabel rangkuman CSV  ->  R: Fisher, regresi, klaster, random forest  ->  Shiny, laporan
```

Tiga database publik lewat REST API: **BV-BRC** (genome, uji resistensi, gen AMR), **NCBI BioSample** (metadata sampel) dan **UniProt** (protein). PubMed bersifat opsional (tren publikasi).

Koreksi dari ide awal: gen AMR per isolat diambil dari koleksi `sp_gene` BV-BRC (sumber CARD), bukan dari NCBI Pathogen Detection lewat E-utilities, karena E-utilities tidak menyediakan hasil AMRFinderPlus.

## Isi folder dan cara membaca kodenya

| Folder / file | Isinya | Maksudnya |
|---|---|---|
| `rmd/00_setup.Rmd` ... `07_machine_learning.Rmd` | **R Markdown per proses**: penjelasan singkat + kode + hasil | Sumber utama. Tiap bagian berjudul "Maksud: ..." menjelaskan apa yang dikerjakan kodenya. Knit ke HTML untuk bahan belajar/laporan |
| `R/*.R` | skrip biasa gaya modul (`## 1.1 Judul ----`) | **Dihasilkan otomatis** dari `rmd/` (`python3 tools/purl.py` atau `source("tools/purl.R")`). Jangan diedit; edit `.Rmd` lalu buat ulang |
| `ref/gene_family_ref.csv`, `ref/antibiotic_ref.csv` | pengetahuan domain: famili gen dan kelas obatnya + kueri UniProt; antibiotik dan kelas obatnya | Tambah baris di sini, tidak perlu mengubah kode |
| `sql/01_schema` ... `06_analisis_lanjut` | skema, view, tabel rangkuman, kontrol kualitas (05), dan 41 query analisis (03 dan 06) | DB Browser for SQLite, `sqlite3`, atau `python3 tools/run_sql.py` |
| `tools/export_train.py`, `tools/train_demo.py` | ekspor data latih/uji dan contoh melatih model | Lihat Langkah 10 |
| `cli/explore_apis.sh`, `cli/run_pipeline.sh`, `Makefile` | uji API dengan curl + jq, dan jalankan pipeline dari terminal | Bagian CLI |
| `shiny/app.R`, `report/AMR_Klebsiella_Project.Rmd` | dashboard dan kerangka laporan PDF | Bonus dan deliverable |
| `tests/` | `mock_db.py` (data sintetis), `test_sql.py` | Uji kode tanpa API |

Urutan Rmd: `00` setup dan fungsi pembantu, `01` BV-BRC, `02` BioSample, `03` UniProt + PubMed, `04` bersihkan dan muat SQLite, `05` data latih dan uji ML, `06` analisis, `07` machine learning.

Konsep kode yang berulang (supaya mudah dibaca):
- `api_get()` = `GET` dengan retry otomatis, jeda antar-request, dan catatan ke log. Dipakai semua sumber.
- Loop `for` + `rbind` = mengambil data per halaman/batch lalu menumpuknya, seperti di modul praktikum.
- `famili_gen()` = melipat nama alel (`KPC-2`, `blaCTX-M-15`) menjadi famili (`KPC`, `CTX-M`), kunci penghubung ke UniProt.
- `simpan_mentah()` = menyimpan respons mentah ke arsip NDJSON (satu dokumen per baris) di `data/raw/`.
- `params$unduh_ulang` = saat knit, `FALSE` berarti memakai CSV yang sudah ada (tidak memanggil API lagi).

## Status pengujian (baca dulu)

- **Sudah dijalankan:** semua `sql/*.sql` di SQLite 3.53 dengan data sintetis. 18 query berjalan tanpa error, 0 masalah integritas. Aturan pemetaan gen ke famili diuji dengan padanan Python. Sintaks `.sh` dan `.js` lolos pemeriksaan, dan tanda kurung semua skrip R seimbang.
- **Sudah dijalankan pada data nyata (1 Des 2026):** akuisisi R (`R/01`, `R/02`) menghasilkan 361 permintaan HTTP 200, basis data `db/amr_kp.sqlite.gz`, dan CSV di `output/` (`fisher_sea_vs_world.csv`, `tren_regresi_logistik.csv`, dan lainnya). Angka laporan dihitung ulang dengan Python di `tools/analisis_laporan/` (hasil di `output/laporan/`). **Belum dijalankan:** UniProt dan PubMed (`R/03`), sehingga tabel `uniprot_protein` dan `pubmed_trend` kosong. Skrip `R/07_machine_learning.R` belum diverifikasi pada data nyata; model laporan memakai implementasi Python.
- **Asumsi yang harus diuji dengan curl dulu:** nama field dan sintaks BV-BRC (`antimicrobial_resistance_evidence`, `mlst`, nilai `evidence`, filter `sp_gene`), `sort(%2Bfield)`, dan semua kueri UniProt di `ref/gene_family_ref.csv` (yang untuk AAC, ANT, APH, RMT, QNR, SUL, DFR, TET, CAT paling tidak pasti). Pada percobaan awal, filter spesies BV-BRC pernah tidak terbaca dan mengembalikan seluruh tabel; kode sekarang berhenti sendiri bila itu terjadi.
- Data demo (`tests/mock_db.py`) **sintetis**: hanya untuk menguji kode, jangan dipakai di laporan.

## Langkah 0. Pasang perangkat

1. R (4.1 atau lebih baru) dan RStudio Desktop.
2. DB Browser for SQLite (sqlitebrowser.org), sebagai SQL editor grafis.
3. `sqlite3` CLI, `curl`, `jq`, dan `python3` untuk terminal. Di Windows pakai WSL atau Git Bash.
4. (Tidak perlu MongoDB: proyek ini hanya memakai SQLite.)
5. Opsional: API key NCBI gratis (menu Settings akun NCBI). Simpan di `~/.Renviron` sebagai `NCBI_API_KEY=xxxx`, restart R.
6. Isi email di `~/.Renviron` sebagai `PROJECT_CONTACT=emailkalian@students.itb.ac.id` (dipakai pada User-Agent supaya sopan terhadap server).

## Langkah 1. Siapkan proyek

1. Ekstrak folder, buka `amr_klebsiella.Rproj` di RStudio.
2. `source("R/00_install.R")` satu kali.
3. Semua skrip dijalankan dari folder root, bukan dari dalam `R/` atau `rmd/`.

## Langkah 2. Coba dulu tanpa API (mode demo)

1. Terminal: `python3 tests/mock_db.py` (membuat `db/amr_kp_mock.sqlite`, 3000 isolat sintetis).
2. Buka file itu di DB Browser for SQLite dan jalankan query `sql/03_queries_db4s.sql` satu per satu.
3. Analisis pada data demo: `Sys.setenv(AMR_DB = "db/amr_kp_mock.sqlite")`, lalu knit/jalankan `rmd/06_analisis.Rmd`, `rmd/07_machine_learning.Rmd`, atau `shiny::runApp("shiny")`.

## Langkah 3. Cek sintaks R

Buat skrip dari Rmd (`python3 tools/purl.py`), lalu di R console dari folder root:

```
for (f in list.files("R", pattern = "[.]R$", full.names = TRUE)) invisible(parse(f))
```

Perbaiki galat yang muncul, lalu jalankan Rmd satu per satu (jangan langsung `run_all`).

## Langkah 4. Uji API dengan CLI dan catat angka populasi

1. `bash cli/explore_apis.sh`.
2. Bagian 1a: semua contoh `genome_name` harus *Klebsiella pneumoniae*. Kalau bukan, perbaiki `rql_semua` di `rmd/01_bvbrc.Rmd`.
3. Bagian 1b bernilai 0: filter `antimicrobial_resistance_evidence` tidak cocok. Lihat daftar field di bagian 1c, sesuaikan, atau set `only_lab_phenotype = FALSE` di `CFG`.
4. Bagian 3a: jumlah entri UniProt per famili. Famili hasil 0 perlu kueri yang diperbaiki di `ref/gene_family_ref.csv`.
5. Catat `numFound`, jumlah BioSample dan total UniProt untuk slide Volume.

## Langkah 5. Unduh tiga sumber (Rmd `01` sampai `03`)

Knit atau jalankan berurutan: `01_bvbrc` (genome + uji resistensi + gen), `02_biosample`, `03_uniprot_pubmed`. Subset diatur lewat `max_genomes` di `CFG` (awal 4000; turunkan ke 500 untuk uji cepat). Semua isolat Asia Tenggara selalu diambil, sisanya sampel acak.

Hasil: `data/csv/raw_*.csv`, `data/csv/etl_log.csv` (jejak setiap request, bukti error handling), `output/volume_profile.csv` (populasi vs diunduh). Respons mentah diarsipkan di `data/raw/*.ndjson`. Elemen REST API tiap sumber (base URL, endpoint, parameter, metode, key, format, paginasi, rate limit) ada di tabel pada awal tiap Rmd.

## Langkah 6. Bersihkan dan muat ke SQLite (Rmd `04`)

Menyeragamkan nama negara, melengkapi negara/tahun dari BioSample bila BV-BRC kosong (asal nilai dicatat), mengubah alel menjadi famili gen, membersihkan massa UniProt, lalu membuat `db/amr_kp.sqlite` dari `sql/01_schema.sql`, view, dan tabel rangkuman. Output: `data/csv/clean_*.csv` dan tiga tabel rangkuman di `output/` (`summary_gene_overall`, `summary_gene_area_period`, `summary_class_area_period`).

## Langkah 7. Olah di SQL editor (DB Browser for SQLite)

1. Open Database, pilih `db/amr_kp.sqlite`. Tab Database Structure: lihat tabel, view, indeks, lalu gambar diagram PK/FK untuk laporan.
2. Tab Execute SQL: buka `sql/03_queries_db4s.sql`, blok satu query, Ctrl+Enter.
3. Urutan: Q1-Q4 memeriksa data; Q5-Q10 jawaban inti (gen tersering, Asia Tenggara vs dunia, tren, fenotipe); Q11-Q13 genotipe vs fenotipe, ko-okurens, heatmap; Q14-Q16 veracity, klon, integrasi 3 sumber; Q17-Q18 integritas dan performa.
4. Simpan hasil: Save the results view, Export to CSV. Ambil tangkapan layar untuk slide.
5. Terminal: `bash cli/run_pipeline.sh sql` (atau `python3 tools/run_sql.py`) menjalankan 02, 04, 05 berurutan, mengekspor CSV, dan mencetak hasil QC. Query lanjutan (window function, CTE rekursif, sensitivitas/spesifisitas) ada di `sql/06_analisis_lanjut.sql`.
6. **Urutan wajib bila terjadi error `no such table`/`no such view`:** 01 -> isi data (R/04) -> 02 -> 04 -> 05 -> baru 03 dan 06. Jalankan satu blok per kali dan perhatikan pesan error: nama tabel yang hilang menunjukkan file mana yang belum dijalankan.

## Langkah 8. Mengapa tidak memakai NoSQL, dan kapan sebaiknya memakainya

Proyek ini sengaja hanya memakai SQLite. Alasannya: (1) data hasil akhir berbentuk tabel dan saling berelasi (isolat, fenotipe, gen, protein), (2) pertanyaan inti memerlukan JOIN dan agregasi lintas tabel yang paling ringkas di SQL, (3) 4.000 genom dan sekitar 640 ribu baris muat dengan nyaman di satu berkas SQLite, dan (4) PK/FK menjaga integritas.

NoSQL (misalnya MongoDB) berguna bila: data semi-terstruktur dengan bentuk berbeda-beda per dokumen (JSON bersarang dari banyak API), skema sering berubah, volume tulis sangat besar dan perlu diskalakan ke banyak mesin, atau yang dicari adalah satu dokumen utuh per entitas. Contoh di proyek ini yang cocok untuk NoSQL bila diperluas: menyimpan respons mentah semua API apa adanya, menyimpan ribuan fitur genom per isolat yang berbeda-beda, atau melayani pencarian teks pada anotasi. Arsip NDJSON di `data/raw/` sudah berperan sebagai langkah pertama menuju itu, dan dapat diimpor ke MongoDB dengan `mongoimport` bila suatu saat dibutuhkan.

## Langkah 9a. Data latih dan data uji untuk machine learning (Rmd `05`)

1. `python3 tools/export_train.py db/amr_kp.sqlite output/ml` (atau knit `05_data_latih`) menulis `output/ml/data_latih_master.csv` dan pasangan `latih_*.csv`/`uji_*.csv`.
2. Satu baris = satu isolat. Fitur = kolom `g_<famili>` (0/1). Label = kolom `y` (1 resisten, 0 sensitif; isolat intermediate atau tidak diuji dibuang).
3. Pembagian: **acak** 70/30 dengan benih 42, **temporal** (latih tahun <= 2014, uji tahun >= 2015), dan **geografis** (latih dunia, uji Asia Tenggara). Skenario A memakai semua gen, skenario B membuang gen dari kelas obat yang diprediksi.
4. Latih: `python3 tools/train_demo.py output/ml cephalosporin A acak` (random forest). Ambang keputusan dipilih hanya dari data latih (OOB), data uji disentuh sekali untuk menghitung AUC, sensitivitas, dan spesifisitas.
5. Di R: `R/07_machine_learning.R` melakukan hal yang sama dengan `randomForest` dan `pROC`.

## Langkah 9. Analisis (Rmd `06`)

Gen tersering, Asia Tenggara vs dunia (Fisher + koreksi BH), tren antar-tahun (regresi logistik + uji beda laju di Asia Tenggara), fenotipe per kelas obat, heatmap gen x antibiotik, klaster dan PCoA profil gen, uji kualitas lab vs komputasi. Di akhir ada kerangka interpretasi biologis untuk diisi. Hasil: `figures/fig1-fig6` dan tabel di `output/`.

## Langkah 10. Machine learning (Rmd `07`)

Random forest (satu-satunya model) memprediksi resisten vs susceptible per kelas obat (dan MDR) dari profil gen, lalu ditafsirkan lewat importansi permutasi. Skenario A semua gen, skenario B tanpa gen kelas target. Validasi acak 70/30, temporal (latih <= 2014, uji >= 2015), dan geografis (latih dunia, uji Asia Tenggara). Laporkan AUC, sensitivitas, spesifisitas dan gen terpenting; jelaskan bahwa skenario A hampir pasti tinggi karena gen memang penyebab resistensi.

## Langkah 11. Dashboard Shiny (bonus)

`shiny::runApp("shiny")`: filter tahun, wilayah dan MDR; prevalensi gen, tren, fenotipe per kelas obat, heatmap, tabel isolat, SQL editor langsung (hanya SELECT) dan jejak `etl_log`.

## Langkah 12. Laporan PDF

Buka `report/AMR_Klebsiella_Project.Rmd`, isi nama dan NIM, lengkapi interpretasi, kesimpulan dan kontribusi. Knit ke PDF (butuh LaTeX, mis. `tinytex::install_tinytex()`); kalau bermasalah, knit ke HTML lalu cetak ke PDF. `refresh_data: false` supaya knit tidak mengunduh ulang.

## Langkah 13. Presentasi (sesuai rubrik)

1. Topik, bidang kesehatan, omik genomik, pertanyaan riset, paper acuan.
2. Karakteristik data (5V) dengan angka populasi dari `output/volume_profile.csv`.
3. Profil tiga database: pemilik, isi, format, cara akses, lisensi.
4. Arsitektur: skema tabel, kunci penghubung, elemen REST API.
5. Hasil: tabel rangkuman, 1-3 visualisasi, interpretasi.
6. Keterbatasan dan pengembangan.
7. Bonus: demo curl, SQL editor, Compass, Shiny.

## Pembagian kerja empat orang

- Anggota 1: `01_bvbrc` dan sampling, uji endpoint dengan CLI.
- Anggota 2: `02_biosample`, `03_uniprot_pubmed`, harmonisasi metadata (`04`).
- Anggota 3: skema SQL, semua query (`sql/03`, `sql/06`), kontrol kualitas (`sql/05`).
- Anggota 4: analisis (`06`), data latih (`05`), ML (`07`), laporan, Shiny, slide.
- Semua anggota harus bisa menjelaskan seluruh alur karena tanya jawab dinilai per individu.

## Jadwal sampai 3 Desember 2026

- 21-23 Nov: langkah 0-4, putuskan subset dan filter yang benar.
- 24-26 Nov: langkah 5-8, data dan database selesai.
- 27-30 Nov: langkah 9-10, grafik dan interpretasi.
- 1-2 Des: langkah 11-13, laporan, slide, latihan tanya jawab.
- 3 Des: kumpulkan laporan PDF, file `.Rmd`, file `.sql`, CSV rangkuman, dan presentasi.

## Masalah yang sering muncul

- Genome terunduh bukan Klebsiella: filter RQL salah; skrip berhenti sendiri dengan pesan jelas. Perbaiki `rql_semua`.
- HTTP 429 atau 5xx: sudah ada retry bertingkat. Turunkan `req_per_detik` di `CFG`.
- Kolom `evidence` kosong, semua fenotipe jadi Unknown: cek nama field di bagian 1d `explore_apis.sh`. Resistensi hanya memakai bukti Laboratory.
- Isolat Asia Tenggara terlalu sedikit: naikkan `max_genomes` atau set `only_lab_phenotype = FALSE`, tulis keterbatasannya.
- Antibiotik tanpa kelas obat (Q17 di SQL / pesan di Rmd 04): tambahkan ke `ref/antibiotic_ref.csv`, lalu ulangi `04`.
- Famili gen baru tanpa kelas obat: tambahkan baris di `ref/gene_family_ref.csv` dan pola di `ATURAN_FAMILI` (`rmd/00_setup.Rmd`), lalu `python3 tools/purl.py`.
- Error foreign key saat memuat database: lihat `data/csv/clean_*.csv` untuk nilai yang tidak punya induk.

---

# Rumus, sintaks, keluaran, dan cara mereproduksi

Bagian ini menjelaskan tiap rumus di laporan: **apa rumusnya, sintaks yang menghitungnya (SQL, R, atau Python), keluaran yang muncul, dan bagian mana yang diubah** bila ingin mengulang atau memvariasikan analisis. Semua angka contoh diambil dari data nyata di repo ini (5.643 genom K. pneumoniae; 892 isolat Asia Tenggara dan 1.780 isolat dunia beranotasi gen).

## A. Mereproduksi dari nol

```bash
git clone https://github.com/iamdzakiy/YogaMoms.git && cd YogaMoms
gunzip -k db/amr_kp.sqlite.gz                      # menghasilkan db/amr_kp.sqlite (basis data asli, 94 MB)
pip install pandas numpy scipy scikit-learn matplotlib
mkdir -p output/laporan figures/laporan && echo '{}' > output/laporan/res.json
python3 tools/analisis_laporan/analysis.py         # Fisher, OR, Mantel-Haenszel, tren, sens/spes
python3 tools/analisis_laporan/analysis2.py        # bias anotasi, kedalaman anotasi, random forest (66 model, beberapa menit)
python3 tools/analisis_laporan/analysis3.py        # prevalensi per periode dan tahun
python3 tools/analisis_laporan/mk_gambar.py        # 15 gambar ke figures/laporan/
AMR_DB=db/amr_kp.sqlite python3 tools/klaster_pcoa/run.py   # PCoA + klaster Ward (opsional)
```

Alur R (akuisisi dari API sampai analisis di R): `Rscript R/run_all.R` atau knit `rmd/00` sampai `rmd/07`. Akuisisi API **tidak bisa diulang persis** karena BV-BRC dan NCBI terus berubah; data tertanggal 1 Des 2026 sudah tersimpan di `db/amr_kp.sqlite.gz` dan `data/csv/`. Untuk mengulang analisis tanpa API, mulai dari basis data itu.

**Dua implementasi, angka sedikit berbeda.** Angka di laporan dihitung dengan Python (`tools/analisis_laporan/`). Skrip R (`R/06_analisis.R`, `R/07_machine_learning.R`) memakai fungsi bawaan R dan mengeluarkan CSV di `output/`. Perbedaannya wajar dan dijelaskan di tiap rumus di bawah (misalnya OR NDM: 7,80 di laporan vs 7,83 dari `fisher.test` R).

**Yang menentukan hasil sama persis:** benih acak 42 (`random_state=42`, `set.seed(42)`), versi paket (`scikit-learn`, `randomForest`), file basis data yang sama, dan parameter berikut (semua ada di kode, bukan tersembunyi): ambang prevalensi minimum (`k_all >= 20` di R, `>= 10` isolat untuk fitur RF), batas tahun (`collection_year <= 2014` untuk temporal), ambang kedalaman anotasi (40 dan 60 famili), dan jumlah pohon (500).

## B. Prevalensi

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

## C. Selang Wilson

**Rumus:** (p̂ + z²/2n ± z·√(p̂(1−p̂)/n + z²/4n²)) / (1 + z²/n), z = 1,96.

**Python** (`analysis.py`): `wilson(k,n,z=1.96)` mengembalikan (batas bawah %, batas atas %). **R:** `binom::binom.confint(k, n, methods="wilson")` atau `prop.test(k, n, correct=FALSE)$conf.int` (identik dengan Wilson tanpa koreksi kontinuitas).

**Keluaran:** `wilson(10, 46)` menghasilkan (12,3; 35,6), yaitu sensitivitas karbapenem Asia Tenggara 21,7% dengan IK 95% 12,3–35,6%. **Yang diubah:** `z=1.645` untuk IK 90%, `z=2.576` untuk 99%.

## D. Rasio odds, selang Woolf, dan uji Fisher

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

## E. Koreksi Benjamini–Hochberg (BH)

**Rumus:** q₍ᵢ₎ = min over j ≥ i dari (m/j)·p₍ⱼ₎, p diurutkan menaik, m = jumlah uji (219 famili).

**R:** `p.adjust(p, "BH")`. **Python** (`analysis.py`, fungsi `bh`): mengurutkan p, mengalikan p dengan m/peringkat, lalu `np.minimum.accumulate` dari belakang agar q monoton. **Keluaran:** kolom `p_adj` di `output/fisher_sea_vs_world.csv` dan `q` di `output/laporan/t_screen.csv`; kolom `signifikan`/`sig` benar bila q < 0,05 (178 dari 219 famili). **Yang diubah:** ambang 0,05, `"bonferroni"` untuk koreksi yang lebih ketat, atau syarat `k_all >= 20` yang menentukan m.

## F. Mantel–Haenszel (MH)

**Rumus:** OR_MH = Σ(aᵢdᵢ/nᵢ) / Σ(bᵢcᵢ/nᵢ), sumasi per periode i (2010–14, 2015–19, 2020–25); varians ln OR_MH memakai Robins–Breslow–Greenland.

**Python:** fungsi `mh(f, mask)` di `analysis.py` mengakumulasi `R_`, `S_`, `PR`, `PS_`, `QS` per periode lalu `o=R_/S_` dan `v=PR/(2*R_**2)+PS_/(2*R_*S_)+QS/(2*S_**2)`. **R:** `mantelhaen.test(array_2x2xperiode)` memberi OR dan IK Mantel–Haenszel (selang Sato/Robins; hampir sama). **Keluaran:** `output/laporan/t_sens.csv`, kolom `OR_MH`, `lo1`, `hi1` (KPC: OR utama 0,28 menjadi 0,88). **Yang diubah:** pemotong periode `pd.cut(ann.collection_year,[2009,2014,2019,2100])`; ganti ke strata lain (negara, ST) bila ingin mengendalikan perancu lain.

## G. Regresi logistik tren

**Model:** logit P(gen ada) = β₀ + β₁·tahun; OR per tahun = exp(β₁). Diselesaikan dengan IRLS: ulangi β ← β + (XᵀWX)⁻¹Xᵀ(y−p), W = p(1−p).

**R** (`R/06_analisis.R`):
```r
m1 <- glm(ada ~ tahun, data = dt, family = binomial)        # tren
m2 <- glm(ada ~ tahun * sea, data = dt, family = binomial)  # apakah laju beda di Asia Tenggara
exp(coef(m1)["tahun"])                                      # OR per tahun
```
**Python:** `irls(x,y)` mengembalikan β₁ dan galat bakunya (`cov=np.linalg.inv(H)`). **Keluaran NDM:** Asia Tenggara OR 1,155 per tahun (IK 1,087–1,226; q < 0,001), dunia 0,914 (0,817–1,023; q = 0,159) di `output/laporan/t_trend.csv`; versi R di `output/tren_regresi_logistik.csv`. **Yang diubah:** `tahun <- collection_year - 2010` menentukan titik nol intersep (tidak mengubah OR); tambah `+ I(tahun^2)` untuk tren non-monoton (NDM naik lalu turun).

## H. Sensitivitas, spesifisitas, dan kedalaman anotasi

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

## I. Random forest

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

## J. PCoA dan klaster Ward (`tools/klaster_pcoa/`)

**Rumus:** jarak Jaccard antarisolat d = 1 − |A∩B|/|A∪B| dari profil 19 famili gen perolehan; PCoA: B = −½·J·D²·J (J = I − 1/n), lalu eigendekomposisi dan koordinat = vektor eigen × √nilai eigen; klaster Ward pada 5 sumbu PCoA, k = 6; silhouette = (b − a)/max(a, b).

**Python:** `pdist(X,'jaccard')` → `squareform` → `pcoa(D)` (di `core.py`) → `linkage(pc[:,:5],'ward')` → `fcluster(Z,6,'maxclust')` → `silhouette_score(D,lab,metric='precomputed')`. **Keluaran:** `tools/klaster_pcoa/clusters.csv` (klaster tiap isolat), `stats.json` (silhouette 0,255; varians sumbu 1 = 35,7%, sumbu 2 = 9,2%), `figA.png`, `figB.png`. Silhouette 0,255 berarti struktur klaster lemah, jadi pembagian k = 6 bersifat deskriptif. **Yang diubah:** `K=6` jumlah klaster, `pc[:,:5]` jumlah sumbu, daftar `intr` (gen bawaan yang dibuang), dan ambang `M.sum(axis=0)>=10`.

> Catatan: `run.py` memakai huruf Poppins dari `/usr/share/fonts/truetype/google-fonts/`; hapus baris `fm.fontManager.addfont` dan `font.family` bila font itu tidak ada.
