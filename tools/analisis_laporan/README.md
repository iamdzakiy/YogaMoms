# Analisis untuk laporan (data nyata)
Jalankan dari akar proyek, setelah db/amr_kp.sqlite terisi dan SQL 01-06 dijalankan:
  mkdir -p output/laporan figures/laporan
  echo '{}' > output/laporan/res.json
  python3 tools/analisis_laporan/analysis.py     # Fisher, OR, Mantel-Haenszel, tren, kelas obat, konkordansi, sensitivitas
  python3 tools/analisis_laporan/analysis2.py    # bias anotasi, kedalaman anotasi, random forest (seluruh skenario)
  python3 tools/analisis_laporan/analysis3.py    # prevalensi per periode dan tahun
  python3 tools/analisis_laporan/mk_gambar.py    # 15 gambar PNG ke figures/laporan/
Catatan: analysis2.py melatih 66 model random forest (500 pohon) dan memakan beberapa menit.
