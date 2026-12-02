#!/usr/bin/env python3
"""
tools/run_queries.py : jalankan SEMUA query di sql/03 dan sql/06, simpan tiap hasil sebagai satu CSV.
  python3 tools/run_queries.py db/amr_kp.sqlite output/queries
Berkas: Q01_....csv, Q02_....csv, dst. (nomor dan judul diambil dari komentar '--- Qn [T..] judul' di file SQL),
ditambah indeks_query.csv (nomor, judul, jumlah baris, nama berkas). Pastikan tools/run_sql.py sudah dijalankan lebih dulu.
"""
import sys, re, csv, sqlite3
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
db = sys.argv[1] if len(sys.argv) > 1 else "db/amr_kp.sqlite"
out = Path(sys.argv[2] if len(sys.argv) > 2 else "output/queries"); out.mkdir(parents=True, exist_ok=True)
con = sqlite3.connect(db)
txt = (ROOT/"sql"/"03_queries_db4s.sql").read_text() + "\n" + (ROOT/"sql"/"06_analisis_lanjut.sql").read_text()
indeks, gagal = [], 0
for b in [b.strip() for b in txt.split(";") if b.strip()]:
    lines = b.splitlines()
    judul = next((l for l in lines if l.startswith("---")), None)
    sql = "\n".join(l for l in lines if not l.strip().startswith("--"))
    if not judul or not sql.strip(): continue
    m = re.search(r"Q(\d+)", judul); no = int(m.group(1)) if m else len(indeks) + 1
    nama = f"Q{no:02d}_" + re.sub(r"[^a-z0-9]+", "_", re.sub(r"^-+\s*Q\d+\.?\s*(\[[^\]]*\])?", "", judul).lower())[:50].strip("_") + ".csv"
    try:
        cur = con.execute(sql); rows = cur.fetchall(); kol = [d[0] for d in cur.description]
    except Exception as e:
        print(f"GAGAL Q{no}: {e}"); gagal += 1; continue
    with open(out/nama, "w", newline="", encoding="utf-8") as f:
        w = csv.writer(f); w.writerow(kol); w.writerows(rows)
    indeks.append((no, judul.lstrip("- ").strip(), len(rows), nama))
indeks.sort()
with open(out/"indeks_query.csv", "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(["no", "judul", "n_baris", "berkas"]); w.writerows(indeks)
print(f"{len(indeks)} query disimpan di {out} | gagal: {gagal}")
sys.exit(1 if gagal else 0)
