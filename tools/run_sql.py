#!/usr/bin/env python3
"""
tools/run_sql.py : jalankan ulang lapisan SQL tanpa perlu sqlite3 CLI (cocok untuk Windows).
  python3 tools/run_sql.py [db/amr_kp.sqlite]
Urutan: 02_views -> 04_summary_tables -> 05_qc_dan_sensitivitas, lalu ekspor CSV rangkuman, cek integritas, dan cetak QC.
Bila sebuah file gagal, pesan menyebut nama file, nomor statement, dan teks statement penyebabnya.
"""
import csv, os, sqlite3, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
db = sys.argv[1] if len(sys.argv) > 1 else os.environ.get("AMR_DB", str(ROOT / "db" / "amr_kp.sqlite"))
if not Path(db).exists(): sys.exit(f"Database tidak ditemukan: {db}. Jalankan R/04_bersihkan_sqlite.R dulu.")
con = sqlite3.connect(db); con.execute("PRAGMA foreign_keys = ON")
def statements(text):
    out, buf, q, i = [], [], False, 0
    while i < len(text):
        c = text[i]
        if c == "'": q = not q; buf.append(c)
        elif not q and text.startswith("--", i):
            while i < len(text) and text[i] != "\n": i += 1
            continue
        elif not q and c == ";": out.append("".join(buf).strip()); buf = []
        else: buf.append(c)
        i += 1
    out.append("".join(buf).strip()); return [s for s in out if s]
for f in ("02_views", "04_summary_tables", "05_qc_dan_sensitivitas"):
    st = statements((ROOT / "sql" / f"{f}.sql").read_text())
    for k, s in enumerate(st, 1):
        try: con.execute(s)
        except sqlite3.Error as e: sys.exit(f"GAGAL di sql/{f}.sql, statement {k}/{len(st)}: {e}\n--> {s[:300]}")
    con.commit(); print(f"ok  sql/{f}.sql ({len(st)} statement)")
out = ROOT / "output"; out.mkdir(exist_ok=True)
for t in ("summary_gene_overall", "summary_gene_area_period", "summary_class_area_period", "summary_gene_overall_seragam", "summary_klon", "summary_tahun"):
    cur = con.execute(f"SELECT * FROM {t}")
    with open(out / f"{t}.csv", "w", newline="") as fh:
        w = csv.writer(fh); w.writerow([d[0] for d in cur.description]); w.writerows(cur)
    print(f"csv output/{t}.csv")
print("integrity_check:", con.execute("PRAGMA integrity_check").fetchone()[0], "| pelanggaran FK:", len(con.execute("PRAGMA foreign_key_check").fetchall()))
for p, n in con.execute("SELECT pemeriksaan, n_masalah FROM qc_pemeriksaan"): print(f"  QC {n:>7}  {p}")
