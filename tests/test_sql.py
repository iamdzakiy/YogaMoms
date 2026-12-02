#!/usr/bin/env python3
"""Menjalankan SETIAP query di sql/03_queries_db4s.sql terhadap DB mock; gagal bila ada error / hasil kosong tak wajar."""
import os, sqlite3, sys
from pathlib import Path
ROOT = Path(__file__).resolve().parent.parent
db = os.environ.get("MOCK_DB", ROOT / "db" / "amr_kp_mock.sqlite")
con = sqlite3.connect(db); con.execute("PRAGMA foreign_keys = ON")
import shutil, tempfile
bad = 0
for f in ("02_views", "04_summary_tables", "05_qc_dan_sensitivitas"):
    try: con.executescript((ROOT / "sql" / f"{f}.sql").read_text()); print("OK  jalankan ulang", f)
    except Exception as e: print("ERR", f, e); bad += 1
txt = (ROOT / "sql" / "03_queries_db4s.sql").read_text() + "\n" + (ROOT / "sql" / "06_analisis_lanjut.sql").read_text()
for b in [b.strip() for b in txt.split(";") if b.strip()]:
    lines = b.splitlines()
    title = next((l for l in lines if l.startswith("---")), "(tanpa judul)")
    sql = "\n".join(l for l in lines if not l.strip().startswith("--"))
    if not sql.strip():
        continue
    try:
        rows = con.execute(sql).fetchall()
        print(f"OK  {len(rows):>4} baris | {title[:78]}")
        if not rows and "foreign_key" not in sql.lower() and "boleh kosong" not in title:
            print("    ^ HASIL KOSONG"); bad += 1
        if rows and any(k in title for k in ("Q5.", "Q6.", "Q10.", "Q11.", "Q15.", "Q16.")):
            print("     contoh:", rows[0])
    except Exception as e:
        print(f"ERR {title[:60]} -> {e}"); bad += 1
print("SELESAI, masalah =", bad)
sys.exit(1 if bad else 0)
