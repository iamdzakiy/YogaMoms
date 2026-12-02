#!/usr/bin/env python3
"""
tests/mock_db.py  --  membangun db/amr_kp_mock.sqlite dari DATA SINTETIS.

TUJUAN: menguji skema/view/query SQL, kode R (rmd/), dan app Shiny TANPA menunggu API.
JANGAN dipakai untuk hasil laporan: semua angka di sini rekaan.

Pakai:  python3 tests/mock_db.py            -> db/amr_kp_mock.sqlite
        AMR_DB=db/amr_kp_mock.sqlite Rscript R/06_analysis.R
"""
import csv, os, random, sqlite3, sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
DB = Path(os.environ.get("MOCK_DB", ROOT / "db" / "amr_kp_mock.sqlite"))
random.seed(7)

REGIONS = {
    "Southeast Asia": ["Indonesia", "Thailand", "Vietnam", "Malaysia", "Singapore", "Philippines"],
    "East Asia": ["China", "Japan", "South Korea", "Taiwan"],
    "South Asia": ["India", "Pakistan", "Bangladesh"],
    "Europe": ["United Kingdom", "Germany", "Italy", "Greece", "Spain", "France"],
    "North America": ["United States", "Canada"],
    "Latin America": ["Brazil", "Colombia", "Argentina"],
    "Africa": ["South Africa", "Kenya", "Egypt"],
    "Middle East": ["Israel", "Saudi Arabia"],
    "Oceania": ["Australia"],
}
# probabilitas dasar gen: (p_dunia, p_SEA, kenaikan per tahun sejak 2005)  -- REKAAN
GENES = {
    "SHV": (.85, .85, 0), "TEM": (.35, .40, 0), "OXA-OTHER": (.25, .30, .005), "CTX-M": (.20, .30, .02),
    "OQXA": (.80, .80, 0), "OQXB": (.80, .80, 0), "FOSA": (.80, .80, 0), "CMY": (.05, .06, .002), "DHA": (.04, .06, .002),
    "KPC": (.10, .04, .015), "NDM": (.03, .08, .008), "OXA-48-LIKE": (.04, .06, .006), "VIM": (.01, .01, 0),
    "IMP": (.005, .01, 0), "GES": (.005, .005, 0), "OMPK35": (.08, .10, .004), "OMPK36": (.10, .12, .005),
    "MGRB": (.04, .06, .004), "AAC": (.30, .35, .01), "ANT": (.25, .30, .005), "APH": (.25, .30, .005),
    "RMT": (.02, .05, .003), "QNR": (.12, .18, .008), "SUL": (.35, .45, .005), "DFR": (.25, .35, .004),
    "TET": (.20, .20, 0), "CAT": (.12, .15, 0),
}


def run_sql_text(con, txt):
    for stmt in [s.strip() for s in "\n".join(l.split("--")[0] for l in txt.splitlines()).split(";")]:
        if stmt:
            con.execute(stmt)


def main():
    DB.parent.mkdir(parents=True, exist_ok=True)
    if DB.exists():
        DB.unlink()
    con = sqlite3.connect(DB)
    con.execute("PRAGMA foreign_keys = ON")
    run_sql_text(con, (ROOT / "sql" / "01_schema.sql").read_text())

    ab_ref = list(csv.DictReader(open(ROOT / "ref" / "antibiotic_ref.csv")))
    gf_ref = list(csv.DictReader(open(ROOT / "ref" / "gene_family_ref.csv")))
    con.executemany("INSERT INTO antibiotic_ref VALUES (?,?)", [(r["antibiotic"], r["drug_class"]) for r in ab_ref])
    con.executemany("INSERT INTO gene_family_ref VALUES (?,?,?,?,?,?)",
                    [(r["gene_family"], r["ambler_class"] or None, int(r["carbapenemase"]), r["drug_class"],
                      r["pubmed_term"], r["uniprot_query"]) for r in gf_ref])
    fam_class = {r["gene_family"]: r["drug_class"] for r in gf_ref}
    class_abx = {}
    for r in ab_ref:
        class_abx.setdefault(r["drug_class"], []).append(r["antibiotic"])
    tested_abx = {"carbapenem": ["imipenem", "meropenem", "ertapenem"], "cephalosporin": ["ceftriaxone", "ceftazidime", "cefepime"],
                  "penicillin/BLI": ["ampicillin", "piperacillin/tazobactam"], "fluoroquinolone": ["ciprofloxacin", "levofloxacin"],
                  "aminoglycoside": ["gentamicin", "amikacin"], "polymyxin": ["colistin"], "tetracycline": ["tigecycline"],
                  "folate pathway inhibitor": ["trimethoprim/sulfamethoxazole"]}

    rows = [(c, r, 1 if r == "Southeast Asia" else 0) for r, cs in REGIONS.items() for c in cs]
    con.executemany("INSERT INTO region_map VALUES (?,?,?)", rows)
    countries = [c for c, _, _ in rows]
    weights = [(6 if c in REGIONS["Southeast Asia"] else 2 if c in ("United States", "China", "Italy", "India", "Greece") else 1)
               for c in countries]

    n = 3000
    bs, gen, amr, hits = [], [], [], []
    hit_id = amr_id = 0
    for i in range(n):
        gid = f"573.{10000 + i}"
        country = random.choices(countries, weights)[0] if random.random() > 0.08 else None
        year = random.choice(range(2005, 2025)) if random.random() > 0.05 else None
        is_sea = country in REGIONS["Southeast Asia"]
        yy = (year or 2015) - 2005
        fams = set()
        for g, (pw, ps, inc) in GENES.items():
            if random.random() < min(0.95, (ps if is_sea else pw) + inc * yy):
                fams.add(g)
        acc = f"SAMN{20000000 + i}"
        bs.append((acc, str(900000 + i), f"{country}: x" if country else None, str(year) if year else None,
                   "Homo sapiens", "blood", f"K{i}", 1))
        gen.append((gid, f"Klebsiella pneumoniae strain K{i}", acc, f"GCA_{i:09d}.1", "WGS",
                    random.choices(["ST258", "ST11", "ST147", "ST15", "ST307", "ST23", None], [5, 4, 3, 3, 2, 1, 3])[0],
                    country, country, year, random.choice(["Human", "Human", "Human", None]), "blood",
                    "Illumina", random.randint(5_200_000, 5_700_000), random.randint(30, 300),
                    "BV-BRC:isolation_country" if country else None, "BV-BRC" if year else None))
        if random.random() < 0.8:  # sebagian isolat punya panel lab; fenotipe mengikuti gen kelasnya
            for cls, abx in tested_abx.items():
                has = any(fam_class[f] == cls for f in fams)
                for ab in abx:
                    if random.random() < 0.85:
                        ph = "Resistant" if random.random() < (0.85 if has else 0.08) else "Susceptible"
                        amr_id += 1
                        amr.append((amr_id, gid, ab, ph, "Laboratory", "Broth microdilution", None, None, None, "CLSI"))
            if random.random() < 0.3:  # prediksi komputasi (sebagian salah)
                amr_id += 1
                has = any(fam_class[f] == "carbapenem" for f in fams)
                lab = "Resistant" if has else "Susceptible"
                ph = lab if random.random() < 0.9 else ("Susceptible" if has else "Resistant")
                amr.append((amr_id, gid, "meropenem", ph, "Computational", None, None, None, "AdaBoost", None))
        for f in sorted(fams):
            hit_id += 1
            hits.append((hit_id, gid, f"{f}-{random.randint(1, 20)}", f, "CARD", None, None, None,
                         round(random.uniform(95, 100), 1), 100.0, 100.0))

    con.executemany("INSERT INTO biosample VALUES (?,?,?,?,?,?,?,?)", bs)
    con.executemany("INSERT INTO genome VALUES (?,?,?,?,?,?,?,?,?,?,?,?,?,?,?,?)", gen)
    con.executemany("INSERT INTO genome_amr VALUES (?,?,?,?,?,?,?,?,?,?)", amr)
    con.executemany("INSERT INTO amr_gene_hit VALUES (?,?,?,?,?,?,?,?,?,?,?)", hits)

    up = []
    for r in gf_ref:
        fam = r["gene_family"]
        for j in range(random.randint(3, 12)):
            up.append((f"MOCK{len(up):04d}", fam, f"{fam}_{j}_MOCK", random.choice([0, 1]), f"bla{fam}",
                       f"Protein {fam} (mock)", "Klebsiella pneumoniae", random.randint(250, 320),
                       random.randint(27000, 35000), None, None, None))
    con.executemany("INSERT INTO uniprot_protein VALUES (?,?,?,?,?,?,?,?,?,?,?,?)", up)
    pm = [(r["gene_family"], y, random.randint(0, 60)) for r in gf_ref[:12] for y in range(2010, 2026)]
    con.executemany("INSERT INTO pubmed_trend VALUES (?,?,?)", pm)

    for f in ("02_views.sql", "04_summary_tables.sql"):
        run_sql_text(con, (ROOT / "sql" / f).read_text())
    con.commit()
    print(f"OK  -> {DB}  (genome={n}, amr={len(amr)}, hits={len(hits)})")
    con.close()


if __name__ == "__main__":
    sys.exit(main())
