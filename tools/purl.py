#!/usr/bin/env python3
"""
tools/purl.py : ubah rmd/*.Rmd menjadi skrip biasa R/*.R (gaya modul: "## 1.1 Judul ----").
Setara dengan knitr::purl, tetapi (a) judul bagian jadi header RStudio, (b) paragraf "Maksud: ..."
dijadikan komentar penjelas, (c) chunk dengan eval=<ekspresi> dibungkus if(<ekspresi>) { ... }.
Pakai:  python3 tools/purl.py        (atau di R:  source("tools/purl.R"))
"""
import re, sys, textwrap
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "R"


def purl(path: Path) -> str:
    txt = path.read_text()
    m = re.match(r"---\n(.*?)\n---\n", txt, re.S)
    head, body = (m.group(1), txt[m.end():]) if m else ("", txt)
    title = re.search(r'^title:\s*"?(.*?)"?\s*$', head, re.M).group(1)
    out = ["# " + "=" * 70, f"# {title}", f"# (dihasilkan dari rmd/{path.name}; edit file .Rmd lalu jalankan tools/purl.py)", "# " + "=" * 70, ""]
    lines = body.split("\n"); i = 0; para = []

    def flush_para():
        nonlocal para
        t = " ".join(para).strip()
        if t.startswith("Maksud"):
            out.extend("# " + w for w in textwrap.wrap(t, 88)); 
        para = []

    while i < len(lines):
        ln = lines[i]
        if ln.startswith("```{r"):
            flush_para()
            opts = ln[5:-1] if ln.endswith("}") else ln[5:]
            code = []; i += 1
            while not lines[i].startswith("```"):
                code.append(lines[i]); i += 1
            if "purl=FALSE" in opts.replace(" ", "") or "include=FALSE" in opts.replace(" ", ""):
                i += 1; continue
            ev = re.search(r"eval\s*=\s*(.+?)(?:,\s*\w+\s*=|$)", opts)
            cond = ev.group(1).strip() if ev else None
            if cond in ("FALSE", "F"):
                code = ["# " + c for c in code]; cond = None
            if cond and cond not in ("TRUE", "T"):
                out.append(f"if ({cond}) {{")
                out.extend(("  " + c) if c else c for c in code)
                out.append("}")
            else:
                out.extend(code)
            out.append("")
        elif ln.startswith("## "):
            flush_para()
            out.append(f"## {ln[3:].strip()} ----")
        elif ln.startswith("# "):
            flush_para()
        elif ln.strip() == "":
            flush_para()
        else:
            para.append(ln.strip())
        i += 1
    flush_para()
    return "\n".join(out).rstrip() + "\n"


def main():
    OUT.mkdir(exist_ok=True)
    for f in sorted((ROOT / "rmd").glob("[0-9][0-9]_*.Rmd")):
        target = OUT / (f.stem + ".R")
        target.write_text(purl(f))
        print("OK", target.relative_to(ROOT))


if __name__ == "__main__":
    sys.exit(main())
