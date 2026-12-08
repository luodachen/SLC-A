#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
00_prepare_external_raw.py — Build external validation inputs from raw GEO series matrices
(The only input: raw GEO downloads under raw_data/; no intermediate generated tables are read)

Outputs:
  runtime/01_data/external/GSE39279/GSE39279_series_matrix.txt.gz  (hard link to the raw data)
  runtime/01_data/external/GSE39279/gse39279_pheno.csv             (parsed from the raw series matrix header)
  runtime/01_data/external/GSE50660/GSE50660_beta_matrix.tsv.gz    (extracted from the raw series matrix table section)
  runtime/01_data/external/GSE50660/gse50660_pheno.csv             (parsed from the raw series matrix header)

Source (official GEO, unmodified series matrices; URLs are data strings, not translated):
  GSE39279 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE39nnn/GSE39279/matrix/GSE39279_series_matrix.txt.gz
  GSE50660 https://ftp.ncbi.nlm.nih.gov/geo/series/GSE50nnn/GSE50660/matrix/GSE50660_series_matrix.txt.gz

Usage:
  python 00_prepare_external_raw.py --raw-dir <A1/raw_data> --runtime <A1/runtime>
"""
import argparse
import collections
import csv
import gzip
import os
import shutil
import sys
from pathlib import Path


def hardlink_or_copy(src: Path, dst: Path):
    """Hard-link the raw file when possible (zero-copy); fall back to copying."""
    dst.parent.mkdir(parents=True, exist_ok=True)
    if dst.exists():
        return
    try:
        os.link(src, dst)
    except OSError:
        shutil.copy2(src, dst)


def parse_pheno(series_gz: Path, out_csv: Path, platform: str):
    """Read only the metadata header of the series matrix to parse sample phenotypes; do not load the methylation matrix."""
    acc, keys = [], collections.OrderedDict()
    with gzip.open(series_gz, "rt", encoding="utf-8", errors="replace") as fh:
        for i, line in enumerate(fh):
            line = line.rstrip("\n")
            if line.startswith("!Sample_geo_accession"):
                acc = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                parts = [x.strip().strip('"') for x in line.split("\t")[1:]]
                if not parts:
                    continue
                k = parts[0].split(":")[0].strip().lower()
                keys[k] = parts
            elif line.startswith("!Sample_source_name_ch1"):
                keys["source"] = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                keys["title"] = [x.strip().strip('"') for x in line.split("\t")[1:]]
            elif line.startswith("!series_matrix_table_begin"):
                break
            if i > 5000:
                break

    def val(field, i):
        v = keys.get(field, [None] * len(acc))[i]
        if v is None:
            return ""
        return v.split(":", 1)[1].strip() if ":" in v else v

    if platform == "GSE39279":
        cols = ["gsm", "title", "source", "nsclc_type", "stage", "smoker", "age",
                "gender", "curep_code", "tnm", "adjuvant"]
        with open(out_csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(cols)
            for i in range(len(acc)):
                w.writerow([acc[i], val("title", i), val("source", i),
                            val("nsclc type", i), val("stage", i), val("smoker", i),
                            val("age", i), val("gender", i), val("curep code", i),
                            val("tnm", i), val("adjuvant chemotherapy", i)])
    elif platform == "GSE50660":
        # Raw coding: 0=never, 1=former, 2=current (consistent with GEO sample metadata)
        cmap = {"0": "never", "1": "former", "2": "current"}
        with open(out_csv, "w", newline="", encoding="utf-8") as fh:
            w = csv.writer(fh)
            w.writerow(["gsm", "smoking", "age", "sex", "tissue"])
            for i in range(len(acc)):
                raw = val("smoking (0, 1 and 2, which represent never, former and current smokers)", i)
                if not raw:
                    for k in keys:
                        if k.startswith("smoking"):
                            raw = val(k, i)
                            break
                smoking = cmap.get(raw.strip(), raw.strip())
                sex = val("gender", i).strip().lower()
                tissue = val("tissue", i)
                w.writerow([acc[i], smoking, val("age", i), sex, tissue])
    else:
        raise ValueError("Unknown platform: " + platform)
    print("[OK] Phenotype written:", out_csv, "n=", len(acc))


def extract_beta_matrix(series_gz: Path, out_gz: Path):
    """Extract the beta matrix from the table section of the series matrix (streamed line by line to avoid loading the whole table into memory)."""
    out_gz.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    started = False
    with gzip.open(series_gz, "rt", encoding="utf-8", errors="replace") as src, \
         gzip.open(out_gz, "wt", encoding="utf-8", newline="") as dst:
        for line in src:
            if not started:
                if line.startswith("!series_matrix_table_begin"):
                    started = True
                continue
            if line.startswith("!series_matrix_table_end"):
                break
            # F6f expects an unquoted header: ID_REF<TAB>GSM...
            if n == 0:
                line = line.replace('"', "")
            dst.write(line if line.endswith("\n") else line + "\n")
            n += 1
    if n < 2:
        raise RuntimeError("No series matrix table found: " + str(series_gz))
    print("[OK] Beta matrix extracted:", out_gz, "lines=", n)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--raw-dir", required=True)
    ap.add_argument("--runtime", required=True)
    a = ap.parse_args()
    raw, rt = Path(a.raw_dir), Path(a.runtime)
    ext = rt / "01_data" / "external"

    g392 = raw / "GSE39279_series_matrix.txt.gz"
    g506 = raw / "GSE50660_series_matrix.txt.gz"
    for f in (g392, g506):
        if not f.exists():
            sys.exit("Missing raw file: " + str(f))

    d392 = ext / "GSE39279"
    d506 = ext / "GSE50660"
    hardlink_or_copy(g392, d392 / g392.name)
    hardlink_or_copy(g506, d506 / g506.name)
    parse_pheno(g392, d392 / "gse39279_pheno.csv", "GSE39279")
    extract_beta_matrix(g506, d506 / "GSE50660_beta_matrix.tsv.gz")
    parse_pheno(g506, d506 / "gse50660_pheno.csv", "GSE50660")
    print("[DONE] All external validation inputs built from raw data only")


if __name__ == "__main__":
    main()
