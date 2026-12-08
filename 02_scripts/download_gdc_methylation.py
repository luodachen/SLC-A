#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
download_gdc_methylation.py — Download and merge TCGA 450K methylation beta values
================================================================================

Reproduces the raw input files `TCGA-LUAD.methylation450.tsv.gz` and
`TCGA-LUSC.methylation450.tsv.gz` that S02_build_dataset.R expects, **from the
official GDC data portal only** (no intermediate file is used).

Why a script instead of a plain URL?
    GDC does not expose a single "all samples in one matrix" file for 450K
    methylation. It stores one `*.methylation_array.sesame.level3betas.txt`
    per sample (~13 MB each, two columns: probe_id <TAB> beta). This script
    (1) lists those files via the GDC files API, (2) downloads each, and
    (3) merges them into one probe x sample matrix with the same header
    (`Composite Element REF <TAB> <sample_barcode>...`) and the same probe
    order (the Illumina HumanMethylation450 manifest order) that the original
    analysis used.

Requirements:
    Python 3 (stdlib only: json, gzip, urllib, argparse), network access to
    api.gdc.cancer.gov.

Usage:
    python download_gdc_methylation.py --project TCGA-LUAD \
        --out 01_data/raw/xena/TCGA-LUAD.methylation450.tsv.gz
    python download_gdc_methylation.py --project TCGA-LUSC \
        --out 01_data/raw/xena/TCGA-LUSC.methylation450.tsv.gz

Notes:
    * The probe order follows the first downloaded sample; the merge aligns all
      subsequent samples to it by probe ID (positional join), so the output is
      a regular matrix even if GDC updates the manifest order.
    * Sample columns are ordered by the GDC API response (stable).
    * Downloads are resumable: already-downloaded files are skipped by UUID.
"""
import argparse
import gzip
import json
import os
import sys
import urllib.request
import urllib.error

API = "https://api.gdc.cancer.gov"
CACHE_SUFFIX = ".per_sample"  # directory holding the per-sample raw downloads


def log(msg):
    print("[gdc-methylation] " + msg, flush=True)


def http_get_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "SLC-A/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode("utf-8"))


def build_manifest(project):
    """Return a list of {file_id, file_name, submitter_id} for 450K beta files."""
    # Filter: project + platform Illumina Human Methylation 450 + data type
    # Methylation Beta Value. Use the files endpoint with pagination.
    filters = {
        "op": "and",
        "content": [
            {"op": "in", "content": {"field": "cases.project.project_id",
                                     "value": [project]}},
            {"op": "in", "content": {"field": "files.platform",
                                     "value": ["Illumina Human Methylation 450"]}},
            {"op": "in", "content": {"field": "files.data_type",
                                     "value": ["Methylation Beta Value"]}},
        ],
    }
    fields = ("file_id,file_name,"
              "cases.samples.submitter_id,cases.samples.sample_type")
    manifest = []
    size = 2000
    offset = 0
    while True:
        url = (API + "/files?filters=" + urllib.parse.quote(json.dumps(filters))
               + "&fields=" + fields + "&format=JSON"
               + "&size=%d&from=%d" % (size, offset))
        d = http_get_json(url)
        hits = d["data"]["hits"]
        for h in hits:
            # Use the 16-char sample barcode (cases.samples.submitter_id),
            # which is the column name in the merged matrix.
            sid = ""
            try:
                sid = h["cases"][0]["samples"][0]["submitter_id"]
            except (KeyError, IndexError, TypeError):
                sid = ""
            manifest.append({
                "file_id": h["file_id"],
                "file_name": h["file_name"],
                "submitter_id": sid,
            })
        p = d["data"]["pagination"]
        offset += size
        if offset >= p["total"]:
            break
    # De-duplicate by 16-char sample barcode: a sample can have several
    # methylation files (multiple portions/analytes); keep the first, matching
    # the original merged matrix which has one column per sample.
    seen = set()
    dedup = []
    for m in manifest:
        if not m["submitter_id"]:
            continue
        if m["submitter_id"] in seen:
            continue
        seen.add(m["submitter_id"])
        dedup.append(m)
    if len(dedup) != len(manifest):
        log("de-duplicated %d -> %d samples" % (len(manifest), len(dedup)))
    log("project %s: %d methylation beta files found" % (project, len(dedup)))
    return dedup


def download_file(file_id, dest_path):
    """Download one file by UUID, resumable (skip if already present)."""
    if os.path.exists(dest_path) and os.path.getsize(dest_path) > 0:
        return
    url = API + "/data/" + file_id
    req = urllib.request.Request(url, headers={"User-Agent": "SLC-A/1.0"})
    with urllib.request.urlopen(req, timeout=300) as r, \
            open(dest_path, "wb") as out:
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            out.write(chunk)


def read_probe_beta(path):
    """Read a per-sample file -> (list of probe ids, list of beta strings)."""
    probes, vals = [], []
    with open(path, "r", encoding="utf-8", errors="replace") as fh:
        for line in fh:
            line = line.rstrip("\n")
            if not line:
                continue
            parts = line.split("\t")
            if len(parts) < 2:
                continue
            probes.append(parts[0])
            vals.append(parts[1])
    return probes, vals


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True, help="TCGA-LUAD or TCGA-LUSC")
    ap.add_argument("--out", required=True, help="output .tsv.gz path")
    ap.add_argument("--work", default=None,
                    help="cache dir for per-sample files (default: <out>.per_sample)")
    a = ap.parse_args()

    out = os.path.abspath(a.out)
    work = a.work or (out + CACHE_SUFFIX)
    os.makedirs(work, exist_ok=True)

    manifest = build_manifest(a.project)
    if not manifest:
        sys.exit("No files found for project " + a.project)

    # 1. download all per-sample files
    for i, item in enumerate(manifest, 1):
        dest = os.path.join(work, item["file_id"] + ".txt")
        download_file(item["file_id"], dest)
        if i % 50 == 0 or i == len(manifest):
            log("downloaded %d/%d" % (i, len(manifest)))

    # 2. merge into a single matrix, aligned by probe ID
    log("merging %d samples ..." % len(manifest))
    header = ["Composite Element REF"]
    cols = []           # list of (submitter_id, list of beta strings)
    probe_order = None  # authoritative probe list from the first sample

    for item in manifest:
        dest = os.path.join(work, item["file_id"] + ".txt")
        probes, vals = read_probe_beta(dest)
        if probe_order is None:
            probe_order = probes
            header.append(item["submitter_id"])
            cols.append(vals)
        else:
            # align to the authoritative order
            if probes == probe_order:
                header.append(item["submitter_id"])
                cols.append(vals)
            else:
                idx = {p: k for k, p in enumerate(probes)}
                aligned = [vals[idx[p]] if p in idx else ""
                           for p in probe_order]
                header.append(item["submitter_id"])
                cols.append(aligned)

    n_probes = len(probe_order)
    n_samples = len(cols)
    log("matrix: %d probes x %d samples" % (n_probes, n_samples))

    # 3. write gzip output
    with gzip.open(out, "wt", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(header) + "\n")
        for r in range(n_probes):
            row = [probe_order[r]] + [c[r] for c in cols]
            fh.write("\t".join(row) + "\n")

    log("wrote " + out)
    log("DONE")


if __name__ == "__main__":
    import urllib.parse  # noqa: F401 (used in build_manifest)
    main()
