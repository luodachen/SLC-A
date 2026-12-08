#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
download_gdc_clinical.py — Download GDC clinical data as a flattened TSV
========================================================================

Reproduces the raw input file `TCGA-<project>.clinical.tsv.gz` that
S02_build_dataset.R expects, from the official GDC API only.

GDC does not expose a single stable URL for the "clinical.tsv" file; the
clinical data is served through the cases API as nested JSON. This script
queries the GDC `cases` endpoint (all samples of a project, not only those
with methylation), flattens the nested case-level clinical fields onto each
sample, and writes a sample-per-row TSV whose columns use the same
`field.entity` naming as the original analysis input.

Columns written (exactly the ones S02 reads, plus the identifying columns):
    sample, id, disease_type, case_id, submitter_id, primary_site,
    cigarettes_per_day.exposures, alcohol_history.exposures,
    years_smoked.exposures, pack_years_smoked.exposures,
    race.demographic, gender.demographic, ethnicity.demographic,
    vital_status.demographic, age_at_index.demographic,
    days_to_birth.demographic, year_of_birth.demographic,
    year_of_death.demographic, primary_site.project, project_id.project,
    disease_type.project, name.project, days_to_death.demographic,
    ajcc_pathologic_stage.diagnoses, year_of_diagnosis.diagnoses,
    sample_type.samples, tissue_type.samples, sample_id.samples,
    tumor_descriptor.samples

Requirements: Python 3 (stdlib only), network access to api.gdc.cancer.gov.

Usage:
    python download_gdc_clinical.py --project TCGA-LUAD \
        --out 01_data/raw/xena/TCGA-LUAD.clinical.tsv.gz
"""
import argparse
import gzip
import json
import os
import urllib.parse
import urllib.request

API = "https://api.gdc.cancer.gov"


def log(msg):
    print("[gdc-clinical] " + msg, flush=True)


def http_get_json(url):
    req = urllib.request.Request(url, headers={"User-Agent": "SLC-A/1.0"})
    with urllib.request.urlopen(req, timeout=120) as r:
        return json.loads(r.read().decode("utf-8"))


def build_sample_records(project):
    """Query the cases endpoint (all samples) and return one dict per sample
    (16-char barcode) with case-level clinical fields flattened onto it."""
    filters = {
        "op": "in",
        "content": {"field": "project.project_id", "value": [project]},
    }
    fields = (
        "submitter_id,disease_type,primary_site,project.project_id,project.name,"
        "project.primary_site,project.disease_type,"
        "demographic.race,demographic.gender,demographic.ethnicity,"
        "demographic.vital_status,demographic.age_at_index,"
        "demographic.days_to_birth,demographic.year_of_birth,"
        "demographic.year_of_death,demographic.days_to_death,"
        "exposures.cigarettes_per_day,exposures.alcohol_history,"
        "exposures.years_smoked,exposures.pack_years_smoked,"
        "diagnoses.ajcc_pathologic_stage,diagnoses.year_of_diagnosis,"
        "samples.submitter_id,samples.sample_type,samples.tissue_type,"
        "samples.sample_id,samples.tumor_descriptor"
    )
    records = {}
    size = 100
    offset = 0
    while True:
        url = (API + "/cases?filters=" + urllib.parse.quote(json.dumps(filters))
               + "&fields=" + fields + "&format=JSON"
               + "&size=%d&from=%d" % (size, offset))
        d = http_get_json(url)
        for c in d["data"]["hits"]:
            base = {
                "submitter_id": c.get("submitter_id", ""),
                "disease_type": c.get("disease_type", ""),
                "primary_site": c.get("primary_site", ""),
                "project_id.project": c.get("project", {}).get("project_id", ""),
                "name.project": c.get("project", {}).get("name", ""),
                "primary_site.project": c.get("project", {}).get("primary_site", ""),
                "disease_type.project": c.get("project", {}).get("disease_type", ""),
            }
            dem = c.get("demographic", {}) or {}
            base.update({
                "race.demographic": dem.get("race", ""),
                "gender.demographic": dem.get("gender", ""),
                "ethnicity.demographic": dem.get("ethnicity", ""),
                "vital_status.demographic": dem.get("vital_status", ""),
                "age_at_index.demographic": dem.get("age_at_index", ""),
                "days_to_birth.demographic": dem.get("days_to_birth", ""),
                "year_of_birth.demographic": dem.get("year_of_birth", ""),
                "year_of_death.demographic": dem.get("year_of_death", ""),
                "days_to_death.demographic": dem.get("days_to_death", ""),
            })
            exp = (c.get("exposures") or [{}])
            exp0 = exp[0] if exp else {}
            base.update({
                "cigarettes_per_day.exposures": exp0.get("cigarettes_per_day", ""),
                "alcohol_history.exposures": exp0.get("alcohol_history", ""),
                "years_smoked.exposures": exp0.get("years_smoked", ""),
                "pack_years_smoked.exposures": exp0.get("pack_years_smoked", ""),
            })
            dg = (c.get("diagnoses") or [{}])
            dg0 = dg[0] if dg else {}
            base.update({
                "ajcc_pathologic_stage.diagnoses": dg0.get("ajcc_pathologic_stage", ""),
                "year_of_diagnosis.diagnoses": dg0.get("year_of_diagnosis", ""),
            })

            for s in c.get("samples", []) or []:
                barcode = s.get("submitter_id", "")
                if not barcode or len(barcode) < 16:
                    continue
                rec = dict(base)
                rec["sample"] = barcode
                rec["case_id"] = c.get("submitter_id", "")
                rec["sample_type.samples"] = s.get("sample_type", "")
                rec["tissue_type.samples"] = s.get("tissue_type", "")
                rec["sample_id.samples"] = s.get("sample_id", "")
                rec["tumor_descriptor.samples"] = s.get("tumor_descriptor", "")
                records[barcode] = rec

        p = d["data"]["pagination"]
        offset += size
        if offset >= p["total"]:
            break

    log("project %s: %d sample records assembled" % (project, len(records)))
    return list(records.values())


COLUMNS = [
    "sample", "id", "disease_type", "case_id", "submitter_id", "primary_site",
    "cigarettes_per_day.exposures", "alcohol_history.exposures",
    "years_smoked.exposures", "pack_years_smoked.exposures",
    "race.demographic", "gender.demographic", "ethnicity.demographic",
    "vital_status.demographic", "age_at_index.demographic",
    "days_to_birth.demographic", "year_of_birth.demographic",
    "year_of_death.demographic", "primary_site.project", "project_id.project",
    "disease_type.project", "name.project", "days_to_death.demographic",
    "ajcc_pathologic_stage.diagnoses", "year_of_diagnosis.diagnoses",
    "sample_type.samples", "tissue_type.samples", "sample_id.samples",
    "tumor_descriptor.samples",
]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--project", required=True, help="TCGA-LUAD or TCGA-LUSC")
    ap.add_argument("--out", required=True, help="output .tsv.gz path")
    a = ap.parse_args()

    records = build_sample_records(a.project)
    records.sort(key=lambda r: r.get("sample", ""))

    out = os.path.abspath(a.out)
    os.makedirs(os.path.dirname(out), exist_ok=True)
    with gzip.open(out, "wt", encoding="utf-8", newline="") as fh:
        fh.write("\t".join(COLUMNS) + "\n")
        for r in records:
            # "id" mirrors the case uuid-like id in the original; reuse submitter_id.
            r = dict(r)
            r.setdefault("id", r.get("case_id", ""))
            row = [str(r.get(c, "") or "") for c in COLUMNS]
            fh.write("\t".join(row) + "\n")

    log("wrote " + out + " (%d samples)" % len(records))
    log("DONE")


if __name__ == "__main__":
    main()
