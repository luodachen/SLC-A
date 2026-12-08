"""Export Supplementary Tables S8 and S9, which S90_export_supplementary.R omits.

Run after run_all.sh:
    python 02_scripts/export_supp_s8_s9.py

Input : 03_results/l0_comp_adj_*.csv, 03_results/l1_freeman2016_*.csv
Output: 05_manuscript/supplementary/TableS8*.csv, TableS9*.csv
"""
from pathlib import Path
import shutil

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "03_results"
OUT = ROOT / "05_manuscript" / "supplementary"
OUT.mkdir(parents=True, exist_ok=True)

MAP = {
    "l0_comp_adj_summary.csv": "TableS8a_adjusted_vs_unadjusted_summary.csv",
    "l0_comp_adj_overlap.csv": "TableS8b_dual_criterion_overlap.csv",
    "l0_comp_adj_cpg.csv": "TableS8c_per_cpg_adjustment.csv",
    "l0_comp_adj_celldmc.csv": "TableS8d_celdmc_interaction.csv",
    "l0_comp_adj_negctrl.csv": "TableS8e_never_smoker_negative_control.csv",
    "l1_freeman2016_ladder.csv": "TableS9a_specification_ladder.csv",
    "l1_freeman2016_five_cpg.csv": "TableS9b_five_reported_loci.csv",
    "l1_freeman2016_twostage.csv": "TableS9c_two_stage_reproduction.csv",
    "l1_freeman2016_cpg.csv": "TableS9d_ladder_per_cpg.csv",
}

for src, dst in MAP.items():
    p = RES / src
    if not p.exists():
        print(f"SKIP  {dst}: missing {src}")
        continue
    shutil.copy2(p, OUT / dst)
    print(f"WRITE {dst}")
