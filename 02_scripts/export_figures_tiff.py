"""Convert the 300-dpi PNG figures produced by run_all.sh into submission TIFFs.

Usage (from project root):
    python 02_scripts/export_figures_tiff.py

Output: 04_figures/<final_name>.tiff for every final figure listed below.
The mapping uses the manuscript's figure numbering, not the historical script
names (e.g. fig2_main_effects.png -> Figure 2).
"""
from pathlib import Path
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
FIG = ROOT / "04_figures"

# manuscript figure -> source PNG produced by the pipeline
MAP = {
    "figure1_cohort": "fig1_cohort_flow.png",
    "figure2_status": "fig2_main_effects.png",
    "figure3_dose": "fig3_dose_null.png",
    "figure4_composition": "fig4b_never_overlay.png",
    "figure4c_fraction_forest": "fig4c_fraction_forest.png",  # newly generated
    "figure5a_panel_score": "fig2d_panel_score.png",        # panel A (S04c)
    "figure5c_probe_lambda": "fig5c_singleprobe_null.png",  # panels C/D
    "figure5b_attenuation_ratio": "fig5b_attenuation_ratio.png",  # newly generated
    "figure6_blood": "fig6_blood_context.png",
    "figure7_external": "fig7_external_validation.png",
    "figureS1_stability": "figS1_stability.png",
}

for target, src in MAP.items():
    p = FIG / src
    if not p.exists():
        print(f"SKIP  {target}: missing {src}")
        continue
    im = Image.open(p)
    # PNG carries 300 dpi metadata from grDevices::png(res = 300)
    dpi = im.info.get("dpi", (300, 300))
    out = FIG / f"{target}.tiff"
    im.save(out, format="TIFF", dpi=dpi, compression="tiff_lzw")
    print(f"WRITE {out.name}  size={im.size}  dpi={dpi}")
