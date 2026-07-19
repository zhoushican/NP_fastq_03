#!/usr/bin/env python3
"""Suggest celltype_level2/level1 from top_markers.tsv for NP course samples."""
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

PROJECT = Path(__file__).resolve().parents[2]
MAPPING = PROJECT / "02-annotation/data/celltype_level1_mapping.tsv"
PRIOR = PROJECT / "02-annotation/data/NP_known_markers_from_prior.tsv"

PRIOR_TO_L2 = {
    "Basal": "Basal",
    "Suprabasal": "Squamous_metaplastic",
    "Ciliated": "Ciliated",
    "Secretory_Goblet": "Goblet",
    "Glandular_Serous": "Glandular_serous",
    "T_NK": "T_NK",
    "B": "B_cell",
    "Plasma": "Plasma",
    "Myeloid": "Macrophage",
    "Neutrophil": "Neutrophil",
    "Mast": "Mast",
    "Fibroblast": "Fibroblast",
    "Endothelial": "Endothelial",
    "Cycling": "Cycling_epithelial",
    "Epithelial": "Squamous_metaplastic",
    "Ionocyte": "Secretory",
    "Tuft": "Secretory",
}

EXTRA = {
    "NK": ["GNLY", "NKG7", "CTSW", "KLRF1", "LAIR2", "TRDC", "NCR1", "KLRD1"],
    "T_NK": ["CD3D", "CD3E", "CD2", "CD52", "CCL5", "TRBC2", "IL7R", "PTPRC", "TRAC", "LTB", "CCR7", "FOXP3", "IL2RA"],
    "Pericyte_SMC": ["RGS5", "MYH11", "ACTA2", "TAGLN", "NDUFA4L2", "MUSTN1", "MAP1B", "NOTCH3", "HIGD1B", "MCAM", "PDGFRB", "CARMN"],
    "DC": ["CD1C", "CD1E", "LAMP3", "IDO1", "LILRA4", "CLEC4C", "PLD4", "SPIB", "IL3RA", "XCR1", "CLEC9A", "CCL19"],
    "Monocyte": ["CD14", "FCGR3A", "IL1B", "S100A8", "S100A9", "LST1"],
    "B_cell": ["MS4A1", "CD79A", "CD79B", "CD19", "CD37", "HLA-DRA", "BANK1", "BLK"],
    "Ciliated": ["DNAH5", "DNAH11", "DNAH12", "DNAAF1", "RSPH1", "CFAP157", "CFAP53", "SPAG6", "ARMC3", "CAPSL", "SNTN", "WDR38"],
    "Endothelial": ["CLEC14A", "RAMP2", "EGFL7", "RNASE1", "ECSCR", "TSPAN7", "PCDH17", "FABP4", "CCL21", "FLT4"],
    "Goblet": ["MUC5AC", "SCGB2A1", "TFF3", "PIGR", "ITLN1", "CST4", "CST1", "SPDEF"],
    "Squamous_metaplastic": ["KRT4", "KRT19", "EPCAM", "CLDN7", "WFDC2", "SERPINB3", "SLPI"],
}

CILIA_RE = re.compile(r"^(DNAH|CFAP|RSPH|SPAG|DNAAF|HYDIN)", re.I)


def load_signatures() -> dict[str, set[str]]:
    sig: dict[str, set[str]] = defaultdict(set)
    with PRIOR.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            l2 = PRIOR_TO_L2.get(row["cell_type"], row["cell_type"])
            sig[l2].add(row["gene"].upper())
    for l2, genes in EXTRA.items():
        for g in genes:
            sig[l2].add(g.upper())
    return dict(sig)


def load_l1_map() -> dict[str, str]:
    m = {}
    with MAPPING.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            m[row["celltype_level2"]] = row["celltype_level1"]
    return m


def parse_top_markers(path: Path) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = defaultdict(list)
    with path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            clusters[str(row["cluster"])].append(row["gene"].upper())
    return dict(clusters)


def score_cluster(gset: set[str], sigs: dict[str, set[str]]) -> dict[str, int]:
    return {l2: len(gset & genes) for l2, genes in sigs.items()}


def assign_level2(genes: list[str], sigs: dict[str, set[str]]) -> tuple[str, str]:
    gset = set(genes)
    scores = score_cluster(gset, sigs)

    # Regex / pattern overrides
    if any(CILIA_RE.match(g) for g in genes) or scores.get("Ciliated", 0) >= 1:
        if sum(1 for g in genes if CILIA_RE.match(g) or g in sigs.get("Ciliated", set())) >= 2:
            return "Ciliated", f"auto: cilia pattern; markers={','.join(genes[:5])}"

    if scores.get("DC", 0) >= 2:
        return "DC", f"auto: score={scores['DC']}; markers={','.join(genes[:5])}"

    if any(g.startswith("IGH") or g.startswith("IGL") or g.startswith("IGK") for g in genes):
        if scores.get("Plasma", 0) >= 1 or "MZB1" in gset:
            return "Plasma", f"auto: IG genes; markers={','.join(genes[:5])}"

    if scores.get("Endothelial", 0) >= 2:
        return "Endothelial", f"auto: score={scores['Endothelial']}; markers={','.join(genes[:5])}"

    neu = scores.get("Neutrophil", 0)
    if neu >= 2 or ("CSF3R" in gset and "S100A8" in gset):
        return "Neutrophil", f"auto: neutrophil; markers={','.join(genes[:5])}"

    if scores.get("Goblet", 0) >= 2 or ("MUC5AC" in gset and "LYZ" not in gset):
        return "Goblet", f"auto: goblet; markers={','.join(genes[:5])}"

    best_l2 = max(scores, key=lambda k: (scores[k], k))
    best_score = scores[best_l2]

    t_hits = scores.get("T_NK", 0)
    nk_hits = scores.get("NK", 0)
    if nk_hits >= 2 and t_hits == 0:
        best_l2 = "NK"
    elif t_hits >= 1 and nk_hits <= t_hits:
        best_l2 = "T_NK"
    elif nk_hits > t_hits:
        best_l2 = "NK"

    if scores.get("Plasma", 0) >= 2 and scores.get("Plasma", 0) >= scores.get("B_cell", 0):
        best_l2 = "Plasma"
    elif scores.get("B_cell", 0) >= 2 and scores.get("B_cell", 0) > scores.get("Plasma", 0):
        best_l2 = "B_cell"

    mac = scores.get("Macrophage", 0)
    if mac >= 2 and neu < 2:
        best_l2 = "Macrophage"

    peri = scores.get("Pericyte_SMC", 0)
    fib = scores.get("Fibroblast", 0)
    if peri >= 2 and peri >= fib:
        best_l2 = "Pericyte_SMC"
    elif fib >= 2 and fib > peri:
        best_l2 = "Fibroblast"

    if scores.get("Cycling_epithelial", 0) >= 2:
        best_l2 = "Cycling_epithelial"

    if best_score == 0:
        if any(g.startswith("KRT") or g in {"EPCAM", "CLDN1", "DSP"} for g in genes):
            best_l2 = "Squamous_metaplastic"
        elif any(g.startswith("COL") or g in {"LUM", "DCN", "BGN", "SFRP1"} for g in genes):
            best_l2 = "Fibroblast"
        else:
            best_l2 = "Fibroblast"
        return best_l2, f"auto-fallback; markers={','.join(genes[:5])}"

    return best_l2, f"auto: score={best_score}; markers={','.join(genes[:5])}"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sample_dir", type=Path)
    args = ap.parse_args()
    out_dir = args.sample_dir
    top_path = out_dir / "top_markers.tsv"
    ann_path = out_dir / "annotation.txt"
    if not top_path.exists():
        raise SystemExit(f"Missing {top_path}")

    sigs = load_signatures()
    l1_map = load_l1_map()
    clusters = parse_top_markers(top_path)
    rows = []
    for cluster in sorted(clusters.keys(), key=lambda x: int(x) if x.isdigit() else x):
        genes = clusters[cluster]
        l2, note = assign_level2(genes, sigs)
        l1 = l1_map.get(l2, "Unknown")
        rows.append({
            "cluster": cluster,
            "celltype_level2": l2,
            "celltype_level1": l1,
            "top_markers": ",".join(genes),
            "note": note,
        })

    with ann_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["cluster", "celltype_level2", "celltype_level1", "top_markers", "note"],
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)
    print(f"Wrote {ann_path} ({len(rows)} clusters)")


if __name__ == "__main__":
    main()
