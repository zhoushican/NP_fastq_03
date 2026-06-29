#!/usr/bin/env python3
"""Suggest epithelial_subtype from top_markers.tsv (0725-style manual review helper)."""
from __future__ import annotations

import argparse
import csv
import re
from collections import defaultdict
from pathlib import Path

EPI_ANNOTATION = Path(__file__).resolve().parents[1]
MARKERS = EPI_ANNOTATION / "data/NP_epithelial_markers.tsv"

IMMUNE = {
    "PTPRC", "CD3D", "CD3E", "CD3G", "CD2", "CD52", "CD37", "CD69", "TRBC2",
    "IL7R", "KLRB1", "CORO1A", "GMFG", "FYB1", "IL32", "LAPTM5", "HCST", "RGS1",
    "CD79A", "MZB1", "DERL3", "FCRL5", "CD38", "TNFRSF17", "FCGR2B", "IGHD",
    "IGLC3", "IGHG1", "IGHG4", "LST1", "MNDA", "FPR1", "TREM1", "FCGR3B",
    "SCIMP", "MRC1", "CSF1R", "F13A1", "CCL5", "CCL4", "SRGN", "GZMA", "SAMSN1",
    "LAYN", "ACKR3", "CD1B", "CD1E", "CD1C",
}
FIBRO = {
    "COL1A2", "COL3A1", "COL6A1", "COL6A3", "COL15A1", "PDGFRB", "PDGFRA", "DCN",
    "LUM", "SFRP2", "SPARC", "TWIST1", "BGN", "ACTA2", "CLEC14A", "EBF1", "FRZB",
    "HIGD1B", "FAM162B",
}
ENDO = {"PECAM1", "EMCN", "CD93", "ADGRL4", "ECSCR", "VWF", "CLDN5"}
MAST = {"TPSAB1", "TPSB2", "CPA3", "MS4A2"}
PLASMA = {"MZB1", "DERL3", "FCRL5", "CD38", "TNFRSF17", "CD79A", "IGHD", "IGLC3", "IGHG1", "IGHG4", "JCHAIN"}
CYCLING = {
    "MKI67", "TOP2A", "UBE2C", "PBK", "BIRC5", "GTSE1", "TYMS", "ESCO2", "ASPM",
    "MAD2L1", "CEP55", "CENPW", "CDC20", "STMN1", "CLSPN", "PCLAF", "TK1", "RRM2",
    "CENPA", "HMMR",
}
HISTONE = re.compile(r"^HIST\d", re.I)

CILIA_RE = re.compile(
    r"^(DNAH|CFAP|RSPH|SPAG|DNAAF|HYDIN|CAPS|CAPSL|SNTN|PIFO|FOXJ1|TPPP3|C20ORF85|C9ORF24|C1ORF194|TMEM190|FAM183A|FAM81B|FAM92B|ERICH3)",
    re.I,
)


def load_signatures() -> dict[str, set[str]]:
    sig: dict[str, set[str]] = defaultdict(set)
    with MARKERS.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            sig[row["epithelial_subtype"]].add(row["gene"].upper())
    return dict(sig)


def parse_top_markers(path: Path) -> dict[str, list[str]]:
    clusters: dict[str, list[str]] = defaultdict(list)
    with path.open() as f:
        for row in csv.DictReader(f, delimiter="\t"):
            clusters[str(row["cluster"])].append(row["gene"].upper())
    return dict(clusters)


def score_cluster(gset: set[str], sigs: dict[str, set[str]]) -> dict[str, int]:
    return {subtype: len(gset & genes) for subtype, genes in sigs.items()}


def assign_subtype(genes: list[str], sigs: dict[str, set[str]]) -> tuple[str, str]:
    gset = set(genes)
    top5 = ",".join(genes[:5])

    if any(g in ENDO for g in genes[:3]):
        return "Exclude", f"endothelial; {top5}"
    if any(g in IMMUNE for g in genes[:3]) or (
        "PTPRC" in genes[:5] and sum(1 for g in genes[:5] if g in IMMUNE) >= 3
    ):
        return "Exclude", f"PTPRC+/immune; {top5}"
    if any(g in MAST for g in genes[:3]):
        return "Exclude", f"mast; {top5}"
    if sum(1 for g in genes[:5] if g in PLASMA) >= 2:
        return "Exclude", f"plasma; {top5}"
    if sum(1 for g in genes[:5] if g in FIBRO) >= 2:
        return "Exclude", f"fibroblast; {top5}"
    if sum(1 for g in genes[:5] if HISTONE.match(g)) >= 2:
        return "Exclude", f"histone doublet; {top5}"

    cilia_hits = sum(
        1 for g in genes if CILIA_RE.match(g) or g in sigs.get("Ciliated", set())
    )
    if cilia_hits >= 2:
        return "Ciliated", f"cilia; {top5}"

    cycling_hits = sum(1 for g in genes[:8] if g in CYCLING)
    if cycling_hits >= 2 or ("MKI67" in gset and "TOP2A" in gset):
        return "Cycling_Basal", f"cycling; {top5}"

    scores = score_cluster(gset, sigs)

    if scores.get("Goblet", 0) >= 2 or ("MUC5AC" in gset and ("TFF3" in gset or "AGR2" in gset)):
        return "Goblet", f"goblet; {top5}"
    if "SCGB1A1" in gset or "SCGB3A1" in gset or "TSPAN8" in gset or scores.get("Secretory_Club", 0) >= 1:
        if scores.get("Goblet", 0) <= scores.get("Secretory_Club", 0):
            return "Secretory_Club", f"club; {top5}"
    if scores.get("Basal", 0) >= 2 or ("KRT5" in gset and "TP63" in gset) or ("KRT14" in gset and "KRT15" in gset):
        return "Basal", f"basal; {top5}"
    if scores.get("Squamous_metaplastic", 0) >= 2 or "SERPINB4" in gset or "SERPINB5" in gset:
        return "Squamous_metaplastic", f"squamous; {top5}"
    if scores.get("Suprabasal", 0) >= 2 or ("KRT4" in gset and "KRT13" in gset):
        return "Suprabasal", f"suprabasal; {top5}"
    if scores.get("Glandular", 0) >= 2 or "S100A1" in gset or "ODAM" in gset or "PPP1R1B" in gset or "PRSS3" in gset:
        return "Glandular", f"glandular; {top5}"
    if scores.get("Ionocyte", 0) >= 1 and ("FOXI1" in gset or "ASCL3" in gset):
        return "Ionocyte", f"ionocyte; {top5}"
    if scores.get("Brush_Tuft", 0) >= 1 or "TRPM5" in gset or "POU2F3" in gset:
        return "Brush_Tuft", f"tuft; {top5}"
    if scores.get("Inflammatory_Epithelial", 0) >= 1 and ("SAA1" in gset or "SAA2" in gset):
        return "Inflammatory_Epithelial", f"inflammatory epi; {top5}"

    if "SERPINB5" in gset or "SERPINB4" in gset or "KRT17" in gset or "TMPRSS11D" in gset:
        return "Squamous_metaplastic", f"squamous-heur; {top5}"
    if "KRT5" in gset or "TP63" in gset or "KRT15" in gset or "FGFR3" in gset:
        return "Basal", f"basal-heur; {top5}"
    if "SNTN" in gset or "FAM81B" in gset:
        return "Ciliated", f"cilia-heur; {top5}"
    if "MUC5AC" in gset or "MUC5B" in gset or "TFF1" in gset or "TFF3" in gset:
        return "Goblet", f"goblet-heur; {top5}"
    if "TSPAN8" in gset or "SCGB3A1" in gset or "PSCA" in gset or "MSLN" in gset:
        return "Secretory_Club", f"club-heur; {top5}"
    if "S100A1" in gset or "LPO" in gset or "AZGP1" in gset:
        return "Glandular", f"glandular-heur; {top5}"
    if "SLURP2" in gset or "KRT4" in gset or "SPRR3" in gset or "IGFBP3" in gset:
        return "Suprabasal", f"suprabasal-heur; {top5}"
    if "PTN" in gset and "ZNF750" in gset:
        return "Suprabasal", f"suprabasal-heur; {top5}"
    if "MIA" in gset and "ODAM" in gset:
        return "Glandular", f"glandular-heur; {top5}"
    if "MT1G" in gset or "MT3" in gset:
        return "Suprabasal", f"MT-stress epi; {top5}"

    best = max(scores, key=lambda k: (scores[k], k))
    if scores[best] >= 1:
        return best, f"score={scores[best]}; {top5}"

    if any(g.startswith("KRT") for g in genes):
        return "Squamous_metaplastic", f"auto-fallback KRT; {top5}"
    return "Unknown", f"unresolved; {top5}"


# Manual overrides after marker review (0725-style); keyed by sample_id -> cluster -> (subtype, note)
MANUAL_OVERRIDES: dict[str, dict[str, tuple[str, str]]] = {
    "Control2": {
        "6": ("Suprabasal", "manual: MT1G/HMOX1 stress epithelial"),
        "7": ("Inflammatory_Epithelial", "manual: SAA1+KRT14"),
        "9": ("Goblet", "manual: TFF1+PLA2G2A"),
        "12": ("Glandular", "manual: PRSS3 serous"),
    },
    "Control3": {
        "1": ("Secretory_Club", "manual: MSLN/PSCA"),
        "6": ("Exclude", "manual: low-quality / unassigned"),
    },
    "NP1": {
        "7": ("Suprabasal", "manual: MT-stress epithelial"),
        "8": ("Exclude", "manual: CD1B+ contaminant"),
    },
    "NP2": {
        "0": ("Basal", "manual: FGFR3/TNC basal niche"),
        "1": ("Glandular", "manual: PIGR/SRGN serous; PTPRC low in top markers"),
        "2": ("Secretory_Club", "manual: VSIG2/NPDC1"),
        "5": ("Goblet", "manual: MT3 epithelial secretory"),
        "8": ("Exclude", "manual: endothelial ECSCR"),
        "9": ("Exclude", "manual: histone doublet"),
    },
    "NP3": {
        "0": ("Suprabasal", "manual: IGFBP3/PTHLH"),
        "5": ("Suprabasal", "manual: KRT4/SPRR3"),
    },
    "NP4": {
        "5": ("Exclude", "manual: T cell LAYN/ACKR3"),
    },
    "NP5": {
        "5": ("Goblet", "manual: TFF1+MUC5AC mixed goblet"),
    },
    "NP6": {
        "3": ("Suprabasal", "manual: TFF3+KRT13 suprabasal"),
        "1": ("Exclude", "manual: plasma/fibroblast mix"),
    },
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("sample_dir", type=Path, help="results/epi_annotation/<sample_id>/")
    ap.add_argument(
        "--overwrite",
        action="store_true",
        help="Overwrite an existing non-Unknown annotation.txt.",
    )
    args = ap.parse_args()
    out_dir = args.sample_dir
    sample_id = out_dir.name
    top_path = out_dir / "top_markers.tsv"
    ann_path = out_dir / "annotation.txt"
    if not top_path.exists():
        raise SystemExit(f"Missing {top_path}")

    if ann_path.exists() and not args.overwrite:
        with ann_path.open() as f:
            existing = list(csv.DictReader(f, delimiter="\t"))
        existing_labels = {
            (row.get("epithelial_subtype") or "").strip()
            for row in existing
        }
        manual_labels = existing_labels - {"", "Unknown", "NA", "N/A"}
        if manual_labels:
            print(f"Keep existing {ann_path}; use --overwrite to replace it")
            return

    sigs = load_signatures()
    clusters = parse_top_markers(top_path)
    overrides = MANUAL_OVERRIDES.get(sample_id, {})
    rows = []
    for cluster in sorted(clusters.keys(), key=lambda x: int(x) if x.isdigit() else x):
        genes = clusters[cluster]
        if cluster in overrides:
            subtype, note = overrides[cluster]
        else:
            subtype, note = assign_subtype(genes, sigs)
        rows.append({
            "cluster": cluster,
            "epithelial_subtype": subtype,
            "top_markers": ",".join(genes),
            "note": note,
        })

    with ann_path.open("w", newline="") as f:
        w = csv.DictWriter(
            f,
            fieldnames=["cluster", "epithelial_subtype", "top_markers", "note"],
            delimiter="\t",
            lineterminator="\n",
        )
        w.writeheader()
        w.writerows(rows)

    n_unknown = sum(1 for r in rows if r["epithelial_subtype"] == "Unknown")
    n_exclude = sum(1 for r in rows if r["epithelial_subtype"] == "Exclude")
    print(f"Wrote {ann_path} ({len(rows)} clusters; Unknown={n_unknown}, Exclude={n_exclude})")


if __name__ == "__main__":
    main()
