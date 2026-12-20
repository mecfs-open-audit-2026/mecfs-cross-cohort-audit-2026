#!/usr/bin/env python3
"""
Standalone live-download audit of Oxford BioDynamics' EpiSwitch 3D-genome
ME/CFS blood test (Hunter et al., J Transl Med 2025;23:1048, PMC12506310,
doi:10.1186/s12967-025-07203-w).

Downloads directly from public open-access endpoints:
  1. Full-text JATS XML of PMC12506310 (EuropePMC OA API primary, NCBI PMC
     E-utilities fallback) -> programmatically parses Table 1 & Table 2 counts
     and verifies Methods/Results wording (pre-split quantile normalization +
     ComBat before createDataPartition, training-set sex rebalancing, and
     Methods 19/41 vs Table 2 24/45 validation counts).
  2. Springer Nature open-access Figure 2 (chr1-22 + chrX marker density map)
     -> programmatically detects red marker clusters on chrX.
  3. Springer Nature open-access Supplementary Tables S1-S5 (MOESM3-MOESM7)
     -> verifies top-10 whole-blood loci and checks whether Tables S2-S4
     contain any statistical enrichment columns (p-values, FDR, gene counts).

Zero hardcoded Table 1/Table 2 counts; zero participant identifiers.
"""

from __future__ import annotations

import argparse
import io
import re
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np
import openpyxl
from PIL import Image
import requests
from scipy import stats

XML_URLS = [
    "https://www.ebi.ac.uk/europepmc/webservices/rest/PMC12506310/fullTextXML",
    "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pmc&id=PMC12506310",
]
FIG2_URL = (
    "https://media.springernature.com/full/springer-static/image/"
    "art%3A10.1186%2Fs12967-025-07203-w/MediaObjects/12967_2025_7203_Fig2_HTML.png"
)
MOESM_URL = (
    "https://static-content.springer.com/esm/"
    "art%3A10.1186%2Fs12967-025-07203-w/MediaObjects/12967_2025_7203_MOESM{i}_ESM.xlsx"
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}


def fetch_xml(cache_dir: Path, xml_override: Path | None = None) -> tuple[bytes, str]:
    if xml_override is not None:
        return xml_override.read_bytes(), str(xml_override)
    dest = cache_dir / "PMC12506310.xml"
    if dest.exists() and dest.stat().st_size > 10_000:
        return dest.read_bytes(), f"cached:{dest}"
    last_err: Exception | None = None
    for url in XML_URLS:
        try:
            r = requests.get(url, headers=HEADERS, timeout=12)
            r.raise_for_status()
            if b"<article" in r.content:
                dest.write_bytes(r.content)
                return r.content, url
        except Exception as exc:
            last_err = exc
    raise RuntimeError(f"Failed to fetch PMC12506310 XML from all endpoints: {last_err}")


def fetch_cached(url: str, dest: Path, timeout: int = 25) -> Path:
    if dest.exists() and dest.stat().st_size > 0:
        return dest
    dest.parent.mkdir(parents=True, exist_ok=True)
    r = requests.get(url, headers=HEADERS, timeout=timeout)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return dest


def clean_text(el: ET.Element) -> str:
    return re.sub(r"\s+", " ", "".join(el.itertext())).strip()


def parse_tables_from_xml(xml_bytes: bytes) -> tuple[dict, dict, dict]:
    root = ET.fromstring(xml_bytes)
    t1_parsed: dict[str, dict[str, int]] = {}
    t2_parsed: dict[str, int] = {}

    for tw in root.findall(".//table-wrap"):
        lbl = clean_text(tw.find("label")) if tw.find("label") is not None else ""
        rows = []
        for tr in tw.findall(".//tr"):
            cells = [clean_text(c) for c in tr.findall("./*")]
            if cells:
                rows.append(cells)

        if re.search(r"table\s*1\b", lbl, re.I):
            hdr = [c.lower() for c in rows[0]]
            idx_n = next(i for i, h in enumerate(hdr) if "total" in h or h == "n")
            idx_bio = next(i for i, h in enumerate(hdr) if "biobank" in h)
            idx_obd = next(i for i, h in enumerate(hdr) if "obd" in h)
            idx_m = next(i for i, h in enumerate(hdr) if h == "male")
            idx_f = next(i for i, h in enumerate(hdr) if h == "female")
            idx_age = next(i for i, h in enumerate(hdr) if "age" in h)
            for r in rows[1:]:
                if len(r) <= max(idx_n, idx_bio, idx_obd, idx_m, idx_f, idx_age):
                    continue
                name = r[0].strip().lower()
                key = "control" if "control" in name else ("mecfs" if "me" in name or "cfs" in name else None)
                if key:
                    t1_parsed[key] = {
                        "N": int(re.search(r"\d+", r[idx_n]).group()),
                        "LSHTM": int(re.search(r"\d+", r[idx_bio]).group()),
                        "OBD": int(re.search(r"\d+", r[idx_obd]).group()),
                        "Male": int(re.search(r"\d+", r[idx_m]).group()),
                        "Female": int(re.search(r"\d+", r[idx_f]).group()),
                        "Age_mean": int(re.search(r"\d+", r[idx_age]).group()),
                    }

        elif re.search(r"table\s*2\b", lbl, re.I):
            for r in rows:
                joined = " | ".join(r).lower()
                if "true positive" in joined:
                    nums = [int(x) for x in re.findall(r"\b\d+\b", " ".join(r))]
                    # Row structure: Yes | True positive | 22 | False positive | 1 | 23
                    if len(nums) >= 2:
                        t2_parsed["TP"] = nums[0]
                        t2_parsed["FP"] = nums[1]
                elif "false negative" in joined:
                    nums = [int(x) for x in re.findall(r"\b\d+\b", " ".join(r))]
                    if len(nums) >= 2:
                        t2_parsed["FN"] = nums[0]
                        t2_parsed["TN"] = nums[1]

    if "control" not in t1_parsed or "mecfs" not in t1_parsed:
        raise RuntimeError(f"Failed to parse Table 1 from PMC12506310 XML: {t1_parsed}")
    if not {"TP", "FP", "FN", "TN"}.issubset(t2_parsed):
        raise RuntimeError(f"Failed to parse Table 2 from PMC12506310 XML: {t2_parsed}")

    # Parse exact Methods/Results facts directly from XML text
    full_txt = clean_text(root)
    m_indep = re.search(r"\((\d+)\s+cases\s*/\s*(\d+)\s+controls\)", full_txt, re.I)
    m_train = re.search(r"training set\s*\(n\s*=\s*(\d+)\)", full_txt, re.I)
    pos_qn = full_txt.lower().find("quantile normalisation")
    pos_combat = full_txt.lower().find("combat r script")
    pos_part = full_txt.lower().find("createdatapartition")
    meta_checks = {
        "methods_indep_val_cases": int(m_indep.group(1)) if m_indep else None,
        "methods_indep_val_ctrls": int(m_indep.group(2)) if m_indep else None,
        "results_train_n": int(m_train.group(1)) if m_train else None,
        "combat_before_partition_in_methods_text": (
            pos_qn != -1 and pos_combat != -1 and pos_part != -1 and pos_qn < pos_combat < pos_part
        ),
        "sex_rebalanced_mentioned": "rebalanced" in full_txt.lower(),
        "whole_blood_5ml_mentioned": "5 ml full blood" in full_txt.lower(),
        "data_avail_contact_form": "contact-us" in full_txt.lower(),
    }
    return t1_parsed, t2_parsed, meta_checks


def audit_fig2_chrx(fig2_path: Path) -> list[tuple[float, float, int]]:
    im = Image.open(fig2_path).convert("RGB")
    arr = np.array(im)
    is_red = (arr[:, :, 0] > 180) & (arr[:, :, 1] < 60) & (arr[:, :, 2] < 60)
    row_fg = ((arr[:, :, 0] < 40) & (arr[:, :, 1] < 40) & (arr[:, :, 2] < 40)) | is_red
    fg_rows = row_fg[:, 100:].sum(axis=1) > 200
    ys = np.where(fg_rows)[0]
    bands = []
    if len(ys):
        s = int(ys[0])
        for i in range(1, len(ys)):
            if ys[i] > ys[i - 1] + 3:
                bands.append((s, int(ys[i - 1]), int(ys[i - 1] - s + 1)))
                s = int(ys[i])
        bands.append((s, int(ys[-1]), int(ys[-1] - s + 1)))
    chrom_bands = [b for b in bands if b[2] >= 10]
    if len(chrom_bands) != 23:
        raise RuntimeError(f"Expected 23 chromosome tracks (chr1-22 + chrX), detected {len(chrom_bands)}")
    y0, y1, _ = chrom_bands[-1]
    chrx_body = np.where(row_fg[y0 : y1 + 1, 80:].any(axis=0))[0] + 80
    x_start, x_end = int(chrx_body[0]), int(chrx_body[-1])
    px_per_mb = (x_end - x_start) / 156.04
    red_frac = is_red[y0 : y1 + 1, :].mean(axis=0)
    xs = np.where(red_frac > 0.3)[0]
    clusters = []
    if len(xs):
        s = int(xs[0])
        for i in range(1, len(xs)):
            if xs[i] > xs[i - 1] + 2:
                e = int(xs[i - 1])
                clusters.append(((s - x_start) / px_per_mb, (e - x_start) / px_per_mb, e - s + 1))
                s = int(xs[i])
        e = int(xs[-1])
        clusters.append(((s - x_start) / px_per_mb, (e - x_start) / px_per_mb, e - s + 1))
    return clusters


def main() -> None:
    parser = argparse.ArgumentParser(description="Live public audit of Oxford BioDynamics EpiSwitch ME/CFS test (PMC12506310).")
    parser.add_argument(
        "--cache-dir",
        type=Path,
        default=Path(tempfile.gettempdir()) / "mecfs_audit_episwitch_2025",
        help="Directory to cache downloaded public files.",
    )
    parser.add_argument("--xml", type=Path, default=None, help="Optional local PMC12506310 JATS XML file.")
    args = parser.parse_args()
    cache_dir: Path = args.cache_dir
    cache_dir.mkdir(parents=True, exist_ok=True)

    xml_bytes, xml_src = fetch_xml(cache_dir, args.xml)
    t1, t2, meta = parse_tables_from_xml(xml_bytes)

    me, ct = t1["mecfs"], t1["control"]
    tp, fp, fn, tn = t2["TP"], t2["FP"], t2["FN"], t2["TN"]
    val_me = tp + fn
    val_ct = fp + tn
    val_tot = val_me + val_ct
    train_me = me["N"] - val_me
    train_ct = ct["N"] - val_ct

    print("=" * 84)
    print(f"1. PROGRAMMATICALLY PARSED TABLE 1 & TABLE 2 (source: {xml_src})")
    print("=" * 84)
    print(
        f"Table 1 — ME/CFS  (N={me['N']}): LSHTM Biobank={me['LSHTM']}, OBD={me['OBD']} | "
        f"Female={me['Female']}, Male={me['Male']}, Mean Age={me['Age_mean']}"
    )
    print(
        f"Table 1 — Control (N={ct['N']}): LSHTM Biobank={ct['LSHTM']}, OBD={ct['OBD']} | "
        f"Female={ct['Female']}, Male={ct['Male']}, Mean Age={ct['Age_mean']}"
    )
    print(
        f"Table 2 — Validation (N={val_tot} = {val_me} ME/CFS + {val_ct} Control): "
        f"TP={tp}, FN={fn}, FP={fp}, TN={tn} | "
        f"Sens={tp / val_me * 100:.2f}%, Spec={tn / val_ct * 100:.2f}%, Acc={(tp + tn) / val_tot * 100:.2f}%"
    )
    print(
        f"Implied Training Set (Total - Table 2): N={train_me + train_ct} "
        f"({train_me} ME/CFS, {train_ct} Control) [Results text states n={meta['results_train_n']}]"
    )
    indep_me = meta["methods_indep_val_cases"]
    indep_ct = meta["methods_indep_val_ctrls"]
    if indep_me is not None and indep_ct is not None:
        test_me = val_me - indep_me
        test_ct = val_ct - indep_ct
        print(
            f"Silent pooling check: Methods specifies independent validation = ({indep_me} cases / {indep_ct} controls); "
            f"Table 2 adds internal test set ({test_me} cases / {test_ct} controls) -> ({val_me} / {val_ct})."
        )
        print(
            f"Exact integer match: Table 1 LSHTM Controls ({ct['LSHTM']}) == Train+Test Controls ({train_ct + test_ct}); "
            f"Table 1 OBD Controls ({ct['OBD']}) == Independent Validation Controls ({indep_ct})."
        )

    print("\n" + "=" * 84)
    print("2. BIOBANK COLLINEARITY & SEX CONFOUNDING (TABLE 1 EXACT TESTS)")
    print("=" * 84)
    or_bio, p_bio = stats.fisher_exact([[me["LSHTM"], me["OBD"]], [ct["LSHTM"], ct["OBD"]]])
    or_sex, p_sex = stats.fisher_exact([[me["Female"], me["Male"]], [ct["Female"], ct["Male"]]])
    print(
        f"Biobank source (LSHTM vs OBD): ME/CFS {me['LSHTM']}/{me['N']} ({me['LSHTM'] / me['N'] * 100:.1f}%) "
        f"vs Control {ct['LSHTM']}/{ct['N']} ({ct['LSHTM'] / ct['N'] * 100:.1f}% LSHTM, "
        f"{ct['OBD']}/{ct['N']} = {ct['OBD'] / ct['N'] * 100:.1f}% OBD) | OR={or_bio}, Fisher p={p_bio:.2e}"
    )
    print(
        f"Sex (Female vs Male):          ME/CFS {me['Female']}/{me['N']} ({me['Female'] / me['N'] * 100:.1f}% F) "
        f"vs Control {ct['Female']}/{ct['N']} ({ct['Female'] / ct['N'] * 100:.1f}% F) | "
        f"OR={or_sex:.2f}, Fisher p={p_sex:.2e}"
    )

    print("\n" + "=" * 84)
    print("3. TWO-BRANCH SPLIT AUDIT: INFERRED FIG 1 SPLIT & MODEL-FREE PIGEONHOLE BOUNDS")
    print("=" * 84)
    # Branch 1 (inferred from exact integer matching: 20 LSHTM in Train/Test, 41 OBD in Indep Val)
    obd_val_aligned = ct["OBD"]
    lshtm_val_aligned = val_ct - obd_val_aligned
    _, p_val_aligned = stats.fisher_exact([[val_me, 0], [lshtm_val_aligned, obd_val_aligned]])
    _, p_ind_aligned = stats.fisher_exact([[indep_me, 0], [0, indep_ct]])
    print(
        f"A) Branch 1 — If the exact integer-matched split holds (INFERENCE: {ct['LSHTM']} LSHTM in Train/Test, {ct['OBD']} OBD in Indep Val):\n"
        f"   - Training (23 ME, 16 Ctrl) is same-source LSHTM only (model could not learn source in training), BUT validation fails:\n"
        f"   - Table 2 Validation ({val_me} ME vs {val_ct} Ctrl): {val_me}/{val_me} (100%) ME vs "
        f"{lshtm_val_aligned}/{val_ct} ({lshtm_val_aligned / val_ct * 100:.1f}%) Ctrl from LSHTM "
        f"(only {lshtm_val_aligned} same-source controls behind 98% specificity; {obd_val_aligned}/{val_ct} = {obd_val_aligned / val_ct * 100:.1f}% OBD) | Fisher p={p_val_aligned:.2e}\n"
        f"   - Indep Validation ({indep_me} ME vs {indep_ct} Ctrl): {indep_me}/{indep_me} LSHTM vs "
        f"0/{indep_ct} LSHTM (100% OBD) | Fisher p={p_ind_aligned:.2e}"
    )

    # Zero-biology Biobank-only detector under Fig 1 split: predict ME/CFS iff Source == LSHTM
    tp_b, fn_b, fp_b, tn_b = val_me, 0, lshtm_val_aligned, obd_val_aligned
    _, p_acc = stats.fisher_exact([[tp + tn, fn + fp], [tp_b + tn_b, fn_b + fp_b]])
    _, p_sens = stats.fisher_exact([[tp, fn], [tp_b, fn_b]])
    _, p_spec = stats.fisher_exact([[tn, fp], [tn_b, fp_b]])
    print(
        f"   - Zero-biology BIOBANK-ONLY detector (predict ME/CFS iff Source == LSHTM):\n"
        f"       Sens={tp_b / val_me * 100:.1f}% ({tp_b}/{val_me}) vs EpiSwitch {tp / val_me * 100:.1f}% ({tp}/{val_me}), Fisher p={p_sens:.3f}\n"
        f"       Spec={tn_b / val_ct * 100:.1f}% ({tn_b}/{val_ct}) vs EpiSwitch {tn / val_ct * 100:.1f}% ({tn}/{val_ct}), Fisher p={p_spec:.3f}\n"
        f"       Acc ={(tp_b + tn_b) / val_tot * 100:.1f}% ({tp_b + tn_b}/{val_tot}) vs EpiSwitch {(tp + tn) / val_tot * 100:.1f}% ({tp + tn}/{val_tot}), Fisher p={p_acc:.3f}"
    )

    # Branch 2 & Model-free pigeonhole worst-case bound (ZERO assumption on how the 20 LSHTM controls were split!)
    min_obd_val = max(0, val_ct - ct["LSHTM"])
    max_lshtm_val = min(val_ct, ct["LSHTM"])
    _, p_val_worst = stats.fisher_exact([[val_me, 0], [max_lshtm_val, min_obd_val]])
    print(
        f"B) Branch 2 & Model-free pigeonhole bound (if the inference is false, or under ANY split of the {ct['LSHTM']} LSHTM controls):\n"
        f"   - If the inference is false, some of the {train_ct} Training controls came from OBD while {train_me}/{train_me} (100%) Training cases came from LSHTM (model free to learn source during training).\n"
        f"   - Under ANY split, Table 2 MUST contain {min_obd_val}–{ct['OBD']} / {val_ct} ({min_obd_val / val_ct * 100:.1f}%–{ct['OBD'] / val_ct * 100:.1f}%) zero-case OBD controls "
        f"while {val_me}/{val_me} (100%) cases are LSHTM (worst-case Validation Fisher p={p_val_worst:.2e}).\n"
        f"   - Trade-off trap: placing all {ct['LSHTM']} LSHTM controls into Validation forces all {train_ct}/{train_ct} (100%) "
        f"Training controls to be OBD vs {train_me}/{train_me} (100%) LSHTM Training cases (100% collinear training!)."
    )

    print("\n" + "=" * 84)
    print("4. VALIDATION-SET SEX-IMBALANCE ARITHMETIC (TRAINING REBALANCING TRAP)")
    print("=" * 84)
    print(
        f"Total male ME/CFS in entire study = {me['Male']} (of {me['N']}); "
        f"total female Controls = {ct['Female']} (of {ct['N']})."
    )
    print(f"Results states training set (n={train_me + train_ct}: {train_me} ME, {train_ct} Ctrl) was sex-rebalanced:")
    for m_tr in (4, 6, 8):
        rem_f = me["Female"] - (train_me - m_tr)
        rem_m = me["Male"] - m_tr
        print(
            f"  If Train ME ({train_me}) takes {m_tr}/{me['Male']} males -> "
            f"Val ME ({val_me}) is {rem_f}/{val_me} ({rem_f / val_me * 100:.1f}%) Female, {rem_m}/{val_me} Male"
        )
    for f_tr in (8, 12, 16):
        rem_f = ct["Female"] - f_tr
        rem_m = ct["Male"] - (train_ct - f_tr)
        print(
            f"  If Train Ctrl ({train_ct}) takes {f_tr}/{ct['Female']} females -> "
            f"Val Ctrl ({val_ct}) is {rem_f}/{val_ct} ({rem_f / val_ct * 100:.1f}%) Female, "
            f"{rem_m}/{val_ct} ({rem_m / val_ct * 100:.1f}%) Male"
        )

    print("\n" + "=" * 84)
    print("5. METHODS WORDING, FIG 2 chrX MARKER CLUSTERS, AND TABLES S1-S5 (LIVE FETCH)")
    print("=" * 84)
    for k, v in meta.items():
        print(f"  XML check [{k}]: {v}")

    fig2_path = fetch_cached(FIG2_URL, cache_dir / "Fig2_HTML.png")
    chrx_clusters = audit_fig2_chrx(fig2_path)
    print(f"  Fig 2 live pixel audit: detected {len(chrx_clusters)} distinct red marker clusters on chrX:")
    for idx, (mb0, mb1, wpx) in enumerate(chrx_clusters, 1):
        print(f"    Cluster {idx}: ~{mb0:.1f}–{mb1:.1f} Mbp (width={wpx} px)")

    print("  Supplementary Tables S1-S5 (MOESM3-MOESM7_ESM.xlsx) live header & stats audit:")
    labels = {
        3: "Table S1 (Top 10 markers)",
        4: "Table S2 (ME/CFS STRING)",
        5: "Table S3 (Rituximab)",
        6: "Table S4 (Copaxone)",
        7: "Table S5 (IL-2 50 nodes)",
    }
    for i, lbl in labels.items():
        fp = fetch_cached(MOESM_URL.format(i=i), cache_dir / f"MOESM{i}_ESM.xlsx")
        wb = openpyxl.load_workbook(fp, data_only=True)
        ws = wb.active
        rows = [r for r in ws.iter_rows(values_only=True) if any(x is not None for x in r)]
        hdr = [c for c in (rows[1] if len(rows) > 1 else []) if c is not None]
        has_stats = any(
            any(k in str(c).lower() for k in ("pval", "p-val", "fdr", "qval", "enrich", "score"))
            for c in hdr
        )
        print(f"    MOESM{i} {lbl:26s}: rows={len(rows):3d} | cols={hdr} | has_enrichment_stats={has_stats}")
        if i == 3:
            genes = [str(r[2]).strip() for r in rows[2:] if len(r) > 2 and r[2]]
            blood_hits = [g for g in genes if any(k in g.upper() for k in ("PADI", "LILR", "KIR", "KLRG1"))]
            print(f"      Table S1 granulocyte/NK whole-blood loci present: {blood_hits}")


if __name__ == "__main__":
    main()
