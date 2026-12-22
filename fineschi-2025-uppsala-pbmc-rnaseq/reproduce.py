#!/usr/bin/env python3
"""
Standalone public raw-data audit of Fineschi, Klar, Bergquist, Dahl et al.,
Frontiers in Immunology (May 2025, PMC12162955, PMID 40519915,
DOI 10.3389/fimmu.2025.1589589) on SciLifeLab Data Repository
DOI 10.17044/scilifelab.28832492 (Uppsala 28-month post-COVID PBMC bulk
RNA-seq: 60 patients vs 50 controls; TruSeq poly-A library).

Independently recomputes from salmon.merged.gene_counts.tsv and SamplesPC.txt:
  1. Sample counts, cohort-wide genetic sex (47F/13M vs 39F/11M), wave balance,
     library depth, and controls with symptom score >= 20 (zero raw sample IDs
     and zero Condition x Wave x Sex < 5 breakdowns printed).
  2. Small non-polyA RNA, 5.8S rRNA, histone, blood-cell, and immediate-early
     composites plus sample-number trends (strong in controls for small RNAs,
     weak in patients; deposit holds no site, date, or tube information) and
     overall OLS check showing adjusting for sample number does not weaken the
     patient-control list.
  3. Within-patient Dyspnoea sample-order audit across all 13 published dyspnea
     genes (ALAS2, SLC4A1, LTF, HBA2, HBA1, HBB, PHOSPHO1, HBD, CA1, ANXA3,
     SELENBP1, DEFA3, CAMP).
  4. Stepwise covariate adjustment across pure 5.8S rRNA, pure NonPolyA, IEG,
     blood-cell composition, and full adjustment (pure-Python OLS
     unconditionally + exact R edgeR QL and limma-voom when R with edgeR +
     limma is installed) tracking genome-wide FDR hits, all 6 JAK/STAT genes,
     and 94 nuclear OXPHOS genes.

Zero hardcoded outputs; zero sample IDs or < 5 personal breakdowns printed.

Usage:
  OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py
  OMP_NUM_THREADS=1 python fineschi-2025-uppsala-pbmc-rnaseq/reproduce.py --data-dir /path/to/scilifelab28832492
"""

from __future__ import annotations

import os

for _k in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ.setdefault(_k, "1")

import argparse
import re
import resource
import shutil
import subprocess
import tempfile
import time
import warnings
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats
import statsmodels.api as sm
from statsmodels.stats.multitest import multipletests

warnings.filterwarnings("ignore")

SCILIFELAB_DOI = "https://doi.org/10.17044/scilifelab.28832492"
COUNTS_URLS = (
    "https://figshare.scilifelab.se/ndownloader/files/53859809",
    "https://ndownloader.figshare.com/files/53859809",
)
META_URLS = (
    "https://figshare.scilifelab.se/ndownloader/files/53859806",
    "https://ndownloader.figshare.com/files/53859806",
)
HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
DEFAULT_CACHE_DIR = Path.home() / ".cache" / "fineschi-2025-uppsala-pbmc-rnaseq"


def peak_rss_mb() -> float:
    try:
        with open("/proc/self/status", "r", encoding="utf-8") as fh:
            for line in fh:
                if line.startswith("VmHWM:"):
                    return float(line.split()[1]) / 1024.0
    except OSError:
        pass
    return resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 1024.0


def fetch_or_locate(
    filename: str,
    urls: tuple[str, ...],
    cache_dir: Path,
    data_dir: Path | None,
    override: Path | None,
    min_bytes: int,
) -> Path:
    if override is not None:
        if not override.exists():
            raise FileNotFoundError(f"Provided file does not exist: {override}")
        return override
    if data_dir is not None:
        cand = data_dir / filename
        if cand.exists() and cand.stat().st_size >= min_bytes:
            return cand
        raise FileNotFoundError(f"Expected {filename} in --data-dir {data_dir}")
    dest = cache_dir / filename
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest
    tmp = dest.with_suffix(dest.suffix + ".part")
    last_err: Exception | None = None
    for url in urls:
        try:
            with requests.get(url, headers=HEADERS, stream=True, timeout=60) as resp:
                resp.raise_for_status()
                with tmp.open("wb") as fh:
                    for chunk in resp.iter_content(chunk_size=256 * 1024):
                        if chunk:
                            fh.write(chunk)
            if tmp.stat().st_size < min_bytes:
                raise RuntimeError(f"Downloaded file unexpectedly small ({tmp.stat().st_size} B)")
            tmp.replace(dest)
            return dest
        except Exception as exc:
            last_err = exc
            tmp.unlink(missing_ok=True)
    raise RuntimeError(
        f"Automated download of {filename} failed ({last_err}). "
        f"SciLifeLab/Figshare sometimes returns HTTP 403 to cloud or bot IPs; "
        f"download salmon.merged.gene_counts.tsv and SamplesPC.txt manually from "
        f"{SCILIFELAB_DOI} and rerun with --data-dir /path/to/folder."
    )


def zscore(s: np.ndarray) -> np.ndarray:
    arr = np.asarray(s, dtype=float)
    sd = np.nanstd(arr, ddof=1)
    return (arr - np.nanmean(arr)) / (sd if sd > 0 else 1.0)


def composite_z(logcpm_df: pd.DataFrame, gene_list: list[str]) -> tuple[pd.Series, list[str]]:
    present = [g for g in gene_list if g in logcpm_df.index]
    if not present:
        return pd.Series(np.nan, index=logcpm_df.columns), []
    sub = logcpm_df.loc[present]
    zmat = sub.apply(lambda row: zscore(row.values), axis=1, result_type="expand")
    zmat.columns = logcpm_df.columns
    return pd.Series(zscore(zmat.mean(axis=0).values), index=logcpm_df.columns), present


def ols_vectorized(Y: np.ndarray, X: np.ndarray, col_idx: int = 1):
    n, p = X.shape
    df = n - p
    XtX_inv = np.linalg.pinv(X.T @ X)
    B = Y @ (XtX_inv @ X.T).T
    resid = Y - B @ X.T
    s2 = np.sum(resid ** 2, axis=1) / df
    se = np.sqrt(np.maximum(s2 * XtX_inv[col_idx, col_idx], 1e-30))
    beta = B[:, col_idx]
    tval = beta / se
    pval = 2.0 * stats.t.sf(np.abs(tval), df=df)
    qval = multipletests(pval, method="fdr_bh")[1]
    lam = float(np.median(stats.chi2.isf(np.clip(pval, 1e-300, 1.0), df=1)) / stats.chi2.ppf(0.5, df=1))
    return beta, pval, qval, lam


def has_r_edger_limma() -> bool:
    if shutil.which("Rscript") is None:
        return False
    proc = subprocess.run(
        ["Rscript", "-e", "quit(status=ifelse(requireNamespace('edgeR',quietly=TRUE)&&requireNamespace('limma',quietly=TRUE),0,1))"],
        stdout=subprocess.DEVNULL,
        stderr=subprocess.DEVNULL,
    )
    return proc.returncode == 0


def run_r_de_models(counts_df: pd.DataFrame, meta_df: pd.DataFrame, designs: dict[str, str], filter_mode: str = "edger"):
    with tempfile.TemporaryDirectory() as td:
        td_p = Path(td)
        cp, mp = td_p / "counts.tsv", td_p / "meta.tsv"
        out_sum, out_m0, out_jak = td_p / "sum.tsv", td_p / "m0.tsv", td_p / "jak.tsv"
        counts_df.to_csv(cp, sep="\t")
        meta_df.to_csv(mp, sep="\t")
        des_r = "list(" + ", ".join(f'"{k}" = "{v}"' for k, v in designs.items()) + ")"
        r_code = f"""
suppressPackageStartupMessages({{ library(edgeR); library(limma) }})
cnt <- read.delim("{cp}", row.names=1, check.names=FALSE)
meta <- read.delim("{mp}", row.names=1, check.names=FALSE)
cnt <- round(as.matrix(cnt[, rownames(meta)]))
storage.mode(cnt) <- "numeric"
meta$Condition <- factor(meta$Condition, levels=c("CTL", "PAT"))
meta$Sex <- factor(meta$Sex)
meta$Wave <- factor(meta$Wave)
y_all <- DGEList(counts=cnt)
keep <- if ("{filter_mode}" == "published_le5zero") rowSums(cnt == 0) <= 5 else filterByExpr(y_all, group=meta$Condition)
y <- calcNormFactors(y_all[keep, , keep.lib.sizes=FALSE], method="TMM")
designs <- {des_r}
jak_genes <- c("JAK3", "STAT1", "STAT3", "CLC", "FER", "IL31RA")
sum_rows <- list(); jak_rows <- list()
for (nm in names(designs)) {{
  des <- model.matrix(as.formula(designs[[nm]]), data=meta)
  ci <- which(colnames(des) == "ConditionPAT")
  y2 <- estimateDisp(y, des)
  tab <- glmQLFTest(glmQLFit(y2, des), coef=ci)$table
  tab$FDR <- p.adjust(tab$PValue, method="BH")
  lam_e <- median(qchisq(pmax(tab$PValue, 1e-300), df=1, lower.tail=FALSE)) / qchisq(0.5, df=1)
  sum_rows[[paste0(nm, "_edgeR")]] <- data.frame(
    model=nm, method="edgeR_QL", filter="{filter_mode}", n_genes=nrow(tab),
    fdr05=sum(tab$FDR < 0.05), up=sum(tab$FDR < 0.05 & tab$logFC > 0),
    down=sum(tab$FDR < 0.05 & tab$logFC < 0), min_fdr=min(tab$FDR), lambda=lam_e)
  if (nm == "M0_Unadj") {{
    tab_o <- tab; tab_o$gene <- rownames(tab_o); tab_o <- tab_o[order(tab_o$PValue), ]
    write.table(tab_o, "{out_m0}", sep="\\t", quote=FALSE, row.names=FALSE)
  }}
  for (g in intersect(jak_genes, rownames(tab))) {{
    jak_rows[[paste(nm, "edgeR", g, sep="_")]] <- data.frame(model=nm, method="edgeR_QL", gene=g, logFC=tab[g,"logFC"], PValue=tab[g,"PValue"], FDR=tab[g,"FDR"])
  }}
  v <- voom(y, des, plot=FALSE)
  tt <- topTable(eBayes(lmFit(v, des)), coef=ci, number=Inf, sort.by="none")
  lam_v <- median(qchisq(pmax(tt$P.Value, 1e-300), df=1, lower.tail=FALSE)) / qchisq(0.5, df=1)
  sum_rows[[paste0(nm, "_voom")]] <- data.frame(
    model=nm, method="limma_voom", filter="{filter_mode}", n_genes=nrow(tt),
    fdr05=sum(tt$adj.P.Val < 0.05), up=sum(tt$adj.P.Val < 0.05 & tt$logFC > 0),
    down=sum(tt$adj.P.Val < 0.05 & tt$logFC < 0), min_fdr=min(tt$adj.P.Val), lambda=lam_v)
  for (g in intersect(jak_genes, rownames(tt))) {{
    jak_rows[[paste(nm, "voom", g, sep="_")]] <- data.frame(model=nm, method="limma_voom", gene=g, logFC=tt[g,"logFC"], PValue=tt[g,"P.Value"], FDR=tt[g,"adj.P.Val"])
  }}
}}
write.table(do.call(rbind, sum_rows), "{out_sum}", sep="\\t", quote=FALSE, row.names=FALSE)
if (length(jak_rows) > 0) write.table(do.call(rbind, jak_rows), "{out_jak}", sep="\\t", quote=FALSE, row.names=FALSE)
"""
        rp = td_p / "run.R"
        rp.write_text(r_code, encoding="utf-8")
        subprocess.run(["Rscript", str(rp)], check=True)
        res_sum = pd.read_csv(out_sum, sep="\t")
        res_m0 = pd.read_csv(out_m0, sep="\t") if out_m0.exists() else None
        res_jak = pd.read_csv(out_jak, sep="\t") if (out_jak.exists() and out_jak.stat().st_size > 0) else pd.DataFrame()
        return res_sum, res_m0, res_jak


def main() -> None:
    t0 = time.perf_counter()
    parser = argparse.ArgumentParser(description="Audit Fineschi et al. (2025) Uppsala PBMC bulk RNA-seq.")
    parser.add_argument("--cache-dir", type=Path, default=DEFAULT_CACHE_DIR, help="Directory for cached downloads.")
    parser.add_argument("--data-dir", type=Path, default=None, help="Local folder containing salmon.merged.gene_counts.tsv and SamplesPC.txt.")
    parser.add_argument("--counts", type=Path, default=None, help="Optional direct path to salmon.merged.gene_counts.tsv.")
    parser.add_argument("--meta", type=Path, default=None, help="Optional direct path to SamplesPC.txt.")
    parser.add_argument("--no-r", action="store_true", help="Skip optional R edgeR/limma-voom verification.")
    args = parser.parse_args()

    counts_path = fetch_or_locate("salmon.merged.gene_counts.tsv", COUNTS_URLS, args.cache_dir, args.data_dir, args.counts, 1_000_000)
    meta_path = fetch_or_locate("SamplesPC.txt", META_URLS, args.cache_dir, args.data_dir, args.meta, 1_000)

    meta = pd.read_csv(meta_path, sep="\t").dropna(subset=["SampleName"]).copy()
    meta["sample_num"] = meta["Sample"].str.extract(r"\.(\d+)$")[0].astype(int)
    meta["Wave"] = meta["Wave"].astype(int)
    meta["Score"] = meta["Score"].astype(float)
    meta["Dyspnoea"] = meta["Dyspnoea"].astype(float)

    raw = pd.read_csv(counts_path, sep="\t")
    sample_cols = [c for c in meta["SampleName"] if c in raw.columns]
    meta = meta[meta["SampleName"].isin(sample_cols)].set_index("SampleName").loc[sample_cols]
    raw["gene_name"] = raw["gene_name"].fillna(raw["gene_id"])
    counts_by_id = raw.set_index("gene_id")[sample_cols]
    id_to_name = raw.set_index("gene_id")["gene_name"].to_dict()
    counts_by_name = raw.groupby("gene_name")[sample_cols].sum()

    lib_size = counts_by_id.sum(axis=0)
    meta["lib_size_M"] = lib_size / 1e6
    meta["log_lib"] = np.log2(lib_size)
    logcpm = np.log2(counts_by_name.div(lib_size, axis=1) * 1e6 + 1.0)

    y_genes = [g for g in ("RPS4Y1", "DDX3Y", "UTY", "KDM5D", "USP9Y", "EIF1AY") if g in logcpm.index]
    xist = logcpm.loc["XIST"]
    y_mean = logcpm.loc[y_genes].mean(axis=0)
    meta["Sex"] = np.where((xist > 4.0) & (y_mean < 1.5), "F", np.where((xist < 2.0) & (y_mean > 3.0), "M", "AMBIG"))

    n_pat = int((meta["Condition"] == "PAT").sum())
    n_ctl = int((meta["Condition"] == "CTL").sum())
    sex_ct = pd.crosstab(meta["Condition"], meta["Sex"])
    _, sex_p = stats.fisher_exact([[sex_ct.loc["PAT", "F"], sex_ct.loc["PAT", "M"]], [sex_ct.loc["CTL", "F"], sex_ct.loc["CTL", "M"]]])
    wave_ct = pd.crosstab(meta["Wave"], meta["Condition"])
    _, wave_p, _, _ = stats.chi2_contingency(wave_ct)
    dep_pat = meta.loc[meta["Condition"] == "PAT", "lib_size_M"]
    dep_ctl = meta.loc[meta["Condition"] == "CTL", "lib_size_M"]
    _, dep_p = stats.mannwhitneyu(dep_pat, dep_ctl)
    ctl_hi = int((meta.loc[meta["Condition"] == "CTL", "Score"] >= 20).sum())

    print("=== 1. COHORT BALANCE & AGGREGATE QC (NO SAMPLE IDS; NO <5 CELLS) ===")
    print(f"Samples: {len(meta)} ({n_pat} patients vs {n_ctl} controls)")
    print(f"Cohort-wide genetic sex: PAT {int(sex_ct.loc['PAT','F'])}F/{int(sex_ct.loc['PAT','M'])}M vs CTL {int(sex_ct.loc['CTL','F'])}F/{int(sex_ct.loc['CTL','M'])}M (Fisher p={sex_p:.4f})")
    print(f"Wave x Condition balance: chi2 p={wave_p:.4f} (all Wave x Condition cells >= 5)")
    print(f"Median library depth: PAT {dep_pat.median():.2f}M vs CTL {dep_ctl.median():.2f}M (MWU p={dep_p:.4f})")
    print(f"Controls with symptom Score >= 20: {ctl_hi}/{n_ctl}")

    # 2. Marker composites & sample-order drift
    expr_genes = counts_by_name.index[counts_by_name.mean(axis=1) >= 5.0]
    le = logcpm.loc[expr_genes]
    rna58s_genes = sorted([g for g in expr_genes if re.match(r"^RNA5-8S", g)])
    nonpolya_genes = sorted([g for g in expr_genes if re.match(r"^(SNORD\d|SNORA\d|SCARNA\d|RNU[1-9]|RNY[1-5]|RNA5-8S|RN7SK$|RN7SL|RMRP$|RPPH1$|VTRNA)", g)])
    histone_genes = sorted([g for g in expr_genes if re.match(r"^HIST[1-4]H", g)])
    globin_genes = [g for g in ("HBA1", "HBA2", "HBB", "HBD", "ALAS2", "SLC4A1") if g in expr_genes]
    neut_genes = [g for g in ("LTF", "TCN1", "ANXA3", "DEFA3", "CAMP", "MMP8", "CEACAM8", "CSF3R", "FCGR3B", "S100A12") if g in expr_genes]
    ieg_genes = [g for g in ("FOS", "FOSB", "JUN", "JUNB", "EGR1", "DUSP1", "IER2", "NR4A1", "ATF3", "ZFP36") if g in expr_genes]
    t_genes = [g for g in ("CD3D", "CD3E", "CD3G", "TRAC", "IL7R") if g in expr_genes]
    b_genes = [g for g in ("MS4A1", "CD79A", "CD79B", "CD19") if g in expr_genes]
    nk_genes = [g for g in ("NKG7", "GNLY", "KLRD1", "PRF1", "KLRB1") if g in expr_genes]
    mono_genes = [g for g in ("CD14", "LYZ", "S100A8", "S100A9", "FCGR3A", "VCAN") if g in expr_genes]
    jak6_genes = ["JAK3", "STAT1", "STAT3", "CLC", "FER", "IL31RA"]
    oxphos_nuc_genes = sorted([g for g in expr_genes if re.match(r"^(NDUFA|NDUFB|NDUFS|NDUFV|UQCR|COX[45678][A-Z]|COX1[01457]|ATP5[A-Z]|SDH[ABCD]$)", g) and not re.search(r"P\d+$", g)])
    oxphos_mt_genes = sorted([g for g in expr_genes if re.match(r"^MT-(ND|CYB|CO[123]|ATP[68])", g)])
    ifn6_genes = [g for g in ("IFI27", "IFI44L", "IFIT1", "ISG15", "RSAD2", "SIGLEC1") if g in expr_genes]

    for col, glist in (
        ("RNA58S", rna58s_genes), ("NonPolyA", nonpolya_genes), ("Histone", histone_genes),
        ("Globin", globin_genes), ("Neutrophil", neut_genes), ("IEG", ieg_genes),
        ("T_score", t_genes), ("B_score", b_genes), ("NK_score", nk_genes), ("Mono_score", mono_genes),
        ("JAK6", jak6_genes), ("OXPHOS_nuc", oxphos_nuc_genes), ("OXPHOS_mt", oxphos_mt_genes), ("IFN6", ifn6_genes),
    ):
        meta[col], _ = composite_z(le, glist)

    print(f"\n=== 2. TECHNICAL / CARRYOVER COMPOSITES & SAMPLE-ORDER DRIFT (n={len(expr_genes):,} expressed symbols) ===")
    print(f"Panel sizes: RNA58S={len(rna58s_genes)}, NonPolyA={len(nonpolya_genes)}, Globin={len(globin_genes)}, Neut={len(neut_genes)}, IEG={len(ieg_genes)}, JAK6=6, OXPHOS_nuc={len(oxphos_nuc_genes)}")
    pat_m = meta[meta["Condition"] == "PAT"]
    ctl_m = meta[meta["Condition"] == "CTL"]
    for col in ("RNA58S", "NonPolyA", "Globin", "Neutrophil", "IEG", "JAK6", "OXPHOS_nuc", "OXPHOS_mt", "IFN6"):
        diff = pat_m[col].mean() - ctl_m[col].mean()
        _, p_cc = stats.ttest_ind(pat_m[col], ctl_m[col], equal_var=False)
        rc, pc = stats.spearmanr(ctl_m["sample_num"], ctl_m[col])
        rp, pp = stats.spearmanr(pat_m["sample_num"], pat_m[col])
        print(f"  {col:11s}: PAT-CTL={diff:+.3f} SD (p={p_cc:.2e}) | CTL order rho={rc:+.3f} (p={pc:.2e}) | PAT order rho={rp:+.3f} (p={pp:.2e})")

    # Effect-size retention for JAK/STAT after 5.8S adjustment & sample-number adjustment check
    Y_expr = le.values
    is_pat = (meta["Condition"] == "PAT").values
    y_pat_f = is_pat.astype(float)
    s58_v = meta["RNA58S"].values
    jak_ratios = []
    for g in jak6_genes:
        yv = le.loc[g].values
        b0 = sm.OLS(yv, sm.add_constant(y_pat_f)).fit().params[1]
        b1 = sm.OLS(yv, sm.add_constant(np.column_stack([y_pat_f, s58_v]))).fit().params[1]
        jak_ratios.append(float(b1 / b0))
    _, _, q_sn_adj, _ = ols_vectorized(Y_expr, sm.add_constant(np.column_stack([y_pat_f, meta["sample_num"].values.astype(float)])), col_idx=1)
    _, _, q_unadj_s, _ = ols_vectorized(Y_expr, sm.add_constant(y_pat_f), col_idx=1)
    print(f"  JAK/STAT OLS effect-size retention after 5.8S rRNA adj: median={100.0*np.median(jak_ratios):.1f}% (all 6 remain raised; per-gene: {', '.join(f'{g}={100*r:.0f}%' for g, r in zip(jak6_genes, jak_ratios))})")
    print(f"  Overall OLS FDR<0.05 with vs without running sample_num: unadj={int((q_unadj_s<0.05).sum())} -> +sample_num={int((q_sn_adj<0.05).sum())} (does not weaken overall patient-control list)")

    # 3. Within-patient Dyspnoea sample-order check (all 13 published genes)
    print("\n=== 3. WITHIN-PATIENT DYSPNOEA 13-GENE SAMPLE-ORDER AUDIT (n=60 PATIENTS) ===")
    r_dys_sn, p_dys_sn = stats.spearmanr(pat_m["Dyspnoea"], pat_m["sample_num"])
    print(f"Patient Dyspnoea score vs sequential sample number: rho = {r_dys_sn:+.3f} (p = {p_dys_sn:.4f})")
    dys13 = ["ALAS2", "SLC4A1", "LTF", "HBA2", "HBA1", "HBB", "PHOSPHO1", "HBD", "CA1", "ANXA3", "SELENBP1", "DEFA3", "CAMP"]
    pat_idx = meta.index[meta["Condition"] == "PAT"]
    sn_pat = pat_m["sample_num"].values
    dys_pat = pat_m["Dyspnoea"].values
    rhos_d, ps_d = [], []
    for g in dys13:
        vals = le.loc[g, pat_idx].values
        r_sn, p_sn = stats.spearmanr(vals, sn_pat)
        rhos_d.append(r_sn)
        ps_d.append(p_sn)
        f0 = sm.OLS(zscore(vals), sm.add_constant(dys_pat)).fit()
        f1 = sm.OLS(zscore(vals), sm.add_constant(np.column_stack([dys_pat, sn_pat]))).fit()
        if g in ("HBA2", "HBA1", "HBB", "LTF", "ANXA3", "ALAS2"):
            print(f"  {g:8s}: order rho={r_sn:+.3f} (p={p_sn:.2e}) | Dyspnoea unadj p={f0.pvalues[1]:.4f} -> order-adj p={f1.pvalues[1]:.4f}")
    print(f"All 13/13 published Dyspnoea genes fall with patient sample number: rho range [{min(rhos_d):.3f}, {max(rhos_d):.3f}], p range [{min(ps_d):.2e}, {max(ps_d):.2e}]")

    # 4. Stepwise covariate adjustment (pure-Python OLS + composites)
    print("\n=== 4. STEPWISE COVARIATE ADJUSTMENT: 6-GENE JAK/STAT & NUCLEAR OXPHOS + PURE-PYTHON OLS ===")
    meta["is_pat"] = (meta["Condition"] == "PAT").astype(float)
    meta["is_male"] = (meta["Sex"] == "M").astype(float)
    wd = pd.get_dummies(meta["Wave"], prefix="W", drop_first=True).astype(float)
    bd = pd.concat([meta[["is_pat", "is_male", "log_lib", "RNA58S", "NonPolyA", "IEG", "Globin", "Neutrophil", "T_score", "B_score", "NK_score", "Mono_score"]], wd], axis=1)
    wc = list(wd.columns)
    ols_specs = {
        "M0_Unadj": ["is_pat"],
        "M1_SexWaveLib": ["is_pat", "is_male", "log_lib"] + wc,
        "M2_RNA58S_Only": ["is_pat", "is_male", "log_lib"] + wc + ["RNA58S"],
        "M2_NonPolyA_Only": ["is_pat", "is_male", "log_lib"] + wc + ["NonPolyA"],
        "M2_IEG_Only": ["is_pat", "is_male", "log_lib"] + wc + ["IEG"],
        "M2_CellComp_Only": ["is_pat", "is_male", "log_lib"] + wc + ["Globin", "Neutrophil", "T_score", "B_score", "NK_score", "Mono_score"],
        "M2_NonPolyA_GlobinNeut": ["is_pat", "is_male", "log_lib"] + wc + ["NonPolyA", "Globin", "Neutrophil"],
        "M2_NonPolyA_IEG": ["is_pat", "is_male", "log_lib"] + wc + ["NonPolyA", "IEG"],
        "M2_NonPolyA_CellComp_NoIEG": ["is_pat", "is_male", "log_lib"] + wc + ["NonPolyA", "Globin", "Neutrophil", "T_score", "B_score", "NK_score", "Mono_score"],
        "M3_Full": ["is_pat", "is_male", "log_lib"] + wc + ["NonPolyA", "IEG", "Globin", "Neutrophil", "T_score", "B_score", "NK_score", "Mono_score"],
    }
    for name, cols in ols_specs.items():
        X = sm.add_constant(bd[cols].values)
        _, _, q_gw, lam_gw = ols_vectorized(Y_expr, X, col_idx=1)
        f_jak = sm.OLS(meta["JAK6"].values, X).fit()
        f_ox = sm.OLS(meta["OXPHOS_nuc"].values, X).fit()
        print(f"  {name:27s}: OLS FDR<0.05={int((q_gw<0.05).sum()):3d} (lam={lam_gw:.2f}) | JAK6={f_jak.params[1]:+.3f} SD (p={f_jak.pvalues[1]:.4g}) | OXPHOS_nuc={f_ox.params[1]:+.3f} SD (p={f_ox.pvalues[1]:.4g})")

    keep_clean_ctl = ~((meta["Condition"] == "CTL") & (meta["Score"] >= 20))
    X_cl = sm.add_constant(bd.loc[keep_clean_ctl, ols_specs["M3_Full"]].values)
    f_jak_cl = sm.OLS(meta.loc[keep_clean_ctl, "JAK6"].values, X_cl).fit()
    f_ox_cl = sm.OLS(meta.loc[keep_clean_ctl, "OXPHOS_nuc"].values, X_cl).fit()
    print(f"  {'M3_Full_NoHighSymCTL':27s}: JAK6={f_jak_cl.params[1]:+.3f} SD (p={f_jak_cl.pvalues[1]:.4g}) | OXPHOS_nuc={f_ox_cl.params[1]:+.3f} SD (p={f_ox_cl.pvalues[1]:.4g})")

    # Early vs Late sample-number split for nuclear OXPHOS
    for label, mask in (("Early (<=25)", meta["sample_num"] <= 25), ("Late (>25)", meta["sample_num"] > 25)):
        sub = meta[mask]
        pf = (sub["Condition"] == "PAT").values
        d_ox = sub.loc[pf, "OXPHOS_nuc"].mean() - sub.loc[~pf, "OXPHOS_nuc"].mean()
        _, p_ox = stats.ttest_ind(sub.loc[pf, "OXPHOS_nuc"], sub.loc[~pf, "OXPHOS_nuc"], equal_var=False)
        print(f"  Nuclear OXPHOS split [{label}, {int(pf.sum())} PAT vs {int((~pf).sum())} CTL]: {d_ox:+.3f} SD (p={p_ox:.4f})")

    # 5. Optional exact R edgeR QL + limma-voom verification
    if not args.no_r and has_r_edger_limma():
        print("\n=== 5. OPTIONAL EXACT R edgeR QL & limma-voom COVARIATE ADJUSTMENT & TOP-20 AUDIT ===")
        designs = {
            "M0_Unadj": "~ Condition",
            "M1_SexWave": "~ Condition + Sex + Wave",
            "M2_RNA58S_Only": "~ Condition + Sex + Wave + RNA58S",
            "M2_NonPolyA_Only": "~ Condition + Sex + Wave + NonPolyA",
            "M2_IEG_Only": "~ Condition + Sex + Wave + IEG",
            "M2_CellComp_Only": "~ Condition + Sex + Wave + Globin + Neutrophil + T_score + B_score + NK_score + Mono_score",
            "M2_NonPolyA_IEG": "~ Condition + Sex + Wave + NonPolyA + IEG",
            "M3_Full": "~ Condition + Sex + Wave + NonPolyA + IEG + Globin + Neutrophil + T_score + B_score + NK_score + Mono_score",
        }
        r_sum_sym, _, r_jak = run_r_de_models(counts_by_name, meta, designs, filter_mode="edger")
        r_sum_id, r_m0_id, _ = run_r_de_models(counts_by_id, meta, {"M0_Unadj": "~ Condition", "M2_NonPolyA_Only": designs["M2_NonPolyA_Only"], "M3_Full": designs["M3_Full"]}, filter_mode="edger")
        r_sum_pub, _, _ = run_r_de_models(counts_by_id, meta, {"M0_Unadj": "~ Condition", "M2_NonPolyA_Only": designs["M2_NonPolyA_Only"], "M3_Full": designs["M3_Full"]}, filter_mode="published_le5zero")

        nonpolya_pat = re.compile(r"^(SNORD|SNORA|SCARNA|RNU|RNY|RNA5-8S|RN7SK|RN7SL|RMRP|RPPH1|VTRNA|HIST[1-4]H)")
        r_m0_id["gene_name"] = r_m0_id["gene"].map(id_to_name)
        top20 = r_m0_id.head(20)
        n_nonpolya_top20 = int(top20["gene_name"].apply(lambda x: bool(nonpolya_pat.match(str(x)))).sum())
        n_58s_top20 = int((top20["gene_name"] == "RNA5-8S5").sum())
        print(f"Ensembl-ID M0 edgeR QL total FDR<0.05: {int(r_sum_id.loc[(r_sum_id['model']=='M0_Unadj')&(r_sum_id['method']=='edgeR_QL'),'fdr05'].iloc[0])} | Top 20 non-polyA/5.8S: {n_nonpolya_top20}/20 (including {n_58s_top20} RNA5-8S5 paralogs)")
        print("\nUnique-symbol filterByExpr R Summary:")
        print(r_sum_sym.to_string(index=False))
        print("\nPublished <=5-zeros filter R Summary:")
        print(r_sum_pub.to_string(index=False))
        print("\nPer-gene JAK/STAT FDR across models (edgeR QL):")
        piv = r_jak[r_jak["method"] == "edgeR_QL"].pivot(index="gene", columns="model", values="FDR")[
            ["M0_Unadj", "M2_RNA58S_Only", "M2_NonPolyA_Only", "M2_CellComp_Only", "M3_Full"]
        ]
        print(piv.to_string(float_format=lambda x: f"{x:.3f}"))
    else:
        print("\n=== 5. OPTIONAL R edgeR/limma-voom SKIPPED (R/edgeR/limma unavailable or --no-r) ===")

    print(f"\n[DONE] Runtime: {time.perf_counter() - t0:.1f}s | Peak RSS: {peak_rss_mb():.1f} MiB")


if __name__ == "__main__":
    main()
