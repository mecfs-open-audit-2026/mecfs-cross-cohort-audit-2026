#!/usr/bin/env python3
"""
Plain-English Audit of Blinded Anti-FcRn / IgG-Modulation POTS RCTs (NCT05633407 + 3 Companion Trials)
======================================================================================================
Target clinical trials (ClinicalTrials.gov v2 REST API, live-parsed):
  1. NCT05633407 (argenx, Phase 2, Triple-Blinded, N = 53, posted 2025-05-23):
     Efgartigimod (anti-FcRn IgG depleter, 10 mg/kg IV weekly x 24 wk) vs Placebo
     in Post-COVID-19 POTS.
  2. NCT05918978 (argenx, Open-Label Extension, N = 33, TERMINATED, posted 2025-10-23):
     Rollover extension of NCT05633407 testing Placebo -> Efgartigimod crossover.
  3. NCT03919773 (Phase 2, Quadruple-Blinded Crossover, N = 30, posted 2024-09-19):
     IVIG (Gamunex-C) vs Albumin Placebo in POTS.
  4. NCT06524739 (Phase 2, Blinded, N = 16, TERMINATED early, posted 2026-04-13):
     Subcutaneous IgG (IgPro20) vs Placebo in POTS.

What hypothesis these trials test:
  Pathogenic circulating IgG autoantibodies drive Post-COVID POTS / dysautonomia,
  so strong IgG depletion (anti-FcRn) or IVIG modulation should beat placebo on
  autonomic and fatigue endpoints.

What this script fetches (100% public ClinicalTrials.gov v2 JSON; ~2 seconds total):
  Live JSON records for NCT05633407, NCT05918978, NCT03919773, and NCT06524739.

What each step tests:
  STEP 1 — Parse NCT05633407 participant flow, primary/secondary outcomes, Total
           IgG pharmacodynamic depletion, PK, and AEs/SAEs live (the registry
           record contains 0 between-arm statistical tests).
  STEP 2 — Compute exact two-tailed Welch t-tests, pooled Student t-tests, 95% CIs,
           Hedges' g, and two-tailed Fisher exact tests across all 7 clinical
           endpoints (reporting evenly that point estimates numerically favoured
           efgartigimod on 4/7 and placebo on 3/7, none significant), Total IgG
           target engagement, Week-24 missingness, and AEs.
  STEP 3 — Parse the terminated open-label extension (NCT05918978, baseline =
           extension day 1; week-24 data for 6-7 of 13 switched participants)
           with exact one-sample 95% CIs/p-values and PGI-C responder counts
           (5/5 switched improved), noting too few data to interpret.
  STEP 4 — Summarize the companion POTS IgG trials (NCT03919773 2018 IVIG in
           non-post-COVID POTS, adding rather than clearing IgG, including both
           COMPASS-31 and 7/15 vs 5/13 responder counts; and NCT06524739 IgPro20).

Privacy & reproducibility:
  Zero hardcoded trial counts or means; zero participant identifiers.
"""

from __future__ import annotations

import argparse
import json
import math
import os
import tempfile
import time
from pathlib import Path

os.environ["OMP_NUM_THREADS"] = "1"
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import pandas as pd
import requests
from scipy import stats

HEADERS = {"User-Agent": "mecfs-public-audit/1.0 (scientific replication)"}
CTGOV_API = "https://clinicaltrials.gov/api/v2/studies/{nct}"


def fetch_study(nct: str, cache_dir: Path, retries: int = 3) -> dict:
    """Download a ClinicalTrials.gov v2 study JSON once into cache_dir with retries."""
    dest = cache_dir / f"{nct}.json"
    if dest.exists() and dest.stat().st_size > 1_000:
        return json.loads(dest.read_text())
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            resp = requests.get(CTGOV_API.format(nct=nct), headers=HEADERS, timeout=25)
            resp.raise_for_status()
            dest.parent.mkdir(parents=True, exist_ok=True)
            dest.write_bytes(resp.content)
            return resp.json()
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {nct}: {last_err}")


def welch_ci(m1: float, sd1: float, n1: int, m2: float, sd2: float, n2: int) -> dict:
    """Two-tailed Welch t-test, 95% CI, Student p, and Hedges' g for (arm1 - arm2)."""
    diff = m1 - m2
    v1, v2 = (sd1 ** 2) / n1, (sd2 ** 2) / n2
    se = math.sqrt(v1 + v2)
    df = ((v1 + v2) ** 2) / ((v1 ** 2) / (n1 - 1) + (v2 ** 2) / (n2 - 1))
    t_stat = diff / se
    p_welch = float(2.0 * stats.t.sf(abs(t_stat), df))
    t_crit = float(stats.t.ppf(0.975, df))
    sp2 = (((n1 - 1) * sd1 ** 2) + ((n2 - 1) * sd2 ** 2)) / (n1 + n2 - 2)
    p_student = float(2.0 * stats.t.sf(abs(diff / math.sqrt(sp2 * (1.0 / n1 + 1.0 / n2))), n1 + n2 - 2))
    j = 1.0 - 3.0 / (4.0 * (n1 + n2 - 2) - 1.0)
    hedges_g = (diff / math.sqrt(sp2)) * j
    return dict(
        diff=diff,
        ci_lo=diff - t_crit * se,
        ci_hi=diff + t_crit * se,
        t_welch=t_stat,
        p_welch=p_welch,
        p_student=p_student,
        hedges_g=hedges_g,
    )


def fisher_2x2(k1: int, n1: int, k2: int, n2: int) -> dict:
    """Two-tailed Fisher exact test and percentage-point difference."""
    odds, p_val = stats.fisher_exact([[k1, n1 - k1], [k2, n2 - k2]], alternative="two-sided")
    return dict(
        k1=k1,
        n1=n1,
        pct1=100.0 * k1 / n1,
        k2=k2,
        n2=n2,
        pct2=100.0 * k2 / n2,
        rd_pp=100.0 * (k1 / n1 - k2 / n2),
        odds_ratio=float(odds),
        p_fisher=float(p_val),
    )


def extract_measure_dict(study: dict) -> dict[str, dict]:
    """Index resultsSection outcomeMeasures by title for live lookup."""
    oms = study.get("resultsSection", {}).get("outcomeMeasuresModule", {}).get("outcomeMeasures", [])
    return {m["title"]: m for m in oms}


def parse_two_arm_cont(measure: dict, arm1: str, arm2: str) -> tuple[float, float, int, float, float, int]:
    """Extract mean, SD, and n for two named arms from a CT.gov v2 outcome measure."""
    gmap = {g["id"]: g["title"] for g in measure.get("groups", [])}
    denoms = {}
    for dn in measure.get("denoms", []):
        for c in dn.get("counts", []):
            denoms[gmap[c["groupId"]]] = int(c["value"])
    vals = {}
    for meas in measure["classes"][0]["categories"][0]["measurements"]:
        vals[gmap[meas["groupId"]]] = (float(meas["value"]), float(meas["spread"]))
    return vals[arm1][0], vals[arm1][1], denoms[arm1], vals[arm2][0], vals[arm2][1], denoms[arm2]


def parse_two_arm_pct(measure: dict, arm1: str, arm2: str, class_idx: int = 0) -> tuple[int, int, int, int]:
    """Extract responder counts from percentage and denominator fields."""
    gmap = {g["id"]: g["title"] for g in measure.get("groups", [])}
    denoms = {}
    for dn in measure.get("denoms", []):
        for c in dn.get("counts", []):
            denoms[gmap[c["groupId"]]] = int(c["value"])
    pcts = {}
    for meas in measure["classes"][class_idx]["categories"][0]["measurements"]:
        pcts[gmap[meas["groupId"]]] = float(meas["value"])
    k1 = int(round(pcts[arm1] * denoms[arm1] / 100.0))
    k2 = int(round(pcts[arm2] * denoms[arm2] / 100.0))
    return k1, denoms[arm1], k2, denoms[arm2]


def main() -> None:
    parser = argparse.ArgumentParser(description="Live audit of NCT05633407 Efgartigimod & companion POTS RCTs")
    parser.add_argument("--cache-dir", type=Path, default=None, help="Optional cache directory")
    args = parser.parse_args()

    tmp_ctx = None
    if args.cache_dir is None:
        tmp_ctx = tempfile.TemporaryDirectory(prefix="efgartigimod_audit_")
        cache_dir = Path(tmp_ctx.name)
    else:
        cache_dir = args.cache_dir
        cache_dir.mkdir(parents=True, exist_ok=True)

    try:
        print("=" * 90)
        print("AUDIT: Efgartigimod Anti-FcRn IgG-Depletion RCT (NCT05633407) & Companion POTS Trials")
        print("=" * 90)

        # STEP 1: Fetch NCT05633407 live and audit participant flow & registry analysis count
        s_efg = fetch_study("NCT05633407", cache_dir)
        ps = s_efg["protocolSection"]
        rs = s_efg["resultsSection"]
        oms = rs["outcomeMeasuresModule"]["outcomeMeasures"]
        n_posted_analyses = sum(len(m.get("analyses", [])) for m in oms)
        pf = rs["participantFlowModule"]
        fg = {g["id"]: g["title"] for g in pf["groups"]}
        flow = {
            ms["type"]: {fg[a["groupId"]]: int(a["numSubjects"]) for a in ms["achievements"]}
            for ms in pf["periods"][0]["milestones"]
        }
        print("\n[STEP 1] NCT05633407 Design, Flow, and Registry Completeness")
        print(
            f"  Masking: {ps['designModule']['designInfo']['maskingInfo']['masking']} | "
            f"Randomized: {flow['STARTED']} | Completed study: {flow['COMPLETED']} | "
            f"Between-arm statistical tests in registry record: {n_posted_analyses}"
        )

        # STEP 2: Compute exact Welch t-tests & Fisher tests on all endpoints + PD target engagement
        print("\n[STEP 2] NCT05633407 Exact Two-Tailed Tests (Efgartigimod vs Placebo, Week 24)")
        om_map = extract_measure_dict(s_efg)
        cont_specs = [
            ("COMPASS-31 (Primary, lower=better)", "Change From Baseline to Week 24 in the COMPASS 31 (2-week Recall Version)", "lower"),
            ("MaPS Malmo POTS (Primary, lower=better)", "Change From Baseline to Week 24 in the MaPS", "lower"),
            ("PROMIS Fatigue 8a (Sec, lower=better)", "Change From Baseline to Week 24 in the PROMIS Fatigue Short Form 8a", "lower"),
            ("PROMIS Cognitive 6a (Sec, higher=better)", "Change From Baseline to Week 24 in the PROMIS Cognitive Function Short Form 6a", "higher"),
            ("Total IgG % Change (PD Target Engagement)", "Percent Change From Baseline in Total IgG Levels at Week 24", "pd"),
        ]
        cont_rows = []
        for label, title, pol in cont_specs:
            m1, sd1, n1, m2, sd2, n2 = parse_two_arm_cont(om_map[title], "Efgartigimod", "Placebo")
            res = welch_ci(m1, sd1, n1, m2, sd2, n2)
            fav = (
                "PD_DEPLETION"
                if pol == "pd"
                else ("Efgartigimod" if (res["diff"] < 0 if pol == "lower" else res["diff"] > 0) else "Placebo")
            )
            cont_rows.append(
                dict(
                    endpoint=label,
                    n_efg=n1,
                    efg_mean=m1,
                    n_pbo=n2,
                    pbo_mean=m2,
                    diff=res["diff"],
                    ci_lo=res["ci_lo"],
                    ci_hi=res["ci_hi"],
                    p_welch=res["p_welch"],
                    hedges_g=res["hedges_g"],
                    favors=fav,
                )
            )
        df_cont = pd.DataFrame(cont_rows)
        print(df_cont.round(4).to_string(index=False))

        # Categorical endpoints, primary missingness, and AEs
        k1_pgs1, n1_pgs1, k2_pgs1, n2_pgs1 = parse_two_arm_pct(
            om_map["Percentage of Participants With Improved PGI-S at Week 24"], "Efgartigimod", "Placebo", 0
        )
        k1_pgs2, n1_pgs2, k2_pgs2, n2_pgs2 = parse_two_arm_pct(
            om_map["Percentage of Participants With Improved PGI-S at Week 24"], "Efgartigimod", "Placebo", 1
        )
        k1_pgc, n1_pgc, k2_pgc, n2_pgc = parse_two_arm_pct(
            om_map["Percentage of Participants With Improved in PGI-C at Week 24"], "Efgartigimod", "Placebo", 0
        )
        ae_grps = {g["title"]: g for g in rs["adverseEventsModule"]["eventGroups"]}
        n_efg_rand, n_pbo_rand = flow["STARTED"]["Efgartigimod"], flow["STARTED"]["Placebo"]
        n_efg_c31, n_pbo_c31 = int(df_cont.iloc[0]["n_efg"]), int(df_cont.iloc[0]["n_pbo"])

        cat_specs = [
            ("PGI-S Improved (1-wk recall)", k1_pgs1, n1_pgs1, k2_pgs1, n2_pgs1),
            ("PGI-S Improved (2-wk recall)", k1_pgs2, n1_pgs2, k2_pgs2, n2_pgs2),
            ("PGI-C Improved (Week 24)", k1_pgc, n1_pgc, k2_pgc, n2_pgc),
            ("Missing Week-24 Primary Data", n_efg_rand - n_efg_c31, n_efg_rand, n_pbo_rand - n_pbo_c31, n_pbo_rand),
            ("Any TEAE", ae_grps["Efgartigimod"]["otherNumAffected"], ae_grps["Efgartigimod"]["otherNumAtRisk"],
             ae_grps["Placebo"]["otherNumAffected"], ae_grps["Placebo"]["otherNumAtRisk"]),
            ("Any TESAE", ae_grps["Efgartigimod"]["seriousNumAffected"], ae_grps["Efgartigimod"]["seriousNumAtRisk"],
             ae_grps["Placebo"]["seriousNumAffected"], ae_grps["Placebo"]["seriousNumAtRisk"]),
        ]
        df_cat = pd.DataFrame([dict(endpoint=lbl, **fisher_2x2(a, b, c, d)) for lbl, a, b, c, d in cat_specs])
        print("\n  Categorical Responders, Primary Missingness, and Safety (Exact Fisher):")
        print(df_cat[["endpoint", "k1", "n1", "pct1", "k2", "n2", "pct2", "rd_pp", "odds_ratio", "p_fisher"]].round(4).to_string(index=False))

        # STEP 3: Terminated Open-Label Extension NCT05918978 (baseline = extension day 1; small n)
        print("\n[STEP 3] Terminated Open-Label Extension NCT05918978 (Baseline = Extension Day 1; Small n)")
        s_ole = fetch_study("NCT05918978", cache_dir)
        ole_status = s_ole["protocolSection"]["statusModule"]["overallStatus"]
        ole_pf = s_ole["resultsSection"]["participantFlowModule"]
        ole_fg = {g["id"]: g["title"] for g in ole_pf["groups"]}
        ole_flow = {
            ms["type"]: {ole_fg[a["groupId"]]: int(a["numSubjects"]) for a in ms["achievements"]}
            for ms in ole_pf["periods"][0]["milestones"]
        }
        print(f"  Status: {ole_status} | Started: {ole_flow['STARTED']} | Completed: {ole_flow['COMPLETED']}")
        ole_map = extract_measure_dict(s_ole)
        for label, title in [
            ("Wk-24 Total IgG % Change", "Percent Change From Baseline in Total IgG Levels at Weeks 24 and 48"),
            ("Wk-24 COMPASS-31 Change (lower=better)", "Change From Baseline to Weeks 24 and 48 in the COMPASS 31 (2-week Recall Version)"),
            ("Wk-24 MaPS Change (lower=better)", "Change From Baseline to Weeks 24 and 48 in the MaPS"),
            ("Wk-24 PROMIS Fatigue 8a (lower=better)", "Change From Baseline to Weeks 24 and 48 in the PROMIS Fatigue Short Form 8a"),
            ("Wk-24 PROMIS Cognitive 6a (higher=better)", "Change From Baseline to Weeks 24 and 48 in the PROMIS Cognitive Function Short Form 6a"),
        ]:
            m = ole_map[title]
            gmap = {g["id"]: g["title"] for g in m["groups"]}
            denoms = {gmap[c["groupId"]]: int(c["value"]) for dn in m.get("denoms", []) for c in dn.get("counts", [])}
            parts = []
            for ms in m["classes"][0]["categories"][0]["measurements"]:
                gname = gmap[ms["groupId"]]
                mv = float(ms["value"])
                sdv = float(ms["spread"])
                nv = denoms[gname]
                se = sdv / math.sqrt(nv)
                tc = float(stats.t.ppf(0.975, nv - 1))
                p1 = float(2.0 * stats.t.sf(abs(mv / se), nv - 1))
                p_s = f"{p1:.2e}" if p1 < 1e-3 else f"{p1:.3f}"
                parts.append(f"{gname}: {mv:+.2f} [95% CI {mv - tc * se:+.2f}, {mv + tc * se:+.2f}], n={nv}, p={p_s}")
            print(f"  {label:40s} | " + " ; ".join(parts))

        pgic_ole = ole_map["Percentage of Participants With Improved PGI-C at Weeks 24 and 48"]
        pg_gmap = {g["id"]: g["title"] for g in pgic_ole["groups"]}
        pg_denoms = {pg_gmap[c["groupId"]]: int(c["value"]) for dn in pgic_ole.get("denoms", []) for c in dn.get("counts", [])}
        pg_parts = []
        for ms in pgic_ole["classes"][0]["categories"][0]["measurements"]:
            gname = pg_gmap[ms["groupId"]]
            pct = float(ms["value"])
            nv = pg_denoms[gname]
            kv = int(round(pct * nv / 100.0))
            pg_parts.append(f"{gname}: {kv}/{nv} ({pct:.1f}%)")
        print("  Wk-24 PGI-C Improved (too few data to interpret): " + " ; ".join(pg_parts))

        # STEP 4: Companion POTS IgG Trials (NCT03919773 2018 IVIG & NCT06524739 IgPro20)
        print("\n[STEP 4] Companion Blinded POTS Immunoglobulin RCTs (ClinicalTrials.gov v2)")
        s_ivig = fetch_study("NCT03919773", cache_dir)
        iv_start = s_ivig["protocolSection"]["statusModule"].get("startDateStruct", {}).get("date", "NA")
        iv_oms = s_ivig["resultsSection"]["outcomeMeasuresModule"]["outcomeMeasures"]
        iv_om = iv_oms[0]
        iv_g = {g["id"]: g["title"] for g in iv_om["groups"]}
        iv_v = {iv_g[ms["groupId"]]: ms["value"] for ms in iv_om["classes"][0]["categories"][0]["measurements"]}
        iv_p = iv_om["analyses"][0]["pValue"]
        iv_resp_om = iv_oms[1]
        iv_rg = {g["id"]: g["title"] for g in iv_resp_om["groups"]}
        iv_rden = {iv_rg[c["groupId"]]: int(c["value"]) for dn in iv_resp_om["denoms"] for c in dn["counts"]}
        iv_rcnt = {iv_rg[ms["groupId"]]: int(ms["value"]) for ms in iv_resp_om["classes"][0]["categories"][0]["measurements"]}
        iv_f = fisher_2x2(
            iv_rcnt["Treatment IVIG Arm"], iv_rden["Treatment IVIG Arm"],
            iv_rcnt["Treatment Albumin Arm"], iv_rden["Treatment Albumin Arm"],
        )
        print(
            f"  NCT03919773 (2018 non-post-COVID POTS IVIG [adds IgG] vs Albumin, start {iv_start}, "
            f"N = {s_ivig['protocolSection']['designModule']['enrollmentInfo']['count']}): "
            f"Median COMPASS-31 change = {iv_v}, Kruskal-Wallis p = {iv_p} | "
            f"Clinical improvement responders: {iv_f['k1']}/{iv_f['n1']} ({iv_f['pct1']:.1f}%) IVIG vs "
            f"{iv_f['k2']}/{iv_f['n2']} ({iv_f['pct2']:.1f}%) Albumin (numerically favoured IVIG, Fisher p = {iv_f['p_fisher']:.3f})"
        )

        s_scig = fetch_study("NCT06524739", cache_dir)
        sc_pf = s_scig["resultsSection"]["participantFlowModule"]
        sc_fg = {g["id"]: g["title"] for g in sc_pf["groups"]}
        sc_comp = {
            sc_fg[a["groupId"]]: a["numSubjects"]
            for a in sc_pf["periods"][0]["milestones"][1]["achievements"]
        }
        print(
            f"  NCT06524739 (Blinded IgPro20 SubQ IgG vs Placebo, N = {s_scig['protocolSection']['designModule']['enrollmentInfo']['count']}): "
            f"Status = {s_scig['protocolSection']['statusModule']['overallStatus']}, Period-1 completers = {sc_comp}"
        )
    finally:
        if tmp_ctx is not None:
            tmp_ctx.cleanup()


if __name__ == "__main__":
    main()
