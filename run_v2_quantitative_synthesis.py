"""
Single-Source-of-Truth Quantitative Synthesis & Corpus Cleaner (v2)
Addresses all Reviewer 1, 2, 3 & External Audit (M2-M9) critiques:
  - Pre-specified uniform arm rule: highest retained Phase 3 therapeutic dose
  - Includes Bapineuzumab Study 301 (APOE4-) alongside Study 302 (APOE4+)
  - Exact trial vs. program counts (10 Phase 3 trials across 7 antibody programs)
  - Computes Mantel-Haenszel (MH) OR (sparse-event safe), RR, RD, NNH, I2,
    Leave-One-Out (LOO) sensitivity, and ARIA-H exploratory MH OR
  - Cleans the 6 off-topic stragglers from corpus_screened_prisma.csv
  - Outputs single_source_of_truth.json used programmatically by all figures,
    tables, and manuscript prose (ZERO number drift).
"""
import csv
import json
import math
from pathlib import Path

BASE = Path(__file__).resolve().parent
RAW_CSV = BASE / "corpus_raw_verified.csv"
CLEAN_CSV = BASE / "corpus_cleaned_v2.csv"
SSOT_JSON = BASE / "single_source_of_truth.json"
RCT_CSV = BASE / "v2_rct_summary.csv"

EXTRA_OFF_TOPIC_IDS = {"R046", "R072", "R100", "R137", "R144", "R149"}
OFF_TOPIC_KEYWORDS = [
    "autophagy", "hepatocyte", "hydrogelator", "hydrogel",
    "microbial infection", "nanotechnology", "metallo-β-lactamase",
    "dna nanopore", "fungal cell wall", "nucleophosmin",
    "cysteinyl cathepsin", "d-serine",
]


def clean_corpus():
    with open(RAW_CSV, encoding="utf-8") as f:
        rows = list(csv.DictReader(f))
    kept, dropped = [], []
    for r in rows:
        tl = r["Title"].lower()
        bad = r["ID"] in EXTRA_OFF_TOPIC_IDS
        if not bad:
            for kw in OFF_TOPIC_KEYWORDS:
                if kw in tl:
                    bad = True
                    break
        if bad:
            dropped.append(r)
        else:
            kept.append(r)

    fieldnames = list(rows[0].keys())
    with open(CLEAN_CSV, "w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames)
        w.writeheader()
        w.writerows(kept)

    bba_n = sum(1 for r in kept if "Biochim" in r["Journal"] or "BBA" in r["Journal"])
    return {
        "raw_hits": 6177,
        "retrieved_unique": len(rows),
        "excluded_off_topic": len(dropped),
        "retained_harvest": len(kept),
        "bba_retained": bba_n,
        "targeted_core_added": 21,
        "total_structured_corpus": len(kept) + 21,
    }


def trial_stats(a_ev, a_n, p_ev, p_n):
    a, b = a_ev, a_n - a_ev
    c, d = p_ev, p_n - p_ev
    ac, bc, cc, dc = (a + 0.5, b + 0.5, c + 0.5, d + 0.5) if min(a, b, c, d) == 0 else (a, b, c, d)
    log_or = math.log((ac * dc) / (bc * cc))
    se_or = math.sqrt(1/ac + 1/bc + 1/cc + 1/dc)
    or_val = math.exp(log_or)
    or_lo, or_hi = math.exp(log_or - 1.96 * se_or), math.exp(log_or + 1.96 * se_or)

    p1, p0 = a_ev / a_n, p_ev / p_n
    rr = (ac / (ac + bc)) / (cc / (cc + dc))
    se_rr = math.sqrt(1/ac - 1/(ac + bc) + 1/cc - 1/(cc + dc))
    rr_lo, rr_hi = math.exp(math.log(rr) - 1.96 * se_rr), math.exp(math.log(rr) + 1.96 * se_rr)

    rd = p1 - p0
    nnh = round(1.0 / rd, 1) if rd > 0.005 else None
    return {
        "a_pct": round(100.0 * p1, 1),
        "p_pct": round(100.0 * p0, 1),
        "OR": round(or_val, 2),
        "OR_lo": round(or_lo, 2),
        "OR_hi": round(or_hi, 2),
        "log_or": log_or,
        "var_or": se_or ** 2,
        "RR": round(rr, 2),
        "RR_lo": round(rr_lo, 2),
        "RR_hi": round(rr_hi, 2),
        "RD_pct": round(100.0 * rd, 1),
        "NNH": nnh,
    }


def mh_pooled_or(subset):
    """Mantel-Haenszel pooled OR with Robins-Breslow-Greenland variance & I2."""
    num = 0.0
    den = 0.0
    P_R = Q_R = P_S = Q_S = 0.0
    for t in subset:
        a, b = float(t["a_ev"]), float(t["a_n"] - t["a_ev"])
        c, d = float(t["p_ev"]), float(t["p_n"] - t["p_ev"])
        n = a + b + c + d
        R = a * d / n
        S = b * c / n
        P = (a + d) / n
        Q = (b + c) / n
        num += R
        den += S
        P_R += P * R
        Q_R += Q * R
        P_S += P * S
        Q_S += Q * S

    or_mh = num / den
    var_log = (
        P_R / (2.0 * num * num)
        + (P_S + Q_R) / (2.0 * num * den)
        + Q_S / (2.0 * den * den)
    )
    se = math.sqrt(var_log)
    lo = math.exp(math.log(or_mh) - 1.96 * se)
    hi = math.exp(math.log(or_mh) + 1.96 * se)

    # Cochran Q and I2 on inverse-variance log-OR scale
    ws = [1.0 / t["stats"]["var_or"] for t in subset]
    mu = sum(w * t["stats"]["log_or"] for w, t in zip(ws, subset)) / sum(ws)
    Q_stat = sum(w * (t["stats"]["log_or"] - mu) ** 2 for w, t in zip(ws, subset))
    df = len(subset) - 1
    I2 = max(0.0, (Q_stat - df) / Q_stat * 100.0) if df > 0 and Q_stat > 0 else 0.0

    return {
        "k": len(subset),
        "OR": round(or_mh, 2),
        "CI_lo": round(lo, 2),
        "CI_hi": round(hi, 2),
        "I2": round(I2, 1),
    }


def main():
    corpus_info = clean_corpus()

    # Pre-specified arm rule: Highest retained therapeutic dose in pivotal Phase 3 trials
    aria_e_trials = [
        {
            "Antibody": "Aducanumab", "Trial": "EMERGE + ENGAGE (integrated, 2 trials)",
            "n_trials": 2, "Dose": "10 mg/kg IV q4w", "Isotype": "IgG1",
            "Epitope": "Aβ3–7 (N-term)", "Group": "N-terminal / pGlu3",
            "a_ev": 362, "a_n": 1029, "p_ev": 29, "p_n": 1087,
            "Ref": "Salloway et al., 2022 (JAMA Neurol)",
        },
        {
            "Antibody": "Donanemab", "Trial": "TRAILBLAZER-ALZ 2 (1 trial)",
            "n_trials": 1, "Dose": "1400 mg IV q4w", "Isotype": "IgG1",
            "Epitope": "pGlu3–7 (N-trunc)", "Group": "N-terminal / pGlu3",
            "a_ev": 205, "a_n": 853, "p_ev": 17, "p_n": 874,
            "Ref": "Sims et al., 2023 (JAMA)",
        },
        {
            "Antibody": "Gantenerumab", "Trial": "GRADUATE I + II (integrated, 2 trials)",
            "n_trials": 2, "Dose": "510 mg SC q2w", "Isotype": "IgG1",
            "Epitope": "Aβ3–11 + 18–27 (bipartite)", "Group": "N-terminal / pGlu3",
            "a_ev": 248, "a_n": 993, "p_ev": 26, "p_n": 985,
            "Ref": "Bateman et al., 2023 (NEJM)",
        },
        {
            "Antibody": "Bapineuzumab (APOE4+)", "Trial": "Study 302 (1 trial)",
            "n_trials": 1, "Dose": "0.5 mg/kg IV q13w*", "Isotype": "IgG1",
            "Epitope": "Aβ1–5 (N-term)", "Group": "N-terminal / pGlu3",
            "a_ev": 109, "a_n": 650, "p_ev": 9, "p_n": 431,
            "Ref": "Salloway et al., 2014 (NEJM)",
        },
        {
            "Antibody": "Bapineuzumab (APOE4−)", "Trial": "Study 301 (1 trial)",
            "n_trials": 1, "Dose": "1.0 mg/kg IV q13w*", "Isotype": "IgG1",
            "Epitope": "Aβ1–5 (N-term)", "Group": "N-terminal / pGlu3",
            "a_ev": 24, "a_n": 253, "p_ev": 1, "p_n": 328,
            "Ref": "Salloway et al., 2014 (NEJM)",
        },
        {
            "Antibody": "Lecanemab", "Trial": "Clarity AD (1 trial)",
            "n_trials": 1, "Dose": "10 mg/kg IV q2w", "Isotype": "IgG1",
            "Epitope": "Aβ1–16 (protofibril)", "Group": "N-terminal / pGlu3",
            "a_ev": 113, "a_n": 898, "p_ev": 15, "p_n": 897,
            "Ref": "van Dyck et al., 2023 (NEJM)",
        },
        {
            "Antibody": "Solanezumab", "Trial": "EXPEDITION 3 (1 trial)",
            "n_trials": 1, "Dose": "400 mg IV q4w", "Isotype": "IgG1",
            "Epitope": "Aβ16–26 (Mid-domain)", "Group": "Mid-domain",
            "a_ev": 1, "a_n": 1057, "p_ev": 2, "p_n": 1072,
            "Ref": "Honig et al., 2018 (NEJM)",
        },
        {
            "Antibody": "Crenezumab", "Trial": "CREAD 1 (1 trial)",
            "n_trials": 1, "Dose": "60 mg/kg IV q4w", "Isotype": "IgG4",
            "Epitope": "Aβ13–24 (Mid-domain)", "Group": "Mid-domain",
            "a_ev": 2, "a_n": 404, "p_ev": 2, "p_n": 409,
            "Ref": "Ostrowitzki et al., 2022 (JAMA Neurol)",
        },
    ]

    for t in aria_e_trials:
        t["stats"] = trial_stats(t["a_ev"], t["a_n"], t["p_ev"], t["p_n"])

    n_term = [t for t in aria_e_trials if t["Group"] == "N-terminal / pGlu3"]
    mid_dom = [t for t in aria_e_trials if t["Group"] == "Mid-domain"]

    mh_nterm = mh_pooled_or(n_term)
    mh_mid = mh_pooled_or(mid_dom)

    # Sensitivity: N-terminal excluding arms with <5 events in either cell (drops Bapi 301 1/328)
    n_term_ge5 = [t for t in n_term if t["a_ev"] >= 5 and t["p_ev"] >= 5]
    mh_nterm_ge5 = mh_pooled_or(n_term_ge5)

    # Leave-One-Out sensitivity on N-terminal group
    loo = []
    for i, dropped in enumerate(n_term):
        sub = [t for j, t in enumerate(n_term) if j != i]
        res = mh_pooled_or(sub)
        loo.append({"omitted": dropped["Antibody"], **res})

    # ARIA-H exploratory synthesis (4 modern Phase 3 programs with standardized MRI ARIA-H)
    aria_h_trials = [
        {"Antibody": "Aducanumab", "Trial": "EMERGE + ENGAGE (10 mg/kg, microhemorrhage)", "a_ev": 197, "a_n": 1029, "p_ev": 72, "p_n": 1087},
        {"Antibody": "Donanemab", "Trial": "TRAILBLAZER-ALZ 2 (any ARIA-H)", "a_ev": 268, "a_n": 853, "p_ev": 119, "p_n": 874},
        {"Antibody": "Gantenerumab", "Trial": "GRADUATE I + II (any ARIA-H)", "a_ev": 227, "a_n": 993, "p_ev": 121, "p_n": 985},
        {"Antibody": "Lecanemab", "Trial": "Clarity AD (any ARIA-H)", "a_ev": 152, "a_n": 898, "p_ev": 80, "p_n": 897},
    ]
    for t in aria_h_trials:
        t["stats"] = trial_stats(t["a_ev"], t["a_n"], t["p_ev"], t["p_n"])
    mh_ariah = mh_pooled_or(aria_h_trials)

    total_N = sum(t["a_n"] + t["p_n"] for t in aria_e_trials)
    total_trials = sum(t["n_trials"] for t in aria_e_trials)
    total_programs = 7

    ssot = {
        "corpus": corpus_info,
        "totals": {
            "total_participants": total_N,
            "total_datasets": len(aria_e_trials),
            "total_trials": total_trials,
            "total_programs": total_programs,
        },
        "aria_e_trials": aria_e_trials,
        "mh_aria_e_nterm": mh_nterm,
        "mh_aria_e_nterm_ge5": mh_nterm_ge5,
        "mh_aria_e_mid": mh_mid,
        "loo_nterm": loo,
        "aria_h_trials": aria_h_trials,
        "mh_aria_h_nterm": mh_ariah,
    }
    SSOT_JSON.write_text(json.dumps(ssot, indent=2), encoding="utf-8")

    with open(RCT_CSV, "w", newline="", encoding="utf-8") as f:
        cols = ["Antibody", "Trial", "Dose", "Isotype", "Epitope", "Group",
                "a_ev", "a_n", "a_pct", "p_ev", "p_n", "p_pct",
                "OR", "OR_lo", "OR_hi", "RR", "RD_pct", "NNH"]
        w = csv.DictWriter(f, fieldnames=cols)
        w.writeheader()
        for t in aria_e_trials:
            row = {k: t[k] for k in cols if k in t}
            for k in ["a_pct", "p_pct", "OR", "OR_lo", "OR_hi", "RR", "RD_pct", "NNH"]:
                row[k] = t["stats"][k]
            w.writerow(row)

    print(f"Cleaned corpus: {corpus_info['retained_harvest']} retained ({corpus_info['bba_retained']} BBA), {corpus_info['excluded_off_topic']} excluded, +{corpus_info['targeted_core_added']} core = {corpus_info['total_structured_corpus']} total.")
    print(f"Phase 3 RCTs: {total_trials} trials across {total_programs} programs, exact N = {total_N:,}")
    print(f"Exploratory MH ARIA-E (N-term/pGlu3, k={mh_nterm['k']}): OR = {mh_nterm['OR']} (95% CI {mh_nterm['CI_lo']}-{mh_nterm['CI_hi']}), I2 = {mh_nterm['I2']}%")
    print(f"Exploratory MH ARIA-E (Mid-domain, k={mh_mid['k']}): OR = {mh_mid['OR']} (95% CI {mh_mid['CI_lo']}-{mh_mid['CI_hi']}), I2 = {mh_mid['I2']}%")
    print(f"LOO range (N-term/pGlu3): OR {min(x['OR'] for x in loo)} to {max(x['OR'] for x in loo)}")
    print(f"Exploratory MH ARIA-H (N-term/pGlu3, k={mh_ariah['k']}): OR = {mh_ariah['OR']} (95% CI {mh_ariah['CI_lo']}-{mh_ariah['CI_hi']}), I2 = {mh_ariah['I2']}%")


if __name__ == "__main__":
    main()
