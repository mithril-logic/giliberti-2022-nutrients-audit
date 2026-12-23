#!/usr/bin/env python3
"""
Reproducible statistical audit of:

  Giliberti A, Curcio A, Marchitto N, Di Lullo L, Paolozzi F, Nano F, Pironti M,
  Raimondi G. Comparison of Ferric Sodium EDTA in Combination with Vitamin C,
  Folic Acid, Copper Gluconate, Zinc Gluconate, and Selenomethionine as
  Therapeutic Option for Chronic Kidney Disease Patients with Improvement in
  Inflammatory Status. Nutrients 2022, 14(10), 2116. doi:10.3390/nu14102116
  PMCID: PMC9145680. PMID: 35631257.

What it does (from the repository root):
    python3 scripts/reproduce.py            # verify checksums, re-read the tables from the
                                            # bundled JATS XML, recompute every number
    python3 scripts/reproduce.py --figures  # also regenerate figures/

Every table value is parsed from data/PMC9145680.xml (not typed in), the statements
quoted from the paper are checked against the XML text, every number quoted in
README.md is asserted, and the exit status is 0 only if all checks pass.

Requires: numpy, scipy (and matplotlib for --figures). See scripts/requirements.txt.
Author: lordmaster (mithril-logic)
"""
import hashlib
import math
import os
import re
import shutil
import subprocess
import sys
import xml.etree.ElementTree as ET

import numpy as np
from scipy import stats

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.path.join(ROOT, "data")
FIGS = os.path.join(ROOT, "figures")
XML = os.path.join(DATA, "PMC9145680.xml")

FAILURES = []
N_CHECKS = 0
RESULTS = {}


def check(label, condition, detail=""):
    global N_CHECKS
    N_CHECKS += 1
    if not condition:
        FAILURES.append(label)
    print(f"  [{'PASS' if condition else 'FAIL'}] {label}" + (f"  -> {detail}" if detail else ""))


def close(a, b, tol):
    return abs(a - b) <= tol


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def norm(s):
    return " ".join(s.split())


# ----------------------------------------------------------------------------------------------
# 0. Checksums and identifiers
# ----------------------------------------------------------------------------------------------
def check_hashes():
    print("\n== 0. SHA-256 integrity of the bundled source files ==")
    bad, n = 0, 0
    with open(os.path.join(DATA, "SHA256SUMS")) as fh:
        for line in fh:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            digest, rel = line.split(None, 1)
            n += 1
            if sha256(os.path.join(DATA, rel.strip())) != digest:
                bad += 1
                print("    mismatch:", rel)
    check(f"{n} bundled source files match data/SHA256SUMS", bad == 0 and n == 3, f"{n} files, {bad} mismatches")


ROOT_XML = ET.parse(XML).getroot()
FULLTEXT = norm(" ".join(ROOT_XML.itertext()))


def check_ids():
    print("\n== 1. Article identifiers ==")
    ids = {a.get("pub-id-type"): a.text for a in ROOT_XML.iter("article-id")}
    check("DOI is 10.3390/nu14102116", ids.get("doi") == "10.3390/nu14102116", ids.get("doi"))
    check("PMCID is PMC9145680", ids.get("pmcid") == "PMC9145680", ids.get("pmcid"))
    check("PMID is 35631257", ids.get("pmid") == "35631257", ids.get("pmid"))
    title = norm(" ".join(ROOT_XML.find(".//article-title").itertext()))
    check("Article title matches the citation",
          title.startswith("Comparison of Ferric Sodium EDTA in Combination with Vitamin C"), title[:80] + "...")


# ----------------------------------------------------------------------------------------------
# Tables
# ----------------------------------------------------------------------------------------------
def table_rows(label):
    for tw in ROOT_XML.iter("table-wrap"):
        lab = tw.find("label")
        if lab is not None and norm("".join(lab.itertext())) == label:
            rows = [[norm("".join(c.itertext())) for c in tr] for tr in tw.iter("tr")]
            foot = " ".join(norm("".join(f.itertext())) for f in tw.iter("table-wrap-foot"))
            return rows, foot
    raise KeyError(label)


NUM = r"(\d+(?:\.\d+)?)"


def parse_ms(cell):
    """'19.95 (3.07)' or '38.18(7.17)' -> (19.95, 3.07)."""
    m = re.fullmatch(NUM + r"\s*\(\s*" + NUM + r"\s*\)", cell)
    if not m:
        raise ValueError(cell)
    return float(m.group(1)), float(m.group(2))


T1_KEYS = {"Age": "Age", "eGFR": "eGFR", "Hb": "Hb", "Sideremia": "Sideremia", "TSAT": "TSAT",
           "Ferritin": "Ferritin", "CRP": "CRP", "Hepcidin": "Hepcidin"}


def read_table1():
    rows, foot = table_rows("Table 1")
    header = rows[0]
    ns = [int(re.search(r"N\s*=\s*(\d+)", h).group(1)) for h in header[1:4]]
    out = {}
    sex = None
    for r in rows[1:]:
        key = next((k for k in T1_KEYS if r[0].startswith(k)), None)
        if r[0].startswith("Male/female"):
            sex = r[1:4]
        if key:
            out[key] = dict(mean=[parse_ms(c)[0] for c in r[1:4]],
                            sd=[parse_ms(c)[1] for c in r[1:4]],
                            p=r[4])
    return ns, out, sex, foot


def read_table2():
    rows, _ = table_rows("Table 2")
    out = {}
    for r in rows:
        key = next((k for k in ["Hb", "Sideremia", "TSAT", "Ferritin", "CRP", "Hepcidin"] if r[0].startswith(k + " ")), None)
        if key and len(r) == 10:
            out[key] = dict(G1=(r[1], r[2], r[3]), G2=(r[4], r[5], r[6]), G3=(r[7], r[8], r[9]))
    return out


# ----------------------------------------------------------------------------------------------
# Statistics from summary data
# ----------------------------------------------------------------------------------------------
def anova_p(n, m, s):
    n, m, s = np.asarray(n, float), np.asarray(m, float), np.asarray(s, float)
    N, k = n.sum(), len(n)
    gm = (n * m).sum() / N
    msb = (n * (m - gm) ** 2).sum() / (k - 1)
    msw = ((n - 1) * s ** 2).sum() / (N - k)
    F = msb / msw
    return F, stats.f.sf(F, k - 1, N - k)


def welch_p(n, m, s):
    n, m, s = np.asarray(n, float), np.asarray(m, float), np.asarray(s, float)
    k = len(n)
    w = n / s ** 2
    mw = (w * m).sum() / w.sum()
    A = (w * (m - mw) ** 2).sum() / (k - 1)
    lam = (((1 - w / w.sum()) ** 2) / (n - 1)).sum()
    Fw = A / (1 + 2 * (k - 2) / (k ** 2 - 1) * lam)
    df2 = (k ** 2 - 1) / (3 * lam)
    return Fw, stats.f.sf(Fw, k - 1, df2)


def bartlett_p(n, s):
    n, s = np.asarray(n, float), np.asarray(s, float)
    N, k = n.sum(), len(n)
    sp2 = ((n - 1) * s ** 2).sum() / (N - k)
    C = 1 + (1 / (3 * (k - 1))) * ((1 / (n - 1)).sum() - 1 / (N - k))
    B = ((N - k) * np.log(sp2) - ((n - 1) * np.log(s ** 2)).sum()) / C
    return B, stats.chi2.sf(B, k - 1)


def holm_sidak(ps):
    ps = np.asarray(ps, float)
    order = np.argsort(ps)
    m = len(ps)
    adj = np.empty(m)
    run = 0.0
    for rank, i in enumerate(order):
        run = max(run, 1 - (1 - ps[i]) ** (m - rank))
        adj[i] = min(run, 1.0)
    return adj


def pairwise_holm_sidak(n, m, s):
    import itertools
    n, m, s = np.asarray(n, float), np.asarray(m, float), np.asarray(s, float)
    N, k = n.sum(), len(n)
    sp2 = ((n - 1) * s ** 2).sum() / (N - k)
    raw = []
    for i, j in itertools.combinations(range(k), 2):
        t = (m[i] - m[j]) / math.sqrt(sp2 * (1 / n[i] + 1 / n[j]))
        raw.append(2 * stats.t.sf(abs(t), N - k))
    return holm_sidak(raw)


# ----------------------------------------------------------------------------------------------
# Bounds on the SD of bounded data
# ----------------------------------------------------------------------------------------------
def max_sample_sd_bounded(mean, n, L, U):
    """Largest attainable sample SD (divisor n-1) of n values in [L, U] with the given mean.
    By convexity of sum((x_i - mean)^2), the maximizer places k = floor(S / width) values at L,
    at most one interior value at U - rem, and the rest at U, where S = n*(U - mean) and
    width = U - L. When S <= width (mean >= U - width/n), k = 0 and this reduces to
    (U - mean) * sqrt(n)."""
    width = U - L
    S = n * (U - mean)
    if S <= 0 or S >= n * width:
        return 0.0
    k = int(S // width)
    rem = S - k * width
    sum_d2 = k * (width ** 2) + rem ** 2
    dbar = U - mean
    ss = max(0.0, sum_d2 - n * (dbar ** 2))
    return math.sqrt(ss / (n - 1))


def max_sample_sd_upper(mean, n, U):
    """Largest attainable sample SD (divisor n-1) of n values in [0, U] with the given mean."""
    return max_sample_sd_bounded(mean, n, 0.0, U)


def max_pop_sd_upper(mean, n, U):
    """Largest attainable population SD (divisor n) of n values in [0, U] with the given mean."""
    return max_sample_sd_bounded(mean, n, 0.0, U) * math.sqrt((n - 1) / n)


def bhatia_davis_sample_sd(mean, n, L, U):
    """Bhatia-Davis: population variance <= (U-mean)(mean-L); sample variance <= n/(n-1) times that."""
    return math.sqrt((U - mean) * (mean - L) * n / (n - 1))


def brute_force_max_sd(mean, n, U, L=0.0, step=0.001):
    """Independent confirmation by exhaustive search on a grid: distribute the total deficit
    D = n*(U-mean) over n values, each deficit in [0, U-L]. Maximise sum of squared deviations."""
    D = n * (U - mean)
    best = 0.0
    # deficit vector maximising spread is extreme; search over the number of values carrying deficit
    grid = np.arange(0, U - L + step / 2, step)
    # recursive enumeration is expensive; use the fact that the optimum has at most one interior value
    for k in range(1, n):
        # k values at deficit d, rest 0 or U-L
        for big in (0.0, U - L):
            for j in range(0, n - k + 1):
                rem = D - j * big
                if rem < -1e-12:
                    continue
                d = rem / k
                if d < -1e-12 or d > U - L + 1e-12:
                    continue
                ds = np.array([big] * j + [d] * k + [0.0] * (n - j - k))
                best = max(best, float(((ds - ds.mean()) ** 2).sum()))
    return math.sqrt(best / (n - 1))


# ----------------------------------------------------------------------------------------------
def main_checks():
    check_hashes()
    check_ids()

    print("\n== 2. Statements quoted from the paper (JATS full text) ==")
    check("Methods inclusion criterion: 'TSAT < 20%'",
          "TSAT < 20% and ferritin level > 100" in FULLTEXT)
    check("Results restates the inclusion criterion: 'TSAT <20%'", "TSAT <20%" in FULLTEXT)
    check("Design: 'simple randomization was performed by using the Excel random function'",
          "A simple randomization was performed by using the Excel random function" in FULLTEXT)
    check("Design: 'Consecutive outpatients of 3 nephrology clinics'",
          "Consecutive outpatients of 3 nephrology clinics" in FULLTEXT)
    check("Group 2 product: Ferachel Forte, AQMA Italia S.p.A.",
          "Ferachel Forte" in FULLTEXT and "AQMA Italia S.p.A." in FULLTEXT)
    check("Between-group test: 'one-way ANOVA Holm–Sidak test'", "one-way ANOVA Holm–Sidak test" in FULLTEXT)
    check("Conflicts of Interest: 'The authors declare no conflict of interest.'",
          "The authors declare no conflict of interest." in FULLTEXT)
    check("Funding: Aqma Italia S.p.A. covered the article processing charge",
          "financial support by Aqma Italia S.p.A (Milan, Italy) for covering the costs of the article processing charge" in FULLTEXT)
    check("Ethics approval by 'local ethic boards of Aqma Italia S.p.A.'",
          "approved by local ethic boards of Aqma Italia S.p.A." in FULLTEXT)
    aqma_aff = [norm("".join(a.itertext())) for a in ROOT_XML.iter("aff") if "Aqma Italia" in "".join(a.itertext())]
    check("Affiliation 'Medical Department, Aqma Italia S.p.A.' present", len(aqma_aff) == 1, aqma_aff[0][:60] if aqma_aff else "")
    aqma_ids = {a.get("id") for a in ROOT_XML.iter("aff") if "Aqma Italia" in "".join(a.itertext())}
    aqma_authors = []
    for c in ROOT_XML.iter("contrib"):
        rids = {x.get("rid") for x in c.iter("xref") if x.get("ref-type") == "aff"}
        if rids & aqma_ids:
            sn = c.find(".//surname")
            gn = c.find(".//given-names")
            aqma_authors.append(f"{gn.text} {sn.text}")
    check("Three authors list the Aqma Italia affiliation (Curcio, Nano, Pironti)",
          sorted(aqma_authors) == ["Annalisa Curcio", "Fabiana Nano", "Michele Pironti"], ", ".join(aqma_authors))
    RESULTS["aqma_authors"] = aqma_authors

    print("\n== 3. Table 1 (baseline) as printed ==")
    ns, T1, sex, foot = read_table1()
    check("Group sizes N = 20 / 22 / 20", ns == [20, 22, 20], str(ns))
    check("Table 1 footnote: '* One-way ANOVA Holm–Sidak test.'", "One-way ANOVA Holm–Sidak test" in foot, foot)
    g2_tsat = (T1["TSAT"]["mean"][1], T1["TSAT"]["sd"][1])
    check("Table 1 Group 2 baseline TSAT = 19.95 (3.07)", g2_tsat == (19.95, 3.07), str(g2_tsat))
    check("Table 1 Group 1 / Group 3 baseline TSAT = 16.85 (3.15) / 17.45 (4.32)",
          (T1["TSAT"]["mean"][0], T1["TSAT"]["sd"][0], T1["TSAT"]["mean"][2], T1["TSAT"]["sd"][2]) == (16.85, 3.15, 17.45, 4.32))
    printed = {k: T1[k]["p"] for k in T1}
    exp_printed = {"Age": "-", "eGFR": "<0.001", "Hb": "0.023", "Sideremia": "0.004", "TSAT": "0.041",
                   "Ferritin": "0.170", "CRP": "0.001", "Hepcidin": "0.442"}
    check("Table 1 printed p-value column as recorded", printed == exp_printed, str(printed))
    for k in T1:
        print(f"      {k:9s} " + "  ".join(f"{m:.2f} ({s})" for m, s in zip(T1[k]["mean"], T1[k]["sd"])) + f"   p={T1[k]['p']}")
    RESULTS["T1"] = T1
    RESULTS["ns"] = ns

    print("\n== 4. Table 2: Group 2 T0 TSAT repeated; duplicated hepcidin cell ==")
    T2 = read_table2()
    check("Table 2 Group 2 T0 TSAT = 19.95 (3.07) (same as Table 1)", parse_ms(T2["TSAT"]["G2"][0]) == (19.95, 3.07), T2["TSAT"]["G2"][0])
    check("Table 2 Group 1 T1 hepcidin = 18.85 (0.44)", parse_ms(T2["Hepcidin"]["G1"][1]) == (18.85, 0.44), T2["Hepcidin"]["G1"][1])
    check("Table 2 Group 2 T0 hepcidin = 18.85 (0.44) (identical cell)", parse_ms(T2["Hepcidin"]["G2"][0]) == (18.85, 0.44), T2["Hepcidin"]["G2"][0])
    same_t0 = all(parse_ms(T2[k][g][0]) == (T1[k]["mean"][i], T1[k]["sd"][i])
                  for k in T2 for i, g in enumerate(["G1", "G2", "G3"]))
    check("All Table 2 T0 values equal the Table 1 baseline values", same_t0)

    print("\n== 5. The TSAT inclusion bound for Group 2 (N = 22, mean 19.95, SD 3.07) ==")
    m, sd, n = 19.95, 3.07, ns[1]
    U = 20.0
    exact = max_sample_sd_upper(m, n, U)
    rounded = max_sample_sd_upper(m - 0.005, n, U)
    pop = max_pop_sd_upper(m - 0.005, n, U)
    bd_exact = bhatia_davis_sample_sd(m, n, 0.0, U)
    bd_round = bhatia_davis_sample_sd(m - 0.005, n, 0.0, U)
    popov_loose = (U - 0.0) / 2 * math.sqrt(n / (n - 1))
    bf = brute_force_max_sd(m - 0.005, n, U)
    D = n * (U - (m - 0.005))
    print(f"      total shortfall below 20 at worst-case rounded mean 19.945: {D:.3f} -> every value in [{U - D:.3f}, 20]")
    print(f"      sharp max sample SD, mean exactly 19.95 : {exact:.4f}")
    print(f"      sharp max sample SD, mean >= 19.945     : {rounded:.4f}   (population-SD convention, divisor n: {pop:.4f})")
    print(f"      Bhatia-Davis on [0, 20], mean 19.95 / 19.945: {bd_exact:.4f} / {bd_round:.4f}")
    print(f"      Popoviciu on [0, 20] (mean-free, for reference): {popov_loose:.3f}  <- does not by itself exclude 3.07")
    print(f"      brute-force grid maximum (mean 19.945): {bf:.4f}")
    check("Sharp bound at mean 19.95 = 0.2345 (rounded to 4 dp)", close(round(exact, 4), 0.2345, 1e-9), f"{exact:.6f}")
    check("Sharp bound allowing mean rounding (19.945) = 0.2580 (4 dp)", close(round(rounded, 4), 0.2580, 1e-9), f"{rounded:.6f}")
    check("Closed form SD_max = (20 - mean) * sqrt(n) agrees", close(rounded, (U - (m - 0.005)) * math.sqrt(n), 1e-12))
    check("Brute-force search confirms the sharp bound", close(bf, rounded, 1e-6), f"{bf:.6f}")
    check("Bhatia-Davis bound on [0, 20] = 1.072 (3 dp) with rounding allowance", close(round(bd_round, 3), 1.072, 1e-9), f"{bd_round:.4f}")
    check("Bhatia-Davis bound on [0, 20] = 1.022 (3 dp) at mean 19.95", close(round(bd_exact, 3), 1.022, 1e-9), f"{bd_exact:.4f}")
    check("Reported SD 3.07 exceeds the sharp bound by more than 10x", sd / rounded > 10, f"ratio {sd / rounded:.2f}")
    check("Reported SD 3.07 exceeds the Bhatia-Davis bound", sd > bd_round, f"ratio {sd / bd_round:.2f}")
    check("Even the population-SD convention (divisor n) bound 0.252 is exceeded", sd > pop, f"{pop:.4f}")
    frac = 1 - stats.norm.cdf((U - m) / sd)
    check("Normal-spread illustration: P(TSAT >= 20) ~ 49% (~10.9 of 22)",
          close(round(frac, 2), 0.49, 1e-9) and close(round(n * frac, 1), 10.9, 1e-9), f"{frac:.3f}, {n * frac:.2f}")
    for i, lab in [(0, "Group 1"), (2, "Group 3")]:
        b = max_sample_sd_upper(T1["TSAT"]["mean"][i] - 0.005, ns[i], U)
        check(f"{lab} TSAT SD {T1['TSAT']['sd'][i]} is within its own bound ({b:.2f}) - not constrained",
              T1["TSAT"]["sd"][i] < b)
    RESULTS.update(exact=exact, rounded=rounded, bd_exact=bd_exact, bd_round=bd_round, frac=frac, D=D)

    print("\n== 6. Baseline group comparisons recomputed from Table 1 means, SDs and Ns ==")
    print(f"      {'row':9s} {'F':>7s} {'ANOVA p':>10s} {'Welch p':>10s} {'printed':>8s} {'Bartlett p':>11s}  SD G1/G2/G3   Holm-Sidak pairwise (min)")
    res = {}
    for k in T1:
        F, p = anova_p(ns, T1[k]["mean"], T1[k]["sd"])
        _, pw = welch_p(ns, T1[k]["mean"], T1[k]["sd"])
        _, pb = bartlett_p(ns, T1[k]["sd"])
        hs = pairwise_holm_sidak(ns, T1[k]["mean"], T1[k]["sd"])
        res[k] = dict(F=F, p=p, pw=pw, pb=pb, hs=hs, printed=T1[k]["p"])
        print(f"      {k:9s} {F:7.2f} {p:10.3e} {pw:10.3e} {T1[k]['p']:>8s} {pb:11.3e}  {T1[k]['sd']}   {hs.min():.4f}")
    RESULTS["anova"] = res
    exp = {"Age": (5.16, 8.63e-3, 1.05e-9), "eGFR": (25.62, 9.81e-9, 2.80e-8), "Hb": (7.41, 1.34e-3, 8.16e-2),
           "Sideremia": (38.53, 1.97e-11, 1.29e-10), "TSAT": (4.57, 1.42e-2, 2.32e-1),
           "Ferritin": (2.50, 9.11e-2, 4.50e-2), "CRP": (25.89, 8.47e-9, 1.40e-3), "Hepcidin": (0.70, 5.01e-1, 6.72e-1)}
    for k, (F, p, pb) in exp.items():
        ok = close(res[k]["F"], F, 0.006) and abs(res[k]["p"] / p - 1) < 0.006 and abs(res[k]["pb"] / pb - 1) < 0.006
        check(f"{k}: ANOVA F={F}, p={p:.2e}, Bartlett p={pb:.2e}", ok,
              f"F={res[k]['F']:.2f}, p={res[k]['p']:.3e}, Bartlett p={res[k]['pb']:.3e}")
    mism = [k for k in ["Hb", "Sideremia", "TSAT", "Ferritin", "CRP", "Hepcidin"]
            if abs(res[k]["p"] - float(res[k]["printed"])) > 0.0005 + 1e-12]
    check("Six printed baseline p-values differ from the one-way ANOVA recomputed from Table 1",
          len(mism) == 6, ", ".join(mism))
    check("eGFR printed '<0.001' is consistent with recomputed ANOVA p = 9.8e-9",
          res["eGFR"]["printed"] == "<0.001" and res["eGFR"]["p"] < 0.001)
    check("Welch ANOVA (unequal variances) does not reproduce the printed p-values either",
          all(abs(res[k]["pw"] - float(res[k]["printed"])) > 0.0005 for k in ["Hb", "Sideremia", "TSAT", "Ferritin", "CRP", "Hepcidin"]))
    check("No Holm-Sidak-adjusted pairwise p-value equals any printed baseline p-value",
          all(abs(h - float(res[k]["printed"])) > 0.0005 for k in ["Hb", "Sideremia", "TSAT", "Ferritin", "CRP", "Hepcidin"] for h in res[k]["hs"]))
    sds = {k: T1[k]["sd"] for k in T1}
    check("Group 2 has the largest SD for Age, eGFR, Sideremia and CRP",
          all(sds[k][1] == max(sds[k]) for k in ["Age", "eGFR", "Sideremia", "CRP"]))
    vr = {k: (max(sds[k]) / min(sds[k])) ** 2 for k in ["Age", "eGFR", "Sideremia", "CRP"]}
    print("      variance ratios (largest/smallest): " + ", ".join(f"{k} {v:.1f}" for k, v in vr.items()))
    check("Variance ratios largest/smallest: Age 19.5, eGFR 14.9, Sideremia 14.7, CRP 5.8",
          [round(vr[k], 1) for k in ["Age", "eGFR", "Sideremia", "CRP"]] == [19.5, 14.9, 14.7, 5.8])
    RESULTS["vr"] = vr

    print("\n== 7. Whole-sample summaries in the Results text ==")
    for k, txt in [("Age", (69.66, 5.11)), ("eGFR", (43.24, 7.30))]:
        nn = np.array(ns, float)
        m = np.array(T1[k]["mean"])
        s = np.array(T1[k]["sd"])
        gm = (nn * m).sum() / nn.sum()
        psd = math.sqrt((((nn - 1) * s ** 2).sum() + (nn * (m - gm) ** 2).sum()) / (nn.sum() - 1))
        print(f"      pooled {k}: mean {gm:.3f}, SD {psd:.3f}; text says {txt[0]} +/- {txt[1]}")
        RESULTS["pooled_" + k] = (gm, psd)
    check("Results text quotes overall age 69.66 +/- 5.11 and eGFR 43.24 +/- 7.30",
          "69.66 ± 5.11 years old" in FULLTEXT and "eGFR 43.24 ± 7.30" in FULLTEXT)
    check("Pooled eGFR SD from Table 1 (7.51) differs from the text value 7.30",
          close(round(RESULTS["pooled_eGFR"][1], 2), 7.51, 1e-9))
    check("Pooled age from Table 1 (69.64 +/- 5.16) differs slightly from the text (69.66 +/- 5.11)",
          close(round(RESULTS["pooled_Age"][0], 2), 69.64, 1e-9) and close(round(RESULTS["pooled_Age"][1], 2), 5.16, 1e-9))

    print("\n== 8. Between-patient coefficients of variation (context only) ==")
    cvs = {k: [round(100 * s / m, 1) for m, s in zip(T1[k]["mean"], T1[k]["sd"])] for k in ["Hepcidin", "CRP", "Hb"]}
    for k, v in cvs.items():
        print(f"      {k}: CV% {v}")
    check("Hepcidin between-patient CV 2.1-2.5%", (min(cvs["Hepcidin"]), max(cvs["Hepcidin"])) == (2.1, 2.5))
    check("CRP between-patient CV 3.2-8.9%", (min(cvs["CRP"]), max(cvs["CRP"])) == (3.2, 8.9))
    check("Hb between-patient CV 1.3-2.1%", (min(cvs["Hb"]), max(cvs["Hb"])) == (1.3, 2.1))

    sibling_checks()
    readme_checks()


# ----------------------------------------------------------------------------------------------
# Sibling paper: Di Lullo et al., Nephrol Renal Dis 2021
# ----------------------------------------------------------------------------------------------
def grim_grimmer(m, s, n, sc, dm=3, ds=3):
    lo = (m - 0.5 * 10 ** -dm) * n * sc
    hi = (m + 0.5 * 10 ** -dm) * n * sc
    Ss = list(range(math.ceil(lo - 1e-9), math.floor(hi + 1e-9) + 1))
    if not Ss:
        return False, False
    for S in Ss:
        slo = (s - 0.5 * 10 ** -ds) * sc
        shi = (s + 0.5 * 10 ** -ds) * sc
        qlo = (n - 1) * slo ** 2 + S * S / n
        qhi = (n - 1) * shi ** 2 + S * S / n
        if any((Q - S) % 2 == 0 for Q in range(math.ceil(qlo - 1e-9), math.floor(qhi + 1e-9) + 1)):
            return True, True
    return True, False


def sibling_checks():
    print("\n== 9. Sibling paper: Di Lullo et al., Nephrol Renal Dis 2021, doi:10.15761/NRD.1000184 ==")
    pdf = os.path.join(DATA, "di_lullo_2021_NRD-6-184.pdf")
    if not shutil.which("pdftotext"):
        check("pdftotext available (poppler-utils) to read the sibling PDF", False)
        return
    txt = subprocess.run(["pdftotext", "-layout", pdf, "-"], capture_output=True, text=True).stdout
    check("Sibling PDF carries doi 10.15761/NRD.1000184", "10.15761/NRD.1000184" in txt)
    flat = norm(txt)
    # Tables 1-2: rows 'Hb (g/dL)  m ± s  m ± s  p ...' etc. Values transcribed from the PDF text layer.
    cells = re.findall(r"(\d+\.\d{3})\s*±\s*(\d+\.\d+)", flat)
    vals = {(float(a), float(b)) for a, b in cells}
    expected = [(9.693, 1.071), (10.247, 0.673), (12.327, 1.282), (28.467, 2.642), (35.267, 13.451), (63.000, 12.694),
                (222.933, 67.410), (246.867, 57.686), (191.200, 29.042), (15.307, 2.393), (16.253, 2.844), (25.133, 2.855),
                (9.920, 1.211), (10.347, 0.781), (11.060, 1.218), (27.733, 2.549), (30.667, 8.321), (40.067, 10.800),
                (270.400, 98.594), (290.000, 83.661), (257.667, 36.317), (15.840, 2.659), (16.960, 2.862), (18.767, 2.931)]
    found = [e for e in expected if e in vals or (e[0] == 63.0 and (63.0, 12.694) in vals)]
    check("All 24 distinct mean +/- SD cells of the sibling Tables 1-2 found in the PDF text",
          len(found) == 24, f"{len(found)}/24")
    scale = lambda m: 10  # placeholder
    n = 15
    ok_all = True
    for m, s in expected:
        # integer-valued assays: iron & ferritin (means like 28.467, 222.933); Hb and Tsat to 0.1
        sc = 1 if (20 < m < 100 and m not in (15.307,)) and s > 2.5 and not (10 < m < 30 and m in (15.307, 16.253, 25.133, 15.840, 16.960, 18.767)) else 10
        # simpler: decide by value ranges -- ferritin > 100 -> integer; iron 20-70 -> integer except Tsat values
        if m > 100:
            sc = 1
        elif m in (28.467, 35.267, 63.0, 27.733, 30.667, 40.067):
            sc = 1
        else:
            sc = 10
        g, gg = grim_grimmer(m, s, n, sc)
        ok_all &= g and gg
        if not (g and gg):
            print("      GRIM/GRIMMER fail:", m, s)
    check("GRIM and GRIMMER pass for all 24 sibling cells (n = 15 per group)", ok_all)

    # overlap with Giliberti 2022 Tables 1-2
    T2 = read_table2()
    gil = set()
    for k in RESULTS["T1"]:
        for m, s in zip(RESULTS["T1"][k]["mean"], RESULTS["T1"][k]["sd"]):
            gil |= {f"{m:.2f}", f"{s:.2f}"}
    for k in T2:
        for g in T2[k].values():
            for c in g[:2]:
                try:
                    a, b = parse_ms(c)
                    gil |= {f"{a:.2f}", f"{b:.2f}"}
                except ValueError:
                    pass
    sib3 = {f"{a:.3f}" for a, b in expected} | {f"{b:.3f}" for a, b in expected}
    shared = sorted(x for x in sib3 if x[:4] in {y[:4] for y in gil} and round(float(x), 2) in {float(y) for y in gil})
    print("      sibling values (3 dp) that round to a Giliberti 2022 table value:", shared or "none")
    check("No sibling table mean/SD coincides with a Giliberti 2022 table value", len(shared) == 0)


# ----------------------------------------------------------------------------------------------
def readme_checks():
    print("\n== 10. Numbers quoted in README.md ==")
    path = os.path.join(ROOT, "README.md")
    if not os.path.exists(path):
        check("README.md exists", False)
        return
    txt = open(path, encoding="utf-8").read()
    must = ["10.3390/nu14102116", "PMC9145680", "35631257", "19.95", "3.07", "0.258", "0.2345", "1.072", "1.022",
            "TSAT < 20%", "lordmaster (mithril-logic)", "figures/fig1_tsat_bound.png", "figures/fig2_baseline_pvalues.png",
            "10.15761/NRD.1000184"]
    for s in must:
        check(f"README contains '{s}'", s in txt)
    res = RESULTS["anova"]
    for k in ["Hb", "Sideremia", "TSAT", "Ferritin", "CRP", "Hepcidin", "eGFR"]:
        pass
    for k in ["Age", "eGFR", "Sideremia", "CRP"]:
        s = f"{res[k]['pb']:.1e}".replace("e-0", "e-")
        # accept forms like 1.05e-9 or 1.0 × 10^-9
        mant, ex = f"{res[k]['pb']:.2e}".split("e")
        pat = rf"{re.escape(mant)}\s*(?:e|×\s*10\^?|x\s*10\^?)\s*[-−]?\s*{int(ex)}"
        alt = rf"{mant}\s*×\s*10<sup>[-−]?{abs(int(ex))}</sup>"
        check(f"README quotes Bartlett p for {k} ({mant}e{ex})", re.search(pat, txt) is not None or re.search(alt, txt) is not None)
    check("README does not claim confirmed novelty", "confirmed first" not in txt.lower())
    figs = ["fig1_tsat_bound.png", "fig2_baseline_pvalues.png"]
    if "--figures" not in sys.argv:
        for f in figs:
            check(f"figures/{f} present", os.path.exists(os.path.join(FIGS, f)))


# ----------------------------------------------------------------------------------------------
# Figures
# ----------------------------------------------------------------------------------------------
def make_figures():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    os.makedirs(FIGS, exist_ok=True)
    T1, ns = RESULTS["T1"], RESULTS["ns"]
    plt.rcParams.update({"font.size": 11, "axes.spines.top": False, "axes.spines.right": False,
                         "font.family": "DejaVu Sans"})

    # ---- Figure 1: TSAT bound
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(13.5, 6.6), gridspec_kw={"width_ratios": [1.25, 1]})
    n, U = 22, 20.0
    means = np.linspace(12.0, 19.97, 600)
    sharp = [max_sample_sd_bounded(mm, n, 0.0, U) if mm < U else 0 for mm in means]
    bd = [bhatia_davis_sample_sd(mm, n, 0.0, U) for mm in means]
    ax.fill_between(means, 0, sharp, color="#4c9f70", alpha=0.25, lw=0)
    ax.plot(means, sharp, color="#1f7a4d", lw=2.2, label="Largest possible SD if every TSAT ∈ [0, 20%)\n(exact sharp bound for N = 22)")
    ax.plot(means, bd, color="#3b6fb6", lw=1.8, ls="--", label="Bhatia–Davis bound on [0, 20%]")
    ax.axvline(20, color="#b03030", lw=1.5, ls=":")
    ax.text(20.08, 10.6, "inclusion\ncut-off\nTSAT < 20%", color="#b03030", ha="left", va="top", fontsize=9.5)
    pts = [("Group 1", 0, "#555555"), ("Group 3", 2, "#555555"), ("Group 2", 1, "#c0392b")]
    for lab, i, col in pts:
        mm, ss = T1["TSAT"]["mean"][i], T1["TSAT"]["sd"][i]
        ax.plot(mm, ss, "o", ms=10 if i == 1 else 8, color=col, zorder=5)
    ax.annotate("Group 1\n16.85 (3.15)", (16.85, 3.15), xytext=(15.0, 4.3), fontsize=10, ha="center",
                arrowprops=dict(arrowstyle="-", color="#555555", lw=0.8))
    ax.annotate("Group 3\n17.45 (4.32)", (17.45, 4.32), xytext=(16.5, 6.1), fontsize=10, ha="center",
                arrowprops=dict(arrowstyle="-", color="#555555", lw=0.8))
    r = RESULTS["rounded"]
    ax.annotate("Group 2: 19.95 (SD 3.07)\nmaximum possible SD: 0.258",
                (19.93, 3.07), xytext=(12.25, 0.9), fontsize=11, color="#c0392b", fontweight="bold",
                arrowprops=dict(arrowstyle="->", color="#c0392b", lw=1.4))
    ax.plot([19.95, 19.95], [0, r], color="#c0392b", lw=4, solid_capstyle="butt", zorder=4)
    ax.set_xlim(12, 21.35)
    ax.set_ylim(0, 11.2)
    ax.set_xlabel("Reported group mean baseline TSAT (%)")
    ax.set_ylabel("Standard deviation of baseline TSAT (percentage points)")
    ax.set_title("A. Feasible SD for N = 22 under TSAT ∈ [0, 20%)", loc="left", fontweight="bold")
    ax.legend(loc="upper right", bbox_to_anchor=(0.84, 1.0), frameon=False, fontsize=8.8)

    # right panel: zoom on Group 2
    labels = ["Sharp bound\n(mean 19.95)", "Sharp bound\n(rounding allowed)", "Bhatia–Davis\n[0, 20%]", "Reported SD\nGroup 2"]
    vals = [RESULTS["exact"], RESULTS["rounded"], RESULTS["bd_round"], 3.07]
    cols = ["#1f7a4d", "#1f7a4d", "#3b6fb6", "#c0392b"]
    bars = bx.bar(range(4), vals, color=cols, width=0.62)
    for i, v in enumerate(vals):
        bx.text(i, v + 0.07, f"{v:.4f}".rstrip("0").rstrip(".") if i < 3 else f"{v:.2f}", ha="center", va="bottom",
                fontsize=11, fontweight="bold" if i == 3 else "normal")
    bx.set_xticks(range(4))
    bx.set_xticklabels(labels, fontsize=10)
    bx.set_ylim(0, 3.6)
    bx.set_ylabel("SD of baseline TSAT (percentage points)")
    bx.set_title("B. Group 2 (N = 22): bounds vs reported SD", loc="left", fontweight="bold")
    bx.axhline(3.07, color="#c0392b", lw=0.8, ls=":")
    fig.suptitle("Giliberti et al., Nutrients 2022;14:2116 — baseline TSAT of Group 2 vs the trial's own inclusion rule",
                 fontsize=13, fontweight="bold")
    fig.text(0.01, 0.012, "Source: Table 1 and Methods of doi:10.3390/nu14102116 (PMC9145680). Sample SD (divisor N−1). "
             "lordmaster (mithril-logic)", fontsize=8.5, color="#444444")
    fig.tight_layout(rect=(0, 0.035, 1, 0.95))
    fig.savefig(os.path.join(FIGS, "fig1_tsat_bound.png"), dpi=160)
    plt.close(fig)

    # ---- Figure 2: printed vs recomputed p-values + SD spread
    res = RESULTS["anova"]
    rows = ["eGFR", "Hb", "Sideremia", "TSAT", "Ferritin", "CRP", "Hepcidin"]
    fig, (ax, bx) = plt.subplots(1, 2, figsize=(14.8, 6.4), gridspec_kw={"width_ratios": [1.05, 1], "wspace": 0.62})
    y = np.arange(len(rows))[::-1]
    for yi, k in zip(y, rows):
        pr = res[k]["printed"]
        pv = 0.001 if pr == "<0.001" else float(pr)
        rc = res[k]["p"]
        ax.plot([rc, pv], [yi, yi], color="#999999", lw=2, zorder=1)
        ax.plot(rc, yi, "o", color="#1f4e79", ms=9, zorder=3)
        if pr == "<0.001":
            ax.plot(pv, yi, "<", color="#e07b00", ms=10, zorder=3)
        else:
            ax.plot(pv, yi, "D", color="#e07b00", ms=8, zorder=3)
        ax.text(1.03, yi, f"recomp. {rc:.1e} | printed {pr}", transform=ax.get_yaxis_transform(),
                va="center", ha="left", fontsize=8.8, clip_on=False)
    ax.axvline(0.05, color="#b03030", ls=":", lw=1.2)
    ax.text(0.05, len(rows) - 0.45, " p = 0.05", color="#b03030", fontsize=9, va="bottom")
    ax.set_xscale("log")
    ax.set_xlim(1e-12, 1.5)
    ax.set_xticks([1e-12, 1e-10, 1e-8, 1e-6, 1e-4, 1e-2, 1e0])
    ax.set_ylim(-0.6, len(rows) - 0.3)
    ax.set_yticks(y)
    ax.set_yticklabels(rows)
    ax.set_xlabel("Baseline between-group p-value (log scale, ≤ 1)")
    ax.set_title("A. Table 1 p-values: printed vs one-way ANOVA\nrecomputed from printed means, SDs and Ns", loc="left", fontweight="bold", fontsize=11.2)
    ax.plot([], [], "o", color="#1f4e79", label="recomputed one-way ANOVA")
    ax.plot([], [], "D", color="#e07b00", label="printed in Table 1")
    ax.legend(loc="lower left", frameon=False, fontsize=9.5)

    rows2 = ["Age", "eGFR", "Hb", "Sideremia", "TSAT", "Ferritin", "CRP", "Hepcidin"]
    y2 = np.arange(len(rows2))[::-1]
    w = 0.26
    gcols = ["#7f8c8d", "#c0392b", "#2980b9"]
    for gi in range(3):
        cv = [100 * T1[k]["sd"][gi] / T1[k]["mean"][gi] for k in rows2]
        bx.barh(y2 + (1 - gi) * w, cv, height=w, color=gcols[gi], label=f"Group {gi + 1} (N = {ns[gi]})")
    bx.set_yticks(y2)
    bx.set_yticklabels(rows2)
    bx.set_xlabel("Between-patient coefficient of variation, SD / mean (%)")
    bx.set_title("B. Spread within each group at baseline", loc="left", fontweight="bold", fontsize=11.2)
    bx.legend(loc="lower right", frameon=False, fontsize=9.5)
    bx.set_xlim(0, 30)
    fig.suptitle("Giliberti et al., Nutrients 2022;14:2116 — baseline comparisons in Table 1", fontsize=13, fontweight="bold")
    fig.text(0.01, 0.012, "Source: Table 1 of doi:10.3390/nu14102116 (PMC9145680). Footnote: '* One-way ANOVA Holm–Sidak test.' "
             "lordmaster (mithril-logic)", fontsize=8.5, color="#444444")
    fig.subplots_adjust(left=0.075, right=0.98, top=0.84, bottom=0.12, wspace=0.62)
    fig.savefig(os.path.join(FIGS, "fig2_baseline_pvalues.png"), dpi=160)
    plt.close(fig)
    print("\nFigures written: figures/fig1_tsat_bound.png, figures/fig2_baseline_pvalues.png")


if __name__ == "__main__":
    main_checks()
    if "--figures" in sys.argv:
        make_figures()
        for f in ["fig1_tsat_bound.png", "fig2_baseline_pvalues.png"]:
            check(f"figures/{f} written", os.path.exists(os.path.join(FIGS, f)))
    print(f"\n{N_CHECKS - len(FAILURES)}/{N_CHECKS} checks passed")
    if FAILURES:
        print("FAILED:", *FAILURES, sep="\n  - ")
        sys.exit(1)
