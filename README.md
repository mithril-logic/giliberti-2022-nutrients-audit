# Giliberti et al. (Nutrients 2022): baseline TSAT standard deviation incompatible with the trial's own inclusion rule

**Paper:** Giliberti A, Curcio A, Marchitto N, Di Lullo L, Paolozzi F, Nano F, Pironti M, Raimondi G.
*Comparison of Ferric Sodium EDTA in Combination with Vitamin C, Folic Acid, Copper Gluconate, Zinc Gluconate, and Selenomethionine as Therapeutic Option for Chronic Kidney Disease Patients with Improvement in Inflammatory Status.*
Nutrients **2022**, 14(10), 2116. DOI [10.3390/nu14102116](https://doi.org/10.3390/nu14102116) · PMCID [PMC9145680](https://pmc.ncbi.nlm.nih.gov/articles/PMC9145680/) · PMID 35631257 · [MDPI page](https://www.mdpi.com/2072-6643/14/10/2116)

**Audit by:** lordmaster (mithril-logic)

---

## Summary

This was an open-label, three-arm trial in 62 patients with moderate CKD and functional iron-deficiency anaemia: Group 1 ferrous sulfate (N = 20), Group 2 Ferachel Forte (N = 22) and Group 3 liposomal iron (N = 20).

1. **Main finding (arithmetic).** The Methods state that inclusion required **TSAT < 20%**, and the Results repeat this. Table 1 reports the Group 2 baseline TSAT as **19.95% (SD 3.07)**. If every Group 2 patient had TSAT below 20%, the largest sample SD the group could have is **0.258** (allowing for rounding of the printed mean; **0.2345** if the mean is exactly 19.95). The reported SD of 3.07 is about **11.9 times** that maximum. Even the looser Bhatia–Davis bound on [0, 20%], 1.072, is exceeded. So the inclusion rule and Table 1, as published, cannot both be true of the same set of measurements.
2. **Baseline variances differ strongly between groups.** Group 2 has the largest SD for age, eGFR, serum iron (sideremia) and CRP. Bartlett's test for equal variances gives p = 1.05e-9 (age), 2.80e-8 (eGFR), 1.29e-10 (sideremia) and 1.40e-3 (CRP).
3. **Printed baseline p-values do not match the table.** For six of the seven rows with a printed p-value, a one-way ANOVA computed from the printed means, SDs and Ns gives a different p-value (for example, sideremia 1.97e-11 vs printed 0.004; CRP 8.47e-9 vs printed 0.001). Welch ANOVA and Holm–Sidak pairwise p-values do not reproduce them either.
4. **Disclosure.** Three authors list "Medical Department, Aqma Italia S.p.A." as their affiliation, and Aqma makes the Group 2 product. Aqma also paid the article processing charge and its ethics board approved the study. The paper states: "The authors declare no conflict of interest."

These are observations about the published numbers. They do not by themselves establish why the numbers are as they are, and the possible explanations are listed below.

![Group 2 baseline TSAT vs the inclusion bound](figures/fig1_tsat_bound.png)

*Figure 1. (A) Largest SD that N = 22 TSAT values in [0, 20%) can have, plotted against the group mean (green), with the Bhatia–Davis bound on [0, 20%] (dashed blue). Groups 1 and 3 (N = 20) are shown for context and lie inside the region. Group 2 lies far above the bound. (B) The bounds for Group 2 compared with its reported SD of 3.07.*

---

## 1. The TSAT bound

### What the paper says

- Methods, inclusion criteria: "with a diagnosis of functional IDA (with Hb concentration 10 < Hb < 13 g/dL in men and 10 < Hb < 12 g/dL in women, **TSAT < 20%** and ferritin level > 100 μg/L)".
- Results: "a recent diagnosis of functional IDA (with Hb concentration < 13.0 g/dL in men and <12.0 g/dL in women, **TSAT <20%**, and ferritin level >100 μg/L)".
- Table 1, TSAT (%), mean (±SD): Group 1 **16.85 (3.15)**, Group 2 **19.95 (3.07)**, Group 3 **17.45 (4.32)**.
- Table 2 repeats the Group 2 T0 TSAT as **19.95 (3.07)**, so the value is printed twice.

### Proof

Let x₁, …, x₂₂ be the Group 2 baseline TSAT values, with mean m and sample SD s (divisor n − 1). Assume every patient met the inclusion rule, so xᵢ ≤ 20 for all i. This is slightly generous to the paper, because the rule is strictly "< 20%". TSAT cannot be negative, but the proof does not need a lower bound.

Write dᵢ = 20 − xᵢ ≥ 0. Then the dᵢ have mean d̄ = 20 − m, and because shifting and reflecting do not change spread,

  Σ (xᵢ − m)² = Σ (dᵢ − d̄)² = Σ dᵢ² − n·d̄².

For non-negative numbers with a fixed sum Σ dᵢ = n·d̄, the sum of squares Σ dᵢ² is largest when one value carries the whole sum and the rest are zero. Then Σ dᵢ² = (n·d̄)², so

  Σ (xᵢ − m)² ≤ n²·d̄² − n·d̄² = n(n − 1)·d̄²,  and therefore  **s ≤ (20 − m)·√n**.

The extreme case is 21 patients at 20% and one patient at 20 − 22·(20 − m).

| Assumption about the mean | Largest possible sample SD | Bhatia–Davis bound, TSAT in [0, 20] | Reported SD |
|---|---:|---:|---:|
| mean exactly 19.95 | (20 − 19.95)·√22 = **0.2345** | 1.022 | **3.07** |
| mean rounded to 2 d.p., so mean ≥ 19.945 | (20 − 19.945)·√22 = **0.2580** | 1.072 | **3.07** |

- With the rounding allowance, the total shortfall below 20 is at most 22 × 0.055 = 1.21 percentage points, so every value must lie in [18.79, 20].
- If the paper used the population SD (divisor n) instead, the maximum would be even smaller (0.252).
- `scripts/reproduce.py` also confirms the maximum with an independent brute-force search.
- **Bhatia–Davis inequality:** for data in [L, U], the population variance is at most (U − m)(m − L). With L = 0 and U = 20 this gives a maximum sample SD of √[(20 − m)·m·n/(n − 1)] = 1.072. This bound is looser than the sharp bound above but already rules out 3.07.
- **Popoviciu's inequality** on [0, 20] ignores the mean and only gives SD ≤ 10·√(22/21) ≈ 10.2. On its own it does **not** exclude 3.07. It becomes informative only on the interval [18.79, 20] implied by the mean.
- As an illustration only: if Group 2 were spread like a normal distribution with mean 19.95 and SD 3.07, about 49% of the group (about 10.9 of 22 patients) would have TSAT ≥ 20%. One patient far above 20% could also produce a large SD, so this is not a minimum count.
- Groups 1 and 3 (means 16.85 and 17.45, N = 20) are not constrained in this way. Their SDs (3.15 and 4.32) are well below their own sharp bounds on [0, 20] (7.30 and 6.46 allowing mean rounding; 7.29 and 6.45 exact).

### Possible explanations (none stated in the paper)

- The TSAT used to decide eligibility was measured at a different time from the baseline (T0) value in Table 1. The paper does not say this.
- Some enrolled patients did not meet the criterion (protocol deviations). None are reported.
- There is a typographical error in the Group 2 mean or SD. However, the same values appear in both Table 1 and Table 2.
- The SD column is not a standard deviation. The table header says "mean (±SD)".

Under any of these explanations, the Methods and Table 1 as published are still inconsistent with each other. The patient-level data would settle which one applies.

---

## 2. Baseline variances differ strongly between groups

The paper describes "simple randomization ... by using the Excel random function" of consecutive outpatients from three clinics. For properly randomized groups of this size, the within-group SDs should be similar.

| Table 1 row | SD Group 1 / 2 / 3 | Variance ratio (largest/smallest) | Bartlett p |
|---|---|---:|---:|
| Age (years) | 2.8 / **7.5** / 1.7 | 19.5 | 1.05e-9 |
| eGFR | 2.2 / **8.5** / 3.5 | 14.9 | 2.80e-8 |
| Sideremia | 1.96 / **7.17** / 1.87 | 14.7 | 1.29e-10 |
| CRP | 0.30 / **0.36** / 0.15 | 5.8 | 1.40e-3 |

Group 2, the arm given the manufacturer's product, has the largest SD in each of these rows. One innocent explanation is that allocation was not effectively random across centres, for example if Group 2 came mostly from one clinic. The paper does not report allocation by centre.

![Baseline p-values and within-group spread](figures/fig2_baseline_pvalues.png)

*Figure 2. (A) The baseline p-values printed in Table 1 compared with a one-way ANOVA recomputed from the printed means, SDs and Ns. (B) Between-patient coefficient of variation (SD/mean) within each group.*

---

## 3. Printed baseline p-values vs recomputed ANOVA

The Table 1 footnote reads "* One-way ANOVA Holm–Sidak test."

| Table 1 row | Recomputed one-way ANOVA p | Welch ANOVA p | Printed p |
|---|---:|---:|---|
| eGFR | 9.81e-9 | 1.04e-5 | <0.001 (consistent) |
| Hb | 1.34e-3 | 5.97e-3 | 0.023 |
| Sideremia | 1.97e-11 | 2.04e-7 | 0.004 |
| TSAT | 1.42e-2 | 7.47e-3 | 0.041 |
| Ferritin | 9.11e-2 | 3.76e-2 | 0.170 |
| CRP | 8.47e-9 | 3.40e-7 | 0.001 |
| Hepcidin | 5.01e-1 | 4.68e-1 | 0.442 |
| Age | 8.63e-3 | 4.97e-2 | – (no p printed) |

None of the six mismatched printed values equals a Holm–Sidak-adjusted pairwise p-value computed from the same summaries. The printed values may come from a different procedure, but the paper does not say which.

Minor: the Results give the overall age as 69.66 ± 5.11 years and eGFR as 43.24 ± 7.30. Pooling the three groups in Table 1 gives 69.64 ± 5.16 and 43.24 ± 7.51.

---

## 4. Other observations (weaker)

- **Very small between-patient variation.** The between-patient CV is 2.1–2.5% for hepcidin (for example 19.01 ± 0.39 ng/mL), 3.2–8.9% for CRP (for example 4.63 ± 0.15 mg/dL) and 1.3–2.1% for Hb. These are reported here as context only. Judging whether they are plausible would need assay-precision data.
- **Repeated cell.** In Table 2, Group 1 T1 hepcidin, 18.85 (0.44), is identical to Group 2 T0 hepcidin, 18.85 (0.44). This could be a coincidence.

## 5. Disclosure

- Affiliation 2 is "Medical Department, Aqma Italia S.p.A.", listed for **Annalisa Curcio** (corresponding author), **Fabiana Nano** and **Michele Pironti**.
- The Methods name the Group 2 product as "Ferachel Forte®, AQMA Italia S.p.A., Milan, Italy".
- Funding: "This research received financial support by Aqma Italia S.p.A (Milan, Italy) for covering the costs of the article processing charge."
- Ethics: the study was "approved by local ethic boards of Aqma Italia S.p.A. in Naples".
- Conflicts of Interest: "The authors declare no conflict of interest."

## 6. Related paper: Di Lullo et al. 2021 checked clean

Di Lullo et al., *Nephrology and Renal Diseases* 2021, DOI [10.15761/NRD.1000184](https://doi.org/10.15761/NRD.1000184), shares several authors and the same product. It was checked as well:

- GRIM and GRIMMER pass for all 24 mean ± SD cells in its Tables 1–2 (n = 15 per group).
- The paired-t p-values are all feasible, meaning each implies a within-patient correlation between −1 and 1.
- No table mean or SD in the 2021 paper matches a table value in Giliberti 2022.

These checks found nothing of concern in the 2021 paper, and it neither strengthens nor weakens the findings above.

## 7. Novelty

This has **not** been confirmed as the first report. PubPeer could not be checked reliably: direct requests returned 403, and the PubPeer search page returned "total: 0" even for a DOI that is known to have comments, so a negative result there means nothing. Crossref lists no correction or retraction for this DOI (checked 21 Dec 2026). No earlier public report of these issues was found by web search, but that is not proof that none exists.

---

## Reproducing

    git clone https://github.com/mithril-logic/giliberti-2022-nutrients-audit
    cd giliberti-2022-nutrients-audit
    pip install -r scripts/requirements.txt
    python3 scripts/reproduce.py --figures

The script checks the SHA-256 checksums, reads Tables 1 and 2 directly from `data/PMC9145680.xml`, checks the quoted statements against the full text, recomputes the bounds, ANOVA, Welch and Bartlett tests and the sibling-paper GRIM/GRIMMER checks, asserts the numbers quoted in this README, and regenerates `figures/`. It exits with status 0 only if every check passes. Reading the sibling PDF needs `pdftotext` (poppler-utils).

## Data

| File | Description | SHA-256 | Official source |
|---|---|---|---|
| `data/PMC9145680.xml` | JATS full text (Europe PMC / PMC) | `91e2c6719d81e913a19ef9f82b62a5f17edf93c3b6905566097519165ca2b0b8` | [Europe PMC fullTextXML](https://www.ebi.ac.uk/europepmc/webservices/rest/PMC9145680/fullTextXML) |
| `data/giliberti2022.pdf` | Publisher PDF, 9 pp. | `77ae3565ed7e99c84332085b5065e01dbb802ccfd736c2ce467a85270f6ecf65` | [MDPI PDF](https://www.mdpi.com/2072-6643/14/10/2116/pdf) |
| `data/di_lullo_2021_NRD-6-184.pdf` | Sibling paper PDF | `06aaaec271286aee4d2ae7c04a4055b5fd7acea0053b5148ef174362bd8f0405` | [OAT PDF](https://www.oatext.com/pdf/NRD-6-184.pdf) |

The article is open access under CC BY 4.0 (© 2022 the authors). See `data/MANIFEST.md`.

---

lordmaster (mithril-logic)
