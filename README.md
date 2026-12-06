# Diastolic Shock Burden and Angiotensin II Response Phenotypes in Catecholamine-Refractory Septic and Vasodilatory Shock

**Statistical Analysis Plan (v9.0) and Reproducible Analytical Code**

- **Study:** Secondary analysis of a prospective single-center observational cohort (Santo Stefano Hospital, Prato — Azienda USL Toscana Centro, Italy; Ethics Committee protocol no. `23050_OSS`, approved 31 January 2023).
- **Corresponding Author:** Iacopo Cappellini, MD (`iacopo.cappellini@uslcentro.toscana.it`).
- **Random Seed:** `20261127`
- **Environment:** Python 3.12+ (`numpy >= 1.26`)

---

## Data Privacy Notice (GDPR)

**No patient-level clinical datasets or waveform databases are stored in this repository.**  
In accordance with European General Data Protection Regulation (GDPR) requirements and institutional Ethics Committee approval (`23050_OSS`), pseudonymized patient-level data are available from the corresponding author upon reasonable scientific request and subject to Ethics Committee authorization.

---

## Repository Structure

```text
twa-dsi-angiotensin2-phenotypes/
├── README.md                          # Study overview, input schema, and execution guide
├── SAP_v9_0.md                        # Statistical Analysis Plan (v9.0) & SAP Deviation Log (Table S1)
├── LICENSE                            # MIT License
└── analysis/
    ├── statistical_estimators.py      # Validated numerical routines (FLIC, Tobit MI, Rubin, OW, IPCW, CCW)
    └── run_manuscript_analyses.py     # End-to-end CLI pipeline reproducing Objectives 1–3 and Supplement S2–S6
```

---

## Implemented Statistical Methods

1. **Objective 1 — Continuous Diastolic Shock Burden (TRIPOD):**
   - 20-second invasive arterial waveform integration (`TWA-DSI`, `TWA-DIA`, and diastolic deficit `< 60 mmHg`) excluding the 6 hours preceding death a priori, plus a 30-hour landmark sensitivity analysis.
   - Firth penalized logistic regression with intercept correction (**FLIC**; Puhr et al., *Stat Med* 2017) and profile penalized likelihood ratio (**PLR**) tests.
   - Discrimination (`AUROC`, paired bootstrap $\Delta\text{AUC}$ with $B = 1,000$), apparent Brier score, and bootstrap optimism-corrected calibration slope.

2. **Objective 2 — Prognostic Factors in Angiotensin II–Treated Patients:**
   - Pre-$T_0$ `TWA-DSI` (Firth FLIC models adjusted for SOFA and SOFA + lactate), landmark early hemodynamic trajectories ($\Delta\text{TWA-DSI}$, bedside $\Delta\text{HR}$), and descriptive 1-hour `AIMRITE` stratified by stable background norepinephrine-equivalent dose ($\pm 10\%$) and baseline $\text{MAP}_0 < 70$ vs $\ge 70\text{ mmHg}$.

3. **Objective 3 — Four Pre-Specified Literature Effect Modifiers (ICEMAN):**
   - 10-covariate pre-$T_0$ propensity score with **overlap weighting** (Li, Morgan & Zaslavsky, *JASA* 2018) and IPCW-adjusted modified Poisson regression with robust sandwich variance (Zou, *Am J Epidemiol* 2004), plus secondary Firth OR and weighted Cox PH hazard ratios.
   - Parametric Tobit maximum-likelihood estimation on $\log_{10}$ plasma renin handling assay upper quantification limits ($> 500$ and $> 2,500\text{ mIU/L}$), followed by **$m = 30$ right-truncated normal multiple imputations** pooled via Rubin's rules.
   - Holm-Bonferroni multiplicity correction across the four interaction tests ($\log_{10}$ renin, CRRT at $T_0$, continuous NED at $T_0$, and pre-$T_0$ / early `TWA-DSI`).

4. **Contextual Target Trial Reconstructions & Bias Sensitivity (Supplement S2–S4):**
   - Outcome-blind complete-follow-up cohorts defined strictly by $T_0$ calendar date ($T_0 \le 1\text{ Nov }2026$ for 28-day; $T_0 \le 31\text{ Aug }2026$ for 90-day).
   - Hourly time-varying IPCW clone-censor-weight (**CCW**, 12-h and 24-h grace windows) and multi-contribution sequential trial across 5 shock-duration landmarks with patient-level cluster bootstrap.
   - Quantitative bias tipping-point / E-value sensitivity analyses (VanderWeele & Ding, *Ann Intern Med* 2017).

---

## Reproducing the Analyses Locally (With Authorized Dataset Access)

```bash
python analysis/run_manuscript_analyses.py \
  --cohort-csv /path/to/pseudonymized_vasodilatory_cohort.csv \
  --hemosphere-csv /path/to/pseudonymized_hemosphere_cohort.csv \
  --seed 20261127
```
