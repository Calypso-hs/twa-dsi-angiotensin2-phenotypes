# Statistical Analysis Plan (Amendment v9.0)

**Title:** Diastolic Shock Burden and Angiotensin II Response Phenotypes in Catecholamine-Refractory Septic and Vasodilatory Shock  
**Center:** Department of Anesthesia and Intensive Care, Santo Stefano Hospital, Prato — Azienda USL Toscana Centro, Italy  
**Ethics Approval:** Comitato Etico Regionale per la Sperimentazione Clinica della Regione Toscana – Sezione Area Vasta Centro (Protocol no. `23050_OSS`, 31 January 2023)  
**Reporting Guidelines:** STROBE, TRIPOD, TARGET  
**Data Lock:** 29 November 2026, 20:14 CET  
**Random Seed:** `20261127`

---

## 1. Study Objectives

1. **Objective 1 (Primary — Prognostic Derivation):** Derive and internally evaluate the 24-hour time-weighted average diastolic shock index (`TWA-DSI`) from 20-second invasive arterial monitoring as a prognostic factor for 28-day all-cause mortality, assessing incremental discrimination over baseline SOFA and arterial lactate, and comparing `TWA-DSI` against isolated `TWA-DIA` and diastolic deficit `< 60 mmHg`.
2. **Objective 2 (Secondary — Treated Cohort):** Evaluate pre-$T_0$ diastolic shock burden, early post-initiation hemodynamic trajectories, and purely descriptive 1-hour `AIMRITE` strata among angiotensin II–treated patients.
3. **Objective 3 (Secondary — Pre-Specified Effect Modification):** Test whether four physiological modifiers pre-specified from the literature (`log10` plasma renin, active CRRT at $T_0$, continuous background norepinephrine-equivalent dose [NED] at $T_0$, and pre-$T_0$ / early `TWA-DSI`) modify the overlap-weighted association between exogenous angiotensin II and 28-day mortality, applying Holm-Bonferroni multiplicity correction and ICEMAN credibility grading.

---

## 2. Eligibility, Time Zero ($T_0$) and Outcome Ascertainment

- **Population:** Consecutive adult ICU patients ($\ge 18$ years) with Sepsis-3 septic / vasodilatory shock requiring $\text{NED} \ge 0.20\ \mu\text{g/kg/min}$ expressed as **norepinephrine base** (verified against hospital pharmacy tartrate formulation per SCCM/ESICM joint task force recommendations).
- **Time Zero ($T_0$):** First intravenous administration of synthetic human angiotensin II in treated patients; assigned in conventional-vasopressor controls via sequential risk-set matching on pre-$T_0$ shock duration and NED stratum.
- **Primary Outcome:** 28-day all-cause mortality from $T_0$, ascertained via hospital discharge/admission registry linkage (24,709 hospitalizations, 2025–2026) and regional vital-status registry (capturing both in-hospital and post-discharge deaths).
- **Administrative Censoring & Outcome-Blind Sensitivity Cohorts:** Admissions still ongoing at data lock without 28-day follow-up are administratively right-censored; complete-follow-up sensitivity cohorts are defined strictly by calendar $T_0$ date ($T_0 \le 1\text{ Nov }2026$ for 28-day; $T_0 \le 31\text{ Aug }2026$ for 90-day), never by outcome status.

---

## 3. Continuous Diastolic Exposure Definitions (Objective 1)

From 20-second Edwards HemoSphere epochs filtered for physiological artifacts ($\text{DAP} \in [20, 150]\text{ mmHg}$, $\text{HR} \in [30, 220]\text{ bpm}$) and excluding all epochs within 6 hours before death a priori:

$$\text{TWA-DSI} = \frac{\sum_k (\text{HR}_k / \text{DAP}_k)\,\Delta t_k}{\sum_k \Delta t_k}$$

- **Windows:** First 24 h (primary), 6 h, and 12 h.
- **Secondary Diastolic Components:** 24-h `TWA-DIA` (per $-5\text{ mmHg}$) and 24-h diastolic deficit below $60\text{ mmHg}$ ($\max(0, 60 - \text{TWA-DIA})$, per $+5\text{ mmHg}$).
- **Sensitivity Analyses:** 30-hour landmark cohort (patients surviving $> 30\text{ h}$ with untruncated 24.0-h exposure), sinus-rhythm restriction, and expanded HemoSphere cohort.
- **Modeling:** Firth penalized logistic regression with intercept correction (`FLIC`), profile penalized likelihood ratio (`PLR`) tests, paired bootstrap $\Delta\text{AUC}$ ($B = 1,000$), apparent Brier score, and optimism-corrected calibration slope.

---

## 4. Propensity Score, Overlap Weighting and Effect Modification (Objective 3)

- **10 Pre-$T_0$ Propensity-Score Covariates:** Age, sex, `NED_T0`, pre-$T_0$ shock duration (hours), `SOFA_T0`, arterial `Lactate_T0`, arterial `pH_T0`, concomitant vasopressin at $T_0$, hydrocortisone at $T_0$, and strictly pre-$T_0$ active CRRT (`CRRT_Pre_T0_strict`).
- **Weighting:** Exact balancing overlap weights ($w_1 = 1 - e(X)$ for treated, $w_0 = e(X)$ for controls; target estimand ATO), combined with inverse probability of censoring weights (`IPCW`) for the 22 administratively right-censored November 2026 admissions.
- **Right-Censored Plasma Renin ($> 500$ and $> 2,500\text{ mIU/L}$):** Modeled on the $\log_{10}$ scale via parametric Tobit maximum likelihood on all $n = 131$ assayed patients, generating **$m = 30$ independent right-truncated normal imputations** above each sample's specific assay limit and pooling point estimates and variances via Rubin's rules.
- **Interaction Estimators & Multiplicity:** Modified Poisson regression with robust sandwich variance (`RRR` primary), Firth `FLIC` logistic regression (`ROR` secondary), and weighted Cox PH (`RHR` secondary). Nominal interaction $p$-values across the four modifiers are adjusted via the **Holm-Bonferroni** step-down procedure and graded with **ICEMAN / Sun et al. (2014)** criteria.

---

## 5. SAP Deviation Log (Supplementary Table S1)

| Version | Date | Summary of Modification and Rationale |
| :--- | :--- | :--- |
| **v1.0–v6.0** | 2026 | Removed post-$T_0$ survival filters to eliminate immortal-time / selection bias; added 30-h landmark sensitivity analysis and 3-variable `SOFA + Lactate + TWA-DSI` clinical model. |
| **v7.0–v8.1** | 29 Nov 2026 | Adopted 10-covariate pre-$T_0$ propensity score; re-opened data lock to 29 November 2026 (20:14 CET) for complete linkage with the 24,709-admission hospital discharge registry (+10 recovered 28-day deaths, +7 newly accrued patients; final $n = 508$). |
| **v9.0** | Dec 2026 | Focused primary manuscript on continuous diastolic shock burden and 4 pre-specified literature effect modifiers with Holm adjustment and ICEMAN grading; upgraded single conditional-mean renin imputation to $m = 30$ truncated-normal multiple imputation (Rubin's rules); added outcome-blind $T_0$-date complete-follow-up cohorts ($n = 480$ and $n = 442$), hourly time-varying IPCW clone-censor-weight, and multi-contribution sequential trial ($1,065$ person-trials); omitted exploratory data-driven clusters. |
