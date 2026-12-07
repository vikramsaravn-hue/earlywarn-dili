# EarlyWarn-DILI: findings summary (GSE148828, rat liver APAP, 5 h and 10 h)

Status: exploratory reanalysis. Not validated externally. Full evidence in `AUDIT_REPORT_Notebook6A.md`.

## Data and reference
- GEO est_counts reproduced exactly with Ensembl release 79 Rnor_5.0 cDNA (28,420 targets; 100% ID match; pilot r = 1.00000). Confidence: high.
- Source paper's stated reference (Rnor6.0, release 92) matches 79.7% of GEO targets. Not the index behind GEO counts. Confidence: high.
- Read length 51 nt (raw reads checked, pilot run). Source paper's "75 bp" not supported. Confidence: high for the pilot run.

## Quality
- Kidney RNA contamination in 7 liver samples (5 APAP, 2 Vehicle), graded signal (§10c). Confidence: high (marker panel); cause not proven.
- Primary model: all 32 samples, kidney score as covariate (§10e). Sensitivity: exclusion (§10d).

## Gene-level results (10 h, primary model)
- DE at padj < 0.05: 3,127 genes (1,674 up / 1,453 down). Confidence: high for direction of well-known APAP markers (Hmox1, Srxn1, Mt2A, Cdkn1a).
- Reproduced in source paper's own table (Supplement 5): r = 0.857 on log2FC over 9,870 genes; all 1,978 shared significant genes agree in sign. Confidence: high (same raw data, different method; not independent). §10s.
- Independent directional check, GSE205202 (rat liver microarray, APAP 1,000 mg/kg vs vehicle, n = 5/group, 9 h, nearest to our 10 h): r = 0.41 on 9,285 shared genes; 64% sign agreement. Microarray, different timepoint, different platform. Direction only, not magnitude. Confidence: moderate (§10w).

## Pathway results (10 h)
- Sterol and steroid biosynthesis suppressed (Fdft1, Hmgcs1, Dhcr7, Idi1, Sqle). Survives ribosome-gene removal. Present in source paper's data; partly described in its text as "lipid metabolism". Confidence: moderate-high. Not novel.
  - GSE205202 at 9 h: Fdft1 −2.12, Dhcr7 −1.66, Hmgcs1 −0.93, Mvd −0.48 replicate in direction. Idi1 (+0.99) and Sqle (+0.93) do not. Partial replication.
- Ribosome biogenesis and rRNA processing up. Present in source paper's data; not in its text. Ribosome-gene removal leaves a translation signal. Confidence: moderate. Candidate unreported signal; not validated.
  - GSE205202 at 9 h: Nop56 +2.47, Gnl3 +1.80, Npm1 +1.07 replicate in direction. Replication is directional only.
- 5 h: sterol and lipid suppression only; no significant GO up-terms. Confidence: moderate.

## Not supported
- WGCNA modules: scale-free fit R² max 0.78; bootstrap module ARI median 0.36. Not reliable at n = 16 per time point. Confidence: high that modules are unstable.
- Gclc/Gclm direction: 5 h negative and 10 h positive in every model (unadjusted, kidney-excluded, primary) and in the source paper's Supplement 5 table (§10x). Kidney adjustment does not cause it. Mouse literature shows Nrf2 induction at 24–48 h; the 5 h sign does not match. Direction is consistent in this dataset; biological meaning not interpretable. Confidence: high for consistency, low for interpretation.

## Open
- No time-matched (5 h / 10 h) independent rat liver RNA-seq found (re-searched; see REANALYSIS_REPORT.md).
- GSE122315 (in vivo rat liver RNA-seq, APAP 1000 mg/kg, n = 3 vs n = 3 vehicle, 5-day repeated dosing): vs our 10 h primary, r = 0.214 on shared genes, 76% sign agreement on 169 shared significant genes. Sterol-down markers Hmgcs1, Cyp51, Sqle significant in same direction. Ribosome support weak. Different dosing regime; directional only. Confidence: low to moderate.
- GSE205202 (9 h, microarray) is the closest timepoint check. The 2018 Sci Rep paper (PMC6076258) has no data accession in its full text.
- Source paper's supplements 6–8 reviewed (§10y, §10z, §10z-fix, §10z-final). Metabolite-level only; no transcript DE. Supp 6: measured blood metabolomics; use fold-change columns Q (5 h) and R (10 h) only, p-value contrasts unresolved. Supp 7: measured plasma/urine log2FC with model predictions; GSSG −1.15 is plasma 10 h. Supp 8: model-predicted only. Consistent in direction with our GSH/cholesterol-related signals, but not independent confirmation.
- Gene-level novelty of the ribosome signal still needs a time-matched independent APAP rat liver dataset. Novelty framing: reanalysis finding, not a new discovery.
