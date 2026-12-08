# EarlyWarn-DILI: reanalysis of GSE148828 (rat liver and kidney, acetaminophen, 5 h and 10 h)

Status: exploratory reanalysis. Not externally validated. Source of record: AUDIT_REPORT_Notebook6A.md (sections §1–§10z-final). Confidence labels follow FINDINGS_SUMMARY.md.

## 1. Data and reference

- Dataset: GEO GSE148828, SRA SRP256901. Rat liver and kidney RNA-seq, single oral dose of acetaminophen (APAP) vs vehicle, 5 h and 10 h. Source paper: Pannala et al., Toxicol Appl Pharmacol 2019, PMID 30974156 (PMC6599641).
- Reads: 51 nt single-end (checked from raw reads). The source paper's "75 bp" is not supported by the data.
- Quantification: kallisto 0.42.4 against Ensembl release 79, Rnor_5.0 cDNA. This reproduces GEO est_counts exactly (pilot Pearson r = 1.00000). Ensembl release 80 (79.8% ID match) and release 92 (79.7% ID match, the source paper's stated Rnor6.0 reference) do not reproduce the GEO counts. Confidence: high.
- Gene mapping: 0 unmapped transcripts in the release-79 tx2gene. Count conservation holds.

## 2. Quality

- Kidney RNA contamination in 7 liver samples (5 APAP, 2 vehicle), graded signal from a kidney-minus-liver marker score (§10c). Cause not proven. Confidence: high for the marker panel.
- Primary model: DESeq2 on all 32 samples, design ~ kidney_log2_mean + group (§10e). Kidney-excluded sensitivity model (§10d). Confidence: high that the primary model is the appropriate analysis here.

## 3. Gene-level results (10 h, primary model)

- 3,127 genes at padj < 0.05 (1,674 up, 1,453 down). Known APAP markers move in the expected direction (Hmox1, Srxn1, Mt2A, Cdkn1a). Confidence: high.
- Agreement with the source paper's own DEG table (Supplement 5, Sleuth, FDR < 0.1): r = 0.857 on log2FC over 9,870 genes; all 1,978 shared significant genes agree in sign (§10s). Same raw data, different method. Not independent. Confidence: high.

## 4. Pathway results

- Sterol and steroid biosynthesis down at 10 h (Fdft1, Hmgcs1, Dhcr7, Idi1, Sqle). Survives kidney exclusion and ribosome-gene removal. Present in the source paper's data and partly described there as "lipid metabolism". Not novel. Confidence: moderate-high.
- Ribosome biogenesis and rRNA processing up at 10 h. Survives ribosome-gene removal as a translation signal (§10g, §10o). Present in the source paper's data; not in its text. Confidence: moderate.
- 5 h: sterol and lipid suppression only; no significant GO up-terms. Confidence: moderate.
- Gclc/Gclm: 5 h down and 10 h up in every model (unadjusted, kidney-excluded, primary) and in Supplement 5 (§10x). Kidney adjustment does not cause the pattern. Mouse literature reports Nrf2-driven induction at 24–48 h; the 5 h sign does not match. Direction is consistent in this dataset; biological meaning is not interpretable. Confidence: high for consistency, low for interpretation.

## 5. Independent check (partial)

- GSE205202: rat liver microarray, APAP 1,000 mg/kg vs vehicle, n = 5 per group, 9 h (nearest to our 10 h). This is a different study, dose, timepoint and platform (§10w).
  - Global agreement with the 10 h primary model: r = 0.41 on 9,285 shared genes; 64% sign agreement.
  - Sterol genes down: Fdft1 −2.12, Dhcr7 −1.66, Hmgcs1 −0.93, Mvd −0.48 replicate in direction. Idi1 (+0.99) and Sqle (+0.93) do not.
  - Ribosome genes up: Nop56 +2.47, Gnl3 +1.80, Npm1 +1.07 replicate in direction.
  - Direction only. Not a time-matched replication. Confidence: moderate.

## 6. Source paper supplements 6–8 (metabolite level only)

- Supplement 6 (Table S5): measured blood metabolomics. Use fold-change columns Q (Drug 5 h / Vehicle 5 h) and R (Drug 10 h / Vehicle 10 h), verified against the mean-value columns for 569 of 569 metabolites. The p/q contrast labels are unresolved; do not cite them by timepoint.
- Supplement 7 (Table S6): measured plasma and urine log2FC with model predictions, FDR < 0.1. Plasma inosine −2.74 and AMP −1.64 at 5 h. Plasma cholesterol +0.28 (5 h) and +1.07 (10 h). GSSG −1.15 is plasma 10 h.
- Supplement 8 (Table S7): model-predicted TIMBR production scores only. Liver GSH and GSSG predicted down at 5 h and 10 h; liver cholesterol predicted down at 10 h.
- These do not validate the ribosome or rRNA findings. The predicted GSH/GSSG and cholesterol decreases match the Gclc/Gclm and sterol signals in direction only. Model-derived, not confirmation.

## 7. Unresolved or unsupported

- WGCNA modules: not reliable. Scale-free fit R² max 0.78; bootstrap module ARI median 0.36 (§10t, §10u). Exploratory only.
- No time-matched (5 h / 10 h) independent rat liver RNA-seq dataset found (§10v). The 2018 Sci Rep paper (PMC6076258) has no data accession in its full text.
- Novelty: the ribosome/rRNA-up and sterol-down signals are in the source paper's own data (Supplement 5) but not in its text. Claim only as a reanalysis finding, not a new discovery.
- Re-search (web, this session): no time-matched independent RNA-seq found.
  - PMC6076258 (Sci Rep 2018, same group, Sprague-Dawley, 2 g/kg, 5 h and 10 h) is probably the same animals as GSE148828. Not independent. Its data accession is not in the retrieved text.
  - GSE5595 (PRJNA104361) and E-GEOD-5860: rat liver microarray, F344/N, APAP 150–2000 mg/kg at 3, 6 or 24 h. Different strain, platform and timepoints. Not time-matched; at most a partial 6 h check.
- New GEO search (NCBI GDS, rat + acetaminophen + sequencing), files in de_results/new_datasets/:
  - GSE122315: in vivo rat liver RNA-seq, male Sprague-Dawley, APAP 1000 mg/kg (corn oil) plus 4 other hepatotoxicants and vehicles. Dosing is 5 days repeated, not 5 h / 10 h. APAP n = 3 in SOFT. Raw counts downloaded (GSE122315_Raw_counts.txt.gz, 32,662 genes). Count file: 26 named sample columns plus 11 blank headers (all zero; drop). Mapping resolved from GSM metadata: APAP = ITP16-041_3001/3003/3005 (GSM3464021–23, n = 3); vehicle = ITP16-041_2001/2003/2005 (corn oil 2 ml/kg, n = 3). Batch prefix is needed because sample IDs repeat across compounds (e.g. 3001 is also ANIT). Usable only as a directional check at a different dosing regime (5 days, sacrifice time not stated).
  - GSE144219 (Rx-TGx): rat liver RNA-seq, 743 samples, but only 3 acetaminophen samples. Not usable for a design check.
  - GSE152128: rat primary hepatocytes in vitro (TempO-Seq), APAP among 14 chemicals. No in vivo liver. Not usable.
  - GSE316853: NAC in DEN/2-AAF HCC model, no APAP. Not relevant.
- Conclusion: still no time-matched (5 h / 10 h) independent APAP rat liver dataset. GSE122315 is the only new in vivo rat liver APAP RNA-seq; it differs in dosing regime.
- GSE122315 directional check (de_results/new_datasets/run_gse122315_de.R; DESeq2, APAP n = 3 vs corn oil n = 3, 12,747 genes, 456 at padj < 0.05, 261 up / 195 down):
  - vs our 10 h primary: shared genes 11,179, r(log2FC) = 0.214; 169 genes significant in both; sign agreement 76%.
  - vs our 5 h primary: shared genes 11,215, r = 0.000; 94 genes significant in both; sign agreement 29% (mostly opposite; small n, do not interpret).
  - Sterol genes (GSE122315 log2FC): Hmgcs1 −1.36 (padj 1.6e-12), Cyp51 −0.83 (5e-5), Sqle −1.16 (0.004) down; Fdft1 −0.36, Idi1 −0.60 down but not significant; Dhcr7 +0.57 not significant.
  - Ribosome genes: Rpl3 +0.49 (padj 0.009) up; Nop56 +0.49, Npm1 +0.42 up but not significant; Gnl3 +0.11 flat.
  - Caveats: 5-day repeated dosing, not 5 h / 10 h; n = 3 per group; different strain/batch. Partial directional support for the 10 h sterol-down signal (3 of 3 significant markers down). Ribosome support weak. Confidence: low to moderate.
- Kidney arm (GSE148828, 32 kidney samples; de_results/kidney_arm/): DESeq2 ~ group per timepoint, n = 8 APAP vs 8 vehicle each; kallisto abundances from GEO; same tx2gene (r79).
  - 5 h: 15,665 genes tested; 923 at padj < 0.05 (501 up, 422 down). Top: Fkbp5 +2.45, Tbc1d1 +0.77, Gstm1 +1.91, Cdkn1a +2.45 (padj 7e-10). Mt2A +1.02 (p 1e-4).
  - 10 h: 15,776 genes; 936 at padj < 0.05 (446 up, 490 down). Top: Mthfr −0.96, Tinagl1 +1.17, Cyp8b1 −2.30, Gstm2 +1.25. Injury/stress markers at 10 h: Lcn2 +1.01 (padj 1e-7), Hmox1 +0.92 (4e-7), Spp1 +0.56 (0.001), Cdkn1a +1.06.
  - Havcr1 (KIM-1) not changed at either time (5 h −0.99 p 0.24; 10 h −0.24 p 0.88).
  - Sterol and ribosome markers in kidney: no consistent change (Hmgcs1 −0.40 at 5 h p 0.10; Rpl3, Nop56 flat at 10 h).
  - Quality: DESeq2 flagged 104 rows with large Cook's distance at 5 h run (warnOutliers); not yet investigated. Liver-marker contamination in kidney samples checked (liver_contam_kidney.R): liver score ~2.4–3.0 vs kidney ~9.2 in all groups; 5 h APAP has one high-liver sample (SD 2.09 vs 1.01 vehicle). Kidney DE has no covariate correction yet.
  - Confidence: moderate for direction of the 10 h injury/stress signature (Lcn2, Hmox1, Spp1). Low for the 5 h top hits until Cook's outliers and contamination are handled. Kidney is not the liver finding; do not merge the two.
- Kidney QC and adjusted models (de_results/kidney_arm/; qc_kidney.R, run_kidney_adj.R):
  - Cook's outlier at 5 h: GSM4483605 (APAP, MS68): 62 genes over threshold; highest liver score (6.86; kidney samples 1.4–2.5 typical). Only sample driving the warning.
  - Model ~ liver_score + group (n = 16 each timepoint except 5 h excl. outlier n = 15): 5 h 833 DE (450 up, 383 down); 5 h excl. outlier 1,147 DE; 10 h 977 DE (480 up, 497 down).
  - Stable with liver covariate: Fkbp5 +2.48 (5 h), Cdkn1a +2.49 (5 h) / +1.06 (10 h), Gstm1 +1.92 / +1.30, Lcn2 +1.03 (10 h p 6e-8), Spp1 +0.60 (10 h p 9e-5).
  - Not stable at 5 h: Hmox1 +0.64 (unadj, p 0.14) to +1.58 (adj, p 0.052). Havcr1 −0.99 to −1.33 (p 0.06). Borderline; do not claim.
  - Mt2A 5 h +1.05 (p 1e-4) stable.
  - Confidence: high that 5 h Fkbp5/Cdkn1a/Gstm1 and 10 h Lcn2/Spp1 changes are not driven by liver contamination or the outlier. Low for 5 h Hmox1 and Havcr1.
- Kidney enrichment (adjusted model ~ liver_score + group; universe = tested genes; GO BP enrichGO, KEGG enrichKEGG rno; padj < 0.05 input, p < 0.05 / q < 0.2 output; de_results/kidney_arm/):
  - 5 h up (450 genes): 0 GO BP terms; KEGG HIF-1 signaling (12/203, q 0.008).
  - 5 h down (383): GO BP chemotaxis, leukocyte migration, negative regulation of cell motility, response to IFN-beta (q 0.023; 18 terms). KEGG Rap1 signaling (q 0.037).
  - 10 h up (480): GO BP response to alcohol, oxygen levels, hypoxia, steroid hormone, sodium ion transport (q 3e-4; 82 terms). KEGG cornified envelope formation (q 5e-5), aldosterone-regulated sodium reabsorption (q 0.02).
  - 10 h down (497): 0 GO BP, 0 KEGG.
  - Caveat: about 23% of genes do not map ENSEMBL to ENTREZID (bitr), so KEGG universe is smaller.
  - Interpretation: 5 h kidney down signal is immune/chemotaxis; 10 h up signal is hypoxia/steroid/sodium transport and epidermal-like keratinization. No sterol or ribosome enrichment in kidney, consistent with earlier marker check. Confidence: moderate for the 10 h up terms; low for keratinization (possible contamination or skin-like tissue artifact, not checked).
- Skin-contamination check for the 10 h kidney cornified-envelope result (skin_check.R; mean log2(TPM+1) by group):
  - Krt10 (main epidermal marker): 1.9 APAP vs 2.1 vehicle at 10 h (absolute level ~3 TPM, no increase). Krt1: 0.26 vs 0.21.
  - Krt5 0.26 → 1.22 and Krt14 0.54 → 1.10 at 10 h APAP (rise, but absolute TPM ~1–2).
  - Ivl, Krt25, Krt71 ~0. Lor and Flg not detected.
  - Interpretation: no meaningful epidermal contamination (no Krt10/Lor/Flg signal). The cornified-envelope term is driven by low-expressed keratin genes (Krt5/Krt14) rising from very low levels. Treat as low-confidence and likely not a biological finding; do not report it.
- Not done: LASSO or other predictive modelling, external validation, manuscript.

## 8. What would change these conclusions

- A time-matched (5 h and 10 h) independent rat liver APAP RNA-seq dataset with raw reads or count tables. This is the single item that would move the ribosome and sterol findings from moderate to supported.
- Rat-specific measurement of Gclc/Gclm or glutathione at 5 h to resolve the Nrf2 mismatch.
