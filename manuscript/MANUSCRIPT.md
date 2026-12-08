# Transcriptomic reanalysis of acetaminophen exposure in rat liver and kidney at 5 h and 10 h (GSE148828)

**Status:** exploratory reanalysis. Not externally validated. Not peer reviewed.

## Abstract

We reanalysed a public rat RNA-seq dataset (GEO GSE148828) of liver and kidney from Sprague-Dawley rats given a single oral dose of acetaminophen (APAP) or vehicle, sampled at 5 h and 10 h. Transcripts were quantified with kallisto against Ensembl release 79 (Rnor_5.0), which reproduces the GEO-deposited estimated counts exactly. Differential expression used DESeq2 with a covariate for kidney RNA contamination in liver samples, which was present in 7 of 32 liver samples. At 10 h, 3,127 liver genes changed at adjusted p < 0.05 (1,674 up, 1,453 down). Up-regulated genes were enriched for ribosome biogenesis and rRNA processing; down-regulated genes for sterol and steroid biosynthesis. The sterol signal was robust to removal of contaminated samples and of ribosomal genes. The ribosome-biogenesis enrichment was not: after removal of ribosomal and biogenesis genes, only a weaker translation and protein-biosynthesis term remained. The primary liver log2 fold changes correlated with the source paper's own supplementary table (r = 0.856), and the direction of the sterol and ribosome signals was partly reproduced in an independent rat liver microarray dataset (GSE205202, 9 h). These are reanalysis findings: the signals are present in the source paper's supplementary data but are not described in its text. Two observations remain unexplained: a 5 h decrease of Gclc and Gclm, opposite in sign to mouse Nrf2-driven timing, and the absence of a time-matched independent RNA-seq dataset for validation. Kidney analysis shows a 10 h injury-stress signature (Lcn2, Hmox1, Spp1) that is stable after liver-contamination adjustment.

## 1. Introduction

APAP overdose is a leading cause of acute liver failure. Early markers of APAP-induced injury are needed because N-acetylcysteine is most effective when given early. The source study (Pannala et al., Toxicol Appl Pharmacol 2019; PMID 30974156; PMC6599641) combined liver and kidney transcriptomics with a genome-scale rat metabolic model and plasma and urine metabolomics. Its text emphasises nucleotide, lipid and amino acid metabolism. We re-examined the public RNA-seq data independently to (i) verify that the deposited processed data can be reproduced, (ii) estimate robust liver and kidney transcriptional responses at 5 h and 10 h, and (iii) check which signals are present in the data but absent from the text.

## 2. Methods

### 2.1 Data

- GEO series GSE148828 (SRA SRP256901; BioProject PRJNA625929): 64 samples, liver and kidney, 32 each, 16 APAP and 16 vehicle per tissue, 5 h and 10 h.
- Read length 51 nt single-end (checked from raw reads of a pilot sample, SRR11561360; 27,170,660 spots).
- Sample metadata from GEO SOFT. Per tissue and timepoint: 8 APAP and 8 vehicle.

### 2.2 Quantification and reference

- kallisto 0.42.4 with the GEO-stated parameters (`--single -l 200 -s 30`; GEO used `-b 100`, which does not change estimated counts).
- Reference: Ensembl release 79, Rnor_5.0 cDNA (28,420 transcripts). All 28,420 GEO target IDs matched. Pilot comparison of estimated counts: Pearson r = 1.00000.
- Ensembl release 80 (79.8% ID match) and release 92 (79.7% ID match, the Rnor6.0 reference stated by the source paper) do not reproduce the GEO counts. The source paper's stated reference is therefore not the one behind the deposited counts.
- Transcript-to-gene mapping (release 79): 0 unmapped transcripts; count conservation checked.

### 2.3 Differential expression

- tximport (type = "kallisto", countsFromAbundance = "no") and DESeq2.
- Filter: rowSums(counts >= 10) >= 4.
- Primary liver model (32 samples, per timepoint): design `~ kidney_log2_mean + group`. The kidney covariate is a per-sample mean log2(TPM+1) of 12 kidney marker genes (Kap, Umod, Slc12a1, Slc34a1, Lrp2, Slc22a6, Slc22a8, Cdh16, Pax2, Pax8, Slc12a3, Aqp2) minus 8 liver marker genes (Alb, Apoa1, Ttr, Ahsg, Fgb, Serpina1, Apoh, Tf).
- Sensitivity: exclusion of the 7 contaminated liver samples (5 APAP, 2 vehicle) and of Cook's-distance outliers.
- Kidney arm: design `~ group` per timepoint (8 vs 8) for the unadjusted model; `~ liver_score + group` (16 per timepoint) for the adjusted model; sensitivity with the single Cook's-outlier sample excluded (GSM4483605, APAP, 5 h).
- Adjusted p-values: Benjamini-Hochberg (DESeq2 default). Significance: padj < 0.05.

### 2.4 Enrichment

- GO Biological Process: clusterProfiler `enrichGO` (org.Rn.eg.db, keyType ENSEMBL), universe = all tested genes, p < 0.05, q < 0.2.
- KEGG: `enrichKEGG` (organism rno) after ENSEMBL to ENTREZ mapping with `bitr`. About 23% of genes do not map, so the KEGG universe is reduced.
- Ribosome sensitivity: GO terms GO:0042254, GO:0022613, GO:0006364, GO:0016072 and descendants, plus Rpl/Rps genes, were removed and enrichment recomputed.

### 2.5 Concordance and external checks

- Source paper Supplement 5 (liver, 5 h and 10 h; Sleuth, FDR < 0.1) was compared with the primary liver models by Ensembl gene ID.
- GSE205202: rat liver microarray (GPL22499, Rat230_2), APAP 1,000 mg/kg vs vehicle, n = 5 per group, 9 h and 24 h. Probes were mapped to Entrez IDs from the platform table and then to symbols with org.Rn.eg.db. Per-gene mean difference and Welch t were computed.
- GSE122315: rat liver RNA-seq, male Sprague-Dawley, APAP 1,000 mg/kg vs corn oil vehicle, n = 3 per group, 5-day repeated dosing. Processed counts (GSE122315_Raw_counts.txt.gz). DESeq2 with `~ group`. This design is not time-matched to 5 h or 10 h.
- WGCNA (signed network, power 16, 5,000 most variable genes, kidney score removed with removeBatchEffect, minModuleSize 30) was assessed for feasibility and stability with 50 bootstrap resamples and an adjusted Rand index.

### 2.6 Software

R with tximport, DESeq2, clusterProfiler, org.Rn.eg.db, GO.db, WGCNA, limma. Python 3 with pandas and matplotlib for figures. Scripts and outputs are in the project repository.

## 3. Results

### 3.1 Reproduction of deposited counts

The Ensembl release 79 index reproduces GEO estimated counts. Release 80 and release 92 do not (Section 2.2). The reanalysis therefore uses release 79, consistent with the deposited data.

### 3.2 Sample structure and contamination

Liver samples are separated by treatment along PC1 at each timepoint (Figure 1). Seven liver samples (5 APAP, 2 vehicle) carry a graded kidney signal (Figure 8). The kidney-minus-liver score separates these samples from the rest. The primary model adjusts for this score; a kidney-excluded model is used as sensitivity.

![Figure 1. PCA of variance-stabilised liver counts at 5 h and 10 h.](figures/fig1_pca_liver.png)

![Figure 8. Kidney marker contamination in liver samples.](figures/fig8_kidney_contamination_liver.png)

### 3.3 Liver differential expression

Primary model, padj < 0.05:

| Timepoint | Genes significant | Up | Down |
|---|---|---|---|
| Liver 5 h | 2,110 | 920 | 1,190 |
| Liver 10 h | 3,127 | 1,674 | 1,453 |

Known APAP-responsive genes move as expected: Hmox1 (log2FC +4.5 at 10 h), Srxn1, Mt2A, Cdkn1a. Figure 2 shows the volcano plots.

![Figure 2. Volcano plots of the liver primary model at 5 h and 10 h.](figures/fig2_volcano_liver_primary.png)

### 3.4 Pathway results, liver

- **10 h up:** ribonucleoprotein complex biogenesis, rRNA processing (GO:0022613, 125 of 1,282 genes, adjusted p 2e-22). This term is driven by ribosomal and biogenesis genes: after their removal it is no longer among the top terms. A weaker translation and protein-biosynthesis term (71–76 genes, p about 4–9 × 10⁻⁵) remains.
- **10 h down:** sterol and steroid biosynthesis (Fdft1, Hmgcs1, Dhcr7, Idi1, Sqle). Survives kidney exclusion and ribosome-gene removal.
- **5 h:** sterol and lipid suppression; no significant GO up-terms.

![Figure 6. Top GO BP terms, liver 10 h up-regulated genes.](figures/fig6_go_liver10h_up.png)

### 3.5 Concordance with the source paper

Against Supplement 5 at 10 h, the primary liver log2FC correlate at r = 0.856 across 11,155 shared genes. Of 1,882 genes significant in both analyses, all agree in sign. This is the same raw data analysed with a different method and is not independent. (An earlier calculation in this project gave r = 0.857 over 9,870 genes and 1,978 shared genes; the difference arises from a different join. The values here are the recomputed ones.)

![Figure 3. Concordance with Supplement 5, liver 10 h.](figures/fig3_concordance_supp5_liver10h.png)

### 3.6 Independent check: GSE205202 (9 h)

Against GSE205202 at 9 h (microarray, different dose and platform): r = 0.41 across 9,328 shared genes. Sterol-biosynthesis genes Fdft1 (−2.1), Dhcr7 (−1.7), Hmgcs1 (−0.9) and Mvd (−0.5) are down in both datasets. Idi1 and Sqle are up in GSE205202, opposite to the reanalysis. Ribosome-biogenesis genes Nop56 (+2.5), Gnl3 (+1.8) and Npm1 (+1.1) are up in both. Global sign agreement was 64%. The check supports direction at the gene-set level only.

![Figure 4. Replication in GSE205202 at 9 h.](figures/fig4_replication_GSE205202_9h.png)

### 3.7 Gclc and Gclm

Gclc and Gclm (glutathione synthesis) are lower at 5 h in the unadjusted and primary models (Gclc padj 0.011 and 0.011; Gclm padj 0.002 and 0.007). At 10 h, Gclc is higher in the primary model (padj 0.008); Gclm is higher in direction but not significant (padj 0.14). The sign pattern is reported as consistent with the source paper's Supplement 5 table (§10x). The 5 h sign is opposite to mouse Nrf2 data, which report induction at 24–48 h. The pattern is consistent in this dataset but is not interpretable without rat-specific measurement.

![Figure 5. Gclc and Gclm log2FC across models.](figures/fig5_gclc_gclm_models.png)

### 3.8 WGCNA

Scale-free fit reached a maximum R² of 0.78. Bootstrap module assignments were unstable (median adjusted Rand index 0.36 over 50 resamples). Module-level results are not reported as findings.

![Figure 7. WGCNA bootstrap stability.](figures/fig7_wgcna_stability.png)

### 3.9 Supplementary metabolomics (source paper)

Supplements 6–8 are metabolite-level. Supplement 6 (measured blood metabolomics) provides fold-change columns for Drug 5 h / Vehicle 5 h (column Q) and Drug 10 h / Vehicle 10 h (column R), verified against mean values for 569 metabolites. Its p-value contrast labels could not be assigned and are not used. Supplement 7 (measured plasma and urine log2FC with model predictions) reports plasma inosine −2.74 and AMP −1.64 at 5 h and plasma cholesterol +0.28 (5 h) and +1.07 (10 h), and GSSG −1.15 in plasma at 10 h. Supplement 8 gives model-predicted liver GSH and GSSG decreases at both timepoints. These are predictions, not measurements, and do not validate the transcriptomic findings.

### 3.10 Kidney

Kidney samples (n = 8 APAP and 8 vehicle per timepoint) were analysed with a per-timepoint model.

- **5 h:** 833 genes significant after liver-score adjustment (450 up, 383 down). Fkbp5 (+2.5), Cdkn1a (+2.5) and Gstm1 (+1.9) are stable across models. Enrichment: down-regulated chemotaxis and leukocyte migration terms.
- **10 h:** 977 genes significant after adjustment (480 up, 497 down). Injury and stress markers Lcn2 (+1.0, p ~ 6e-8), Hmox1 (+0.9), Spp1 (+0.6) and Cdkn1a (+1.1) are up and stable after liver adjustment. Havcr1 (KIM-1) is unchanged. Enrichment: hypoxia, steroid hormone response, sodium ion transport.
- **Sterol and ribosome signals** are absent in kidney.
- **Cook's outlier:** at 5 h, one APAP sample (GSM4483605) drives a Cook's-distance warning and has the highest liver score. Excluding it does not change the stable markers.
- **Cornified-envelope term** (10 h up, KEGG): not supported by epidermal markers (Krt10, Lor, Flg); driven by low-expressed Krt5 and Krt14. Not reported as biology.

![Figure 9. Kidney volcano plots, liver-score-adjusted model.](figures/fig9_volcano_kidney.png)

## 4. Discussion

Three findings are supported by the data but are not described in the source paper's text: 10 h up-regulation of ribosome biogenesis and rRNA processing, 10 h down-regulation of sterol and steroid biosynthesis, and the 10 h kidney injury-stress signature. The sterol signal survives the main sensitivity analyses within this dataset. The ribosome-biogenesis enrichment does not survive removal of ribosomal genes; only a weaker translation term remains, so it is a candidate, not a robust finding. The liver sterol and ribosome directions are partly reproduced in an independent rat liver microarray (9 h), and the sterol direction in a repeated-dose study (GSE122315). These replications are directional and at different times, doses or platforms, so they support direction, not magnitude or time-course.

The 5 h Gclc/Gclm decrease is the main unexplained result. It is consistent across models but opposite in sign to mouse Nrf2 timing, and it is not resolved here. Future work should measure glutathione and its synthesis genes in rat liver at 5 h.

## 5. Limitations

1. **No time-matched independent RNA-seq dataset.** The closest matches were a microarray at 9 h (different dose) and a repeated-dose RNA-seq study (5 days, n = 3). A time-matched dataset is required to validate the 5 h and 10 h liver findings.
2. **Same-source concordance is not validation.** The Supplement 5 comparison uses the same raw data.
3. **Small replicate numbers in the comparison datasets** (n = 3 in GSE122315; n = 5 in GSE205202).
4. **Kidney contamination in liver** is handled by a covariate, not removed. Residual contamination cannot be excluded.
5. **Kidney model** uses per-timepoint designs with 8 per group. Liver-score adjustment reduces power for the 5 h Hmox1 and Havcr1 results, which are therefore reported as borderline.
6. **WGCNA** is unstable and is not used for claims.
7. **Enrichment** uses GO and KEGG on current annotations; KEGG loses about 23% of genes to ID mapping.
8. **Reference genome.** The source paper's stated reference (Rnor6.0, release 92) and read length (75 bp) do not match the deposited counts. We used what reproduces the data.
9. **No causal claims.** Transcript changes at a single dose and timepoint do not establish mechanism.

## 6. Data and code availability

- Source data: GEO GSE148828 (SRP256901). External checks: GSE205202, GSE122315. Source paper supplements: PMC6599641 (NIHMS1527267 supplements 5–8).
- Code and outputs: public repository https://github.com/vikramsaravn-hue/earlywarn-dili. Includes scripts for quantification, DESeq2, enrichment, concordance, external checks, and figure generation (manuscript/make_figures.py).

## 7. References

1. Pannala VR, Vinnakota KC, Rawls KD, et al. Mechanistic identification of biofluid metabolite changes as markers of acetaminophen-induced liver toxicity in rats. Toxicol Appl Pharmacol. 2019;372:19–32. doi:10.1016/j.taap.2019.04.001. PMID 30974156; PMC6599641.
2. Sci Rep 2018 study on APAP in rats, doi:10.1038/s41598-018-30149-7 (PMC6076258). Author list to be verified.
3. GEO series GSE148828; SRA SRP256901.
4. GEO series GSE205202 (rat liver microarray, APAP time course). Citation details to be verified.
5. GEO series GSE122315 (rat liver RNA-seq, hepatotoxicant panel). Citation details to be verified.
6. Bray NL, Pimentel H, Melsted P, Pachter L. Near-optimal probabilistic RNA-seq quantification. Nat Biotechnol. 2016 (kallisto).
7. Love MI, Huber W, Anders S. Moderated estimation of fold change and dispersion for RNA-seq data with DESeq2. Genome Biol. 2014.
8. Soneson C, Love MI, Robinson MD. Differential analyses for RNA-seq: transcript-level estimates improve gene-level inferences. F1000Research. 2015 (tximport).
9. Yu G, Wang LG, Han Y, He QY. clusterProfiler: an R package for comparing biological themes among gene clusters. OMICS. 2012.
10. Langfelder P, Horvath S. WGCNA: an R package for weighted correlation network analysis. BMC Bioinformatics. 2008.
