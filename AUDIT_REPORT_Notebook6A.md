# EarlyWarn-DILI — Phase A audit (Notebook 6A, 5M, 4, 5E outputs)

Date: 2026-12-07. Scope: artifacts actually received. Notebook 6B was **not** received (not in Downloads, not uploaded). The 6B pilot report was not received either.

## 1. Sample-to-run manifest (verified)

Source: `EarlyWarn_DILI_Notebook6A_Raw_Accession_Audit.zip` → `GSE148828_liver_GSM_SRX_SRR_manifest.csv`, `SRP256901_RunInfo.csv`.

- 32 liver GSM, each with one SRX and one SRR. No missing or multiple links.
- Design: 5 h APAP 8, 5 h Vehicle 8, 10 h APAP 8, 10 h Vehicle 8. Matches GEO's stated design.
- SRR range: SRR11561339–SRR11561401 (not contiguous; 32 distinct runs).
- Total SRA size (`size_MB` sum): 32,474 MB (about 32.5 GB). Format is SRA **lite** (`download_path` ends `.lite.1`).
- Total reads: 1,008,390,928 spots across 32 runs (≈31.5 M per sample).

Full table: the manifest CSV above (GSM, title, time, agent, SRX, SRR, spots).

## 2. Corrections to the handover

| Handover says | Evidence says | Action |
|---|---|---|
| Single-end, **75 bp** | SRA RunInfo: `avgLength` = **51**, `bases/spots` = 51, `LibraryLayout` = SINGLE, model Illumina HiSeq 3000. GEO SOFT states no read length. | Use 51 bp. Do not use 75 bp anywhere. |
| Kallisto run settings not in handover | GEO SOFT: `kallisto quant -i $REF -b 100 --single -l 200 -s 30 -t 20`, Kallisto 0.42.4, "Rnor6.0 Release 84". | Use `--single -l 200 -s 30`. The index itself is still unknown (see §4). |
| "Liver 32 GSM" | Confirmed. The 6A audit used the GEO `tissue` field, not keywords. | None. |

## 3. Abundance files and mapping (Notebook 4 and 5M/5E outputs)

- Notebook 4 ZIP: 32 Kallisto TSVs, each 28,420 targets, columns `target_id, length, eff_length, est_counts, tpm`. Target IDs are unversioned `ENSRNOT…`. Bootstrap columns absent (expected; they do not alter `est_counts`).
- 5E: 22,090 targets match FASTA and GTF with agreeing gene IDs. 22,707 match GTF. 5,713 match neither. **6,330 unmatched** (= 5,713 + 617 GTF-only). All 6,330 are `ENSRNOT` IDs.
- 5M: 22,090 + 7 historical (Release 80) = 22,097 mapped. **6,323** excluded (28,420 − 22,097 = 6,323, arithmetic consistent).
- The 7 historical additions contribute ≈0.003% of counts. Immaterial.

## 4. Bugs and risks found

1. **Silent drop of unmapped transcripts (Notebook 4 R script). Important.** `tximport(..., tx2gene = tx2gene)` discards any transcript absent from `tx2gene`. The 6,330 unmapped transcripts carry about 5.3–7.6% of est_counts and 9.8–13.9% of TPM (5F). The R script drops them without a count or a log. This breaks the project's rule "no silently dropping unmapped transcripts". Fix: keep unmapped transcripts as their own features (`unmapped:<ENSRNOT ID>`) so counts are retained and reported separately. Do not DE on them until reviewed.
2. **Reference provenance is still unresolved.** Ensembl 84 cDNA lacks 5,713 targets that also are absent from the Ensembl 84 GTF. The GTF includes all biotypes, so these are not simply ncRNA missing from the cDNA file. 5L tested only releases 80, 84, 90, 95, 98, 104. Releases 75–79 and 81–83 were never tested. See §6.
3. **Notebook 6A code:** reads GTF/RunInfo correctly. No parser bug in 6A itself. The earlier `split("\\t")` literal-backslash bug (5B/5C/5D) was fixed in 5E; 5E is the reference parser to use.
4. Notebook 5M README writes a literal `\\n` (cosmetic only).
5. Handover says 6,330 excluded after 5M; the correct post-5M number is 6,323.

## 5. Feasibility of raw reprocessing (all 32 samples)

- **Local Mac:** 1.9 GiB free of 228 GiB. Cannot hold 32.5 GB SRA. Do not download locally.
- **Colab:** one sample at a time is feasible. Peak disk per sample ≈ 1 GB SRA + ≈4.7 GB uncompressed FASTQ (≈150 B/read × 31.5 M reads). Delete FASTQ after quant. Check free disk with `df -h` before starting.
- **Runtime (estimate, not measured):** ~15–30 min per sample (fasterq-dump + Kallisto). 32 samples ≈ 8–16 h, so it spans several Colab sessions. Checkpoint outputs to Google Drive per sample.
- **Key point:** GEO already supplies the processed `est_counts` for all 32 liver samples (the Notebook 4 ZIP). Re-quantifying from FASTQ is needed only to verify GEO's numbers or to requantify against a verified index. It is **not** needed for DESeq2 if the tximport drop (§4.1) is fixed.

## 6. Recommended plan

1. **Keep GEO `est_counts` as the primary input.** Fix §4.1 (retain unmapped transcripts). Run DESeq2 on the 5 h and 10 h APAP vs Vehicle contrasts. This needs no raw data.
2. **Use the single-sample pilot (`Notebook6B_pilot_colab.py`, sample GSM4483563 / SRR11561360, 882 MB, 27,170,660 reads)** as a reproducibility check only. Build a Kallisto index from Ensembl 84 cDNA, quantify with `--single -l 200 -s 30`, and compare `est_counts` to GEO's file for the same sample. If r ≈ 1 and counts identical, the index is equivalent. If not, the reference provenance (§4.2) is the cause.
3. **Done (§7):** targets match Ensembl release 79 (Rnor_5.0) at 100%. Next: fetch release-79 Rnor_5.0 cDNA and GTF, then check gene IDs against the GEO tx2gene mapping.
4. Build the pilot index from Rnor_5.0 release-79 cDNA, not Release 84. Update `Notebook6B_pilot_colab.py` Cell 2 before running.
5. Re-quantify only if step 4's pilot shows the est_counts match GEO. Otherwise use GEO est_counts as primary input (step 1).

## 7. Archived-release ID test (target IDs vs archived cDNA FASTA headers)

Run: 28,420 targets from GSM4483542 abundance file vs each release's `cdna.all.fa.gz` headers (streamed, nothing saved). Script: `scratchpad/scripts/id_test.py`.

| Release | Assembly file | FASTA IDs | Targets matched |
|---|---|---|---|
| 84 | Rnor_6.0 | — | streamed download truncated; re-run needed. Saved-file result from 5E: 22,090 |
| 80 | Rnor_6.0 | 30,493 | 22,679 (79.80%) |
| **79** | **Rnor_5.0** | 28,420 | **28,420 (100.00%)** |

Finding: the Kallisto index matches Ensembl release 79 on Rnor_5.0, exactly, by transcript ID. This contradicts GEO's "Rnor6.0 Release 84".

Release-79 GTF check (`Rattus_norvegicus.Rnor_5.0.79.gtf.gz`, 30,404 transcripts, 0 gene conflicts):
- All 28,420 targets present in the release-79 GTF (100%).
- 5,713 targets absent from Release 84 map are all present in release 79.
- Of the 22,707 targets in the GEO/Release-84 tx2gene: 22,190 gene IDs agree with release 79; **517 disagree**.
- The 517 are gene-model differences between Rnor_5.0 and Rnor_6.0 annotation, not mapping errors. Only 115 of 533 disagreeing transcripts (incl. non-target transcripts) share a gene name. Many 84 names are `LOC`/`AABR`/`RGD` placeholders, and 199 of 488 84-genes exist in release 79.
- Resolution: build tx2gene from the release-79 GTF (the index's own annotation), not the Release 84 map. This removes the 517 disagreements by construction.

Note on Notebook 5L: its code built every release URL with `Rattus_norvegicus.Rnor_6.0.{rel}`. So releases 79 and earlier were searched under the wrong assembly. Its "only 7 recovered" conclusion is invalid.

## 8. Pilot result (SRR11561360 = GSM4483563, MS-24, 5 h Vehicle)

Run locally, macOS arm64. Kallisto 0.42.4 (Rosetta), SRA Toolkit 3.4.1. Index: Ensembl release 79 Rnor_5.0 cDNA, 28,420 transcripts, kallisto quant --single -l 200 -s 30.

- Reads: 27,170,660 = SRA spots (check passed).
- Pseudoaligned: 21,467,452 reads.
- Targets: 28,420 mine = 28,420 GEO; 0 only-mine, 0 only-GEO.
- est_counts identical for 100.00% of targets. Pearson r = 1.00000 (log1p). Total est_counts 21,467,448 (both).

Conclusion: GEO processed counts are reproduced exactly by Rnor_5.0 release-79 cDNA. Index confirmed as release 79 (Rnor_5.0), not Release 84. Primary DE can use GEO est_counts with a release-79 tx2gene. Raw reprocessing of the other 31 samples is not needed.

## 9. Release-79 tx2gene (built)

File: `tx2gene_Rnor5_Ensembl79.csv` (transcript_id, gene_id, gene_name). Source: Rattus_norvegicus.Rnor_5.0.79.gtf.gz.

- 28,420 / 28,420 targets mapped. 0 unmapped. 0 gene conflicts.
- 24,832 unique genes.
- This removes the silent-drop bug (§4.1) for the GEO `est_counts`, because no transcript is dropped by tximport.

## 10. DE: tximport + DESeq2 (GEO est_counts, release-79 tx2gene)

Script: `de_results/run_de.R`. Input: GEO est_counts (32 liver samples), tx2gene_Rnor5_Ensembl79.csv. Design per time point: ~ group (Vehicle ref). Filter: counts >= 10 in >= 4 samples.

- Count conservation: summed transcript est_counts = summed gene counts per sample (max diff 1.8e-7). No counts dropped.
- 5 h APAP vs Vehicle: 13,828 genes tested; padj < 0.05: 1,991 (887 up, 1,104 down).
- 10 h APAP vs Vehicle: 13,692 genes tested; padj < 0.05: 3,107 (1,650 up, 1,457 down).
- DESeq2 warned: 33 genes with large Cook's distance; outlier replacement applied. Per-sample review not done.
- Output gene IDs are ENSRNOG; gene names not yet joined into the output tables.
- Marker check (log2FC, padj; informal, not a formal test): Hmox1 10 h +4.59 (3.4e-104); Srxn1 5 h +3.04 (3.2e-19), 10 h -0.09 (0.84); Mt2A 5 h +1.66 (4.7e-23), 10 h +2.20 (4.7e-11); Cdkn1a 5 h +0.95 (0.025), 10 h +4.06 (1.7e-09); Gclc 5 h +0.66 (9.0e-04), 10 h -0.51 (0.011); Gclm 5 h +0.57 (0.044), 10 h -0.72 (1.6e-03). Cyp2e1 and Tfrc not clearly changed. The Gclc/Gclm 10 h direction needs literature check before interpretation.

Not done: outlier review, PCA interpretation, gene-name annotation, GO/pathway analysis, WGCNA, ML.

## 11. Not done in this session

- Notebook 6B: not received, not reviewed.
- SRA pilot: **not run here** (no SRA Toolkit installed; 1.9 GiB free disk). The pilot script is written for Colab and is syntax-checked only. It has not been executed.
- No DE, WGCNA, or ML run. No results claimed.

## 10b. Gene names, outlier review, sensitivity check

Script: `de_results/outlier_review/run_de2.R`. Outputs in `de_results/outlier_review/`.

**Gene names.** Joined from release-79 tx2gene. Files: `DESeq2_named_APAP_vs_Vehicle_{5,10}h.csv`.

**Cook's outliers (cutoff = F 0.99 quantile; 33 flagged genes at 5 h, 20 at 10 h).**
- 10 h: 14 of 20 driven by **GSM4483561 (APAP)**. Its tissue markers are abnormal (table below). Driver genes include Kap, Slc3a1, Mme, Slc34a1-like proximal-tubule genes, Akr1c12l1, Spp1, Atf3. Other 10 h samples have Kap ≈ 0.
- 5 h: 16 of 33 driven by **GSM4483569 (Vehicle)**; 5 more by **GSM4483604 (Vehicle)**. GSM4483569 has the highest Cyp2e1, Gnmt and Gpt TPM and also the highest Atf3 and Spp1 at 5 h. Its PC1 score is an extreme outlier (−52 vs −22 to +39 for other samples).

**Kidney contamination check (TPM, `de_results/outlier_review/tissue_marker_tpm.csv`).**
- Kap (kidney-specific): 93.6 TPM in GSM4483561. 15.5 TPM in GSM4483566. 5–8 TPM in GSM4483568, 569, 570, 602. 2–3 TPM in 567, 603, 604. 1.6 TPM or less in all other samples.
- Umod, Slc12a1, Slc34a1 are elevated in the same samples (Umod 16.2 in 561; ≈1–2 in the 5 h kidney-high group).
- **Six 5 h samples (568, 569, 570, 602, 603, 604) and 10 h samples 561 and 566 carry kidney signal.** Kidney RNA contamination is a plausible explanation. This is a hypothesis, not confirmed. It violates the project rule against combining liver with kidney. Kidney-derived transcripts can inflate liver DE results.

**Sensitivity run (excluding GSM4483561 at 10 h; GSM4483569 and GSM4483604 at 5 h).**

| Time point | n per group after exclusion | padj < 0.05 (full) | padj < 0.05 (excluded) |
|---|---|---|---|
| 5 h | APAP 8, Vehicle 6 | 1,991 (887 up / 1,104 down) | 2,155 (985 / 1,170) |
| 10 h | APAP 7, Vehicle 8 | 3,107 (1,650 / 1,457) | 3,266 (1,737 / 1,529) |

Excluding outliers increases hits. The direction of change is the same. Gene-level top hits were not compared yet.

**PCA (VST, per time point).** 5 h: PC1 25.3%, PC2 20.9%; GSM4483569 is the PC1 outlier. 10 h: PC1 31.2%, PC2 16.8%; GSM4483567 (APAP) is the PC1 outlier. GSM4483561 is not an outlier on PCA, so its effect is in specific genes, not in the global profile.

**Open decisions (not done):**
- Decide whether to exclude or keep outlier samples in the primary analysis. Doing this requires a pre-specified rule.
- Check kidney genes in the other samples more directly (for example, Kap and Umod vs a liver-specific reference set).
- Gclc/Gclm 10 h direction: literature check still pending.

## 10c. Kidney vs liver marker panel (all 32 samples)

Score = mean log2(TPM+1) of 12 kidney genes (Kap, Umod, Slc12a1, Slc34a1, Lrp2, Slc22a6, Slc22a8, Cdh16, Pax2, Pax8, Slc12a3, Aqp2) minus mean of 8 liver genes (Alb, Apoa1, Ttr, Ahsg, Fgb, Serpina1, Apoh, Tf). File: `de_results/outlier_review/kidney_liver_score.csv`.

- Background (most samples): kidney mean ≈ 0.5–0.7 log2; liver mean ≈ 12.5–13.0.
- Clear kidney signal: GSM4483561 (kidney mean 2.24), GSM4483602 (1.33), GSM4483570 (1.26), GSM4483568 (1.23), GSM4483566 (1.21). All APAP.
- Intermediate: GSM4483569 (1.15, Vehicle, 5 h), GSM4483603 (0.86, Vehicle, 5 h).
- GSM4483604 (Vehicle, 5 h) is at background (0.66) despite Kap 3.3 TPM. Kap alone was not a reliable contamination marker.
- Liver signal is high in all samples (no sample lacks liver).

Interpretation: kidney contamination is confirmed in five APAP samples and two Vehicle samples, with a graded signal. Exclusion rule still open (see §10b).

## 10d. Primary-candidate DE with kidney-contaminated samples removed

Samples removed (7): GSM4483561, GSM4483566, GSM4483568, GSM4483570, GSM4483602 (APAP); GSM4483569, GSM4483603 (Vehicle). Reason: §10c kidney signal, a tissue-purity exclusion that is not biology. Design per time point: ~ group; same filter as §10.

Group sizes: 5 h APAP 5 vs Vehicle 6; 10 h APAP 6 vs Vehicle 8. Small and unbalanced. Interpret with care.

Files: `de_results/outlier_review/DESeq2_kidneyexcl_named_APAP_vs_Vehicle_{5,10}h.csv`, `run_de_kidneyexcl.R`, and the Cook's/PCA files with prefix `kidneyexcl_`.

| Time point | Tested | padj < 0.05 | Up | Down |
|---|---|---|---|---|
| 5 h | 13,551 | 2,071 | 935 | 1,136 |
| 10 h | 13,576 | 2,797 | 1,493 | 1,304 |

Marker changes versus §10 (full 32 samples):

| Gene | 5 h full | 5 h kidney-excl | 10 h full | 10 h kidney-excl |
|---|---|---|---|---|
| Hmox1 | — | −0.33 (0.56) | +4.59 | +4.43 (1.4e-90) |
| Srxn1 | +3.04 | −0.04 (0.95) | −0.09 | +2.86 (6.4e-16) |
| Mt2A | +1.66 | +2.12 (7.2e-08) | +2.20 | +1.63 (5.1e-17) |
| Cdkn1a | +0.95 | +4.24 (3.5e-09) | +4.06 | +1.04 (0.025) |
| Gclc | +0.66 | −0.43 (0.11) | −0.51 | +0.55 (3.8e-03) |
| Gclm | +0.57 | −0.91 (1.8e-04) | −0.72 | +0.50 (0.11) |

Interpretation:
- The earlier Gclc/Gclm 10 h negative sign does not hold after removing contaminated samples. It was likely driven by contamination. Do not interpret it.
- Srxn1 at 5 h loses significance and Srxn1 at 10 h becomes strongly up. Hmox1 at 5 h is not significant. The 5 h marker picture is sensitive to sample choice.
- Results depend heavily on which samples are kept. Treat marker-level claims as unstable until the sample rule is fixed and a pre-specified design is agreed.

## 10e. Independent decision: primary model keeps all 32 samples and adjusts for contamination

Decision (made without a pre-existing project rule; reasoned from the data):
- Primary = all 32 samples, design `~ kidney_log2_mean + group` per time point. The kidney score is the §10c kidney-panel mean. It uses only kidney genes, so it does not depend on the APAP outcome.
- Why not exclude samples: exclusion is data-driven, removes 7 of 32 samples, and unbalances groups (5 h APAP 5 vs Vehicle 6). Covariate adjustment keeps all samples.
- Sensitivity = §10d (kidney-contaminated samples removed) and §10b (outlier-driver samples removed).
- Caveat: the kidney score correlates with APAP (r = 0.31 at 5 h, 0.34 at 10 h). Adjustment is partial. Kidney signal may partly reflect treatment, so this is not a clean fix.

Results (padj < 0.05):

| Time point | Tested | Hits | Up | Down |
|---|---|---|---|---|
| 5 h | 13,828 | 2,110 | 920 | 1,190 |
| 10 h | 13,692 | 3,127 | 1,674 | 1,453 |

Marker summary (log2FC, padj):

| Gene | 5 h adj | 10 h adj |
|---|---|---|
| Hmox1 | −0.16 (0.78) | +4.49 (1.0e-89) |
| Srxn1 | −0.05 (0.92) | +2.83 (1.3e-16) |
| Mt2A | +2.08 (1.0e-09) | +1.65 (5.6e-19) |
| Cdkn1a | +4.07 (3.9e-08) | +1.10 (0.012) |
| Gclc | −0.54 (0.011) | +0.51 (7.7e-03) |
| Gclm | −0.68 (6.7e-03) | +0.45 (0.14) |
| Cyp2e1 | −0.36 (0.51) | +0.20 (0.36) |

Interpretation:
- Gclc/Gclm sign at 5 h is negative once contamination is adjusted, and positive at 10 h. This matches §10d. The earlier unadjusted 5 h positive values were contamination-affected.
- Hmox1 and Srxn1 are strongly up at 10 h and flat at 5 h. The 5 h APAP response in this design is mainly Mt2A and Cdkn1a.
- Hmox1 at 10 h is strongly up in §10 (full), §10d and §10e. Srxn1 at 10 h is +2.8 in §10d and §10e but −0.09 in §10 (full, unadjusted). Mt2A at 10 h is up in all three. Treat the 5 h marker picture and Srxn1 at 10 h as less stable.

Files: `de_results/outlier_review/DESeq2_adjKidney_named_{5,10}h.csv`, `run_de_adj.R`.

Status: primary candidate = §10e. Still not done: GO/pathway analysis, WGCNA, ML, manuscript. Gclc/Gclm literature check still pending.

## 10f. GO Biological Process enrichment (primary model §10e)

Method: clusterProfiler `enrichGO`, org.Rn.eg.db, ENSEMBL keys, ontology BP, universe = all tested genes, padj < 0.05 per direction, no fold-change threshold. Script: `de_results/outlier_review/run_go.R`. Files: `GO_BP_adj_{5,10}h_{up,down}.csv`.

| Set | Genes | BP terms (BH q < 0.05) | Top terms (padj) |
|---|---|---|---|
| 5 h up | 920 | 1 | nucleosome organization (0.013) |
| 5 h down | 1,190 | 25 | regulation of lipid metabolic process (0.0054); cholesterol metabolic process (0.0054); cholesterol biosynthetic process (0.0054) |
| 10 h up | 1,674 | 119 | ribonucleoprotein complex biogenesis (2.2e-22); ribosome biogenesis (2.2e-22); rRNA metabolic process (4.0e-16) |
| 10 h down | 1,453 | 54 | steroid metabolic process (1.3e-10); steroid biosynthetic process (2.2e-08); sterol metabolic process (5.4e-07) |

Interpretation (hypothesis-level, not validated):
- 10 h: strong rRNA and ribosome biogenesis induction, and suppression of cholesterol/sterol/steroid biosynthesis. Consistent with a stress-recovery program. Ribosome biogenesis is also a common signature of technical or composition shifts, so confirm before claiming biology.
- 5 h: cholesterol and sterol suppression is present but weaker. Little up-regulated biology.
- Only 1 term at 5 h up; the 5 h response is mainly down-regulation of lipid/sterol genes.

Not done: multiple-testing control across the four sets beyond per-set BH; fold-change-thresholded sets; KEGG (needs online access); gene-set overlap clustering.

## 10g. Is the 10 h ribosome-biogenesis signal technical?

Check: ribosomal protein (Rpl/Rps, excl. Rpla/Rpsa) share of total TPM per sample. File: `de_results/outlier_review/ribo_fraction.csv`.

- 5 h: APAP 3.27% (sd 0.40); Vehicle 3.46% (sd 0.78). Correlation with kidney score r = 0.49.
- 10 h: APAP 3.54% (sd 0.80); Vehicle 3.09% (sd 0.27). Correlation with kidney score r = 0.04.

Result: ribosomal protein share is about 15% higher in 10 h APAP. This is modest (0.45 percentage points). It does not explain the GO result alone. The 10 h ribosome-biogenesis enrichment is from many moderate changes across rRNA-processing genes, not a single composition shift.

Status: not proven technical. Not proven biological. Keep as hypothesis.

## 10h. KEGG pathway enrichment (primary model §10e)

Method: clusterProfiler `enrichKEGG`, organism `rno`, online KEGG. Universe = tested genes mapped to Entrez. About 23% of ENSEMBL IDs did not map to Entrez, so the universe is smaller than the tested set. Script: `de_results/outlier_review/run_kegg.R`. Files: `KEGG_adj_{5,10}h_{up,down}.csv`.

| Set | Entrez genes | KEGG pathways (q < 0.05) | Top |
|---|---|---|---|
| 5 h up | 745 | 0 | none |
| 5 h down | 987 | 10 | Protein processing in ER (0.020); Hepatocellular carcinoma (0.020) |
| 10 h up | 1,390 | 26 | Ribosome biogenesis (4.8e-08); ALS, Huntington, Parkinson, prion disease maps (1e-09 to 1e-06) |
| 10 h down | 1,139 | 11 | Steroid hormone biosynthesis (2.0e-04); Complement and coagulation cascades (2.5e-04); Steroid biosynthesis (9.9e-04) |

Caveat: the 10 h "neurodegeneration" maps share ribosomal and oxidative-phosphorylation genes with the ribosome set. Read them as the ribosome/OXPHOS signal, not as neurodegeneration.

## 10i. Gclc/Gclm literature check

Search: acetaminophen, Gclc, Gclm, Nrf2, rat, time course. Results:
- Mouse: Nrf2-dependent induction of Gclc and Nqo1 after APAP. Target genes were measured at 24 and 48 h, with nuclear translocation at 4 h. Source: [PMC7784963](https://pmc.ncbi.nlm.nih.gov/articles/PMC7784963/figure/F7) and [PMC2675638](https://pmc.ncbi.nlm.nih.gov/articles/PMC2675638).
- Mouse: one time course of hepatic GSH, Gclc mRNA and Slc3a1 mRNA after 300 mg/kg i.p. APAP. Values not in the snippet. Source: [PMC7784963](https://pmc.ncbi.nlm.nih.gov/articles/PMC7784963/figure/F7).
- Rat: APAP toxicity is limited relative to mouse; GSH depletion occurs at 6 and 24 h. No rat Gclc or Gclm time-course data found. Source: [PMC2214834](https://pmc.ncbi.nlm.nih.gov/articles/PMC2214834).
- Review: most mouse studies use a single late time point. Source: [PMC3703493](https://pmc.ncbi.nlm.nih.gov/articles/PMC3703493).

Comparison with our primary model (§10e):
- 10 h Gclc +0.51, Gclm +0.45: same direction as Nrf2-driven induction. Consistent with literature, though the literature timing is later (24–48 h).
- 5 h Gclc −0.54, Gclm −0.68: opposite to the expected induction direction. Not explained by the literature found. Flag this as unexpected, and do not interpret it biologically without rat-specific data.
- Limit: no rat time-course Gclc/Gclm data was located. Gene-level claims rely on mouse data.
Source caveat: the links above came from one search. I did not open the full papers, so the study-to-claim mapping is not verified. Verify before citing.

## 10j. Source paper for GSE148828

- GEO series GSE148828 (GPL23945, Rattus norvegicus; title "In vivo transciptomic responses to acetaminophen exposure from liver and kidneys of Sprague Dawley rats"). GEO's linked PubMed ID: **30974156**.
- Paper: Pannala VR, Vinnakota KC, Rawls KD, et al. "Mechanistic identification of biofluid metabolite changes as markers of acetaminophen-induced liver toxicity in rats." *Toxicol Appl Pharmacol* 2019;372:19-32. doi:10.1016/j.taap.2019.04.001. Source: [PubMed 30974156](https://pubmed.ncbi.nlm.nih.gov/30974156/).
- Design match: 2 g/kg single oral APAP, Sprague-Dawley, liver and kidney RNA-seq, 5 h and 10 h.
- Abstract finding: pathways in **nucleotide-, lipid-, and amino acid-related metabolism** in liver were most strongly affected within 10 h. The abstract does not mention ribosome biogenesis, rRNA processing, or steroid/cholesterol biosynthesis.
- Full text: no free PMC copy (elink to PMC returned nothing). Could not check whether the paper reports ribosome or sterol changes in its figures or supplements.

Novelty status (ribosome biogenesis at 10 h, sterol/steroid suppression): not resolved. Lipid-metabolism overlap with the paper's abstract is partial. Check the full text or supplements before claiming novelty.

## 10k. Full text of source paper (PMC6599641) checked

Full text fetched via NCBI efetch (saved: `de_results/outlier_review/source_paper_PMC6599641.xml`). Pannala et al. 2019, PMID 30974156.

What the paper reports:
- Reference: "rat genome assembly Rnor6.0, ... ENSEMBL Release 92". Pseudoalignment with Kallisto; differential expression with Sleuth (likelihood-ratio test). Our reproduced GEO counts match Rnor_5.0 release 79, so the paper's stated reference conflicts with the GEO counts.
- Sequencing: "Pooled libraries ... 75-bp si[ngle-end]". SRA RunInfo (§2 of this report) gives 51 bp. Conflict unresolved; this report keeps 51 bp from SRA.
- DEGs at FDR < 0.1: liver 1,383 (5 h) and 2,551 (10 h); kidney 566 (5 h) and 654 (10 h). The paper treats the kidney count as organ-specific response. It does not address kidney RNA contamination in liver samples.
- Enrichment: DAVID, Benjamini p < 0.1. Nucleotide, carbohydrate and lipid metabolism altered at both time points. Pyrimidine metabolism down. Glycine, serine and threonine metabolism up (glutathione-synthesis compensation).
- Not mentioned anywhere in the text: ribosome, rRNA, biogenesis, steroid, sterol, cholesterol, Gclc, Gclm, Hmox1, Srxn1, Cdkn1a, Nrf2.

Novelty assessment for our 10 h signals:
- Ribosome biogenesis up at 10 h: not reported in the text. Candidate novel result. Caveat: the paper's DEGs were mapped to a metabolic model (GENRE) before enrichment, so non-metabolic ribosome genes may have been filtered out. Absence is not proof of absence.
- Sterol/steroid biosynthesis down at 10 h: not named. Partially overlaps the paper's "lipid metabolism altered at both time points". Only partial overlap.
- Our DEG counts are not directly comparable (DESeq2 padj < 0.05 vs Sleuth FDR < 0.1; different reference; different contamination handling).

Action: any novelty claim must note the paper's Rnor6.0 reference and the 75 vs 51 bp conflict.

## 10l. Conflict resolution: read length

- Raw reads streamed from SRA for SRR11561360 (first 20,000 spots, `fastq-dump -X 20000`): all reads 51 nt (min 51, max 51, mean 51).
- Result: 51 bp confirmed from the reads. The source paper's "75-bp single-end" (PMC6599641) is not supported by this run. §2 stands.
- Caveat: one run only. Other 31 SRRs were not read directly. The SRA RunInfo `avgLength` = 51 in §2 was checked for the pilot run; I have not confirmed it for every run.

## 10m. Conflict resolution: reference (paper's Rnor6.0 release 92)

Test: GEO's 28,420 target IDs vs IDs in Ensembl release 92 Rnor6.0 `cdna.all.fa.gz` (31,715 unique IDs). Same method as §7.

- Matched: 22,644 / 28,420 = 79.68%. 5,776 GEO targets are absent from release 92.
- Compare: release 80 Rnor6.0 = 79.80% (§7). Release 79 Rnor_5.0 = 100.00% (§7, §8).

Result: release 92 Rnor6.0 does not reproduce GEO's target set. The paper's stated Rnor6.0 / release 92 reference is not the index behind GEO's counts. The index matching GEO is Rnor_5.0 release 79 (§8: counts reproduced exactly). Conflict resolved in favour of release 79.

## 10n. Novelty decision (current evidence)

Evidence checked:
- Source paper full text (PMC6599641, §10k): no ribosome, rRNA, biogenesis, sterol or cholesterol mention. Lipid metabolism altered at both time points (general).
- Literature search (one standard query, rat APAP transcriptomics + ribosome/rRNA/sterol): no source found reporting early ribosome biogenesis down or up. Pyrimidine metabolism down and cholesterol biosynthesis listed in rat APAP studies, direction not confirmed in snippets. Results: [PMC6076258](https://pmc.ncbi.nlm.nih.gov/articles/PMC6076258), [Sci Rep 2018](https://link.springer.com/10.1038/s41598-018-30149-7).

Grading:
- **Ribosome biogenesis up at 10 h (adjusted model §10e/§10f):** not found in the source paper's text or in the one literature search. Candidate novel. Not validated: possible composition/technical artefact not fully excluded (§10g: ribosomal protein share +0.45 pp), and the paper's GENRE filtering may hide it.
- **Sterol/steroid biosynthesis down at 10 h:** partial overlap with the paper's general "lipid metabolism" claim. Not novel at pathway level.
- **Gclc/Gclm direction:** 5 h negative and 10 h positive. Not novel; unexpected at 5 h.

Decision: no novelty claim yet. The only candidate is ribosome biogenesis at 10 h. To make a claim, the ribosome signal needs (a) a check against the paper's supplementary gene-level tables, and (b) a sensitivity test with ribosomal genes excluded from the GENRE-equivalent set.

## 10o. Ribosome sensitivity test

Method: remove 1,429 ribosome-related ENSEMBL genes (GO:0042254, GO:0022613, GO:0006364, GO:0016072 and descendants, plus Rpl/Rps genes) from both the significant set and the universe. Re-run GO BP enrichment (clusterProfiler, BH q < 0.05). Script: `de_results/outlier_review/run_ribo_sens.R`. Files: `GO_BP_ribo_removed_{adj10h,kidneyexcl10h}_{up,down}.csv`.

| Model, 10 h | Set | Genes (all → ribo-removed) | BP terms | Top terms |
|---|---|---|---|---|
| Adjusted (§10e) | up | 1,674 → 1,534 | 101 | translation (9e-05); protein biosynthetic process; nucleobase-containing small molecule metabolism |
| Adjusted (§10e) | down | 1,453 → 1,445 | 47 | steroid metabolic process (6.3e-10); steroid biosynthetic process (4.7e-08) |
| Kidney-excluded (§10d) | up | 1,493 → 1,362 | 73 | nucleobase-containing small molecule metabolism; translation (4e-05) |
| Kidney-excluded (§10d) | down | 1,304 → 1,298 | 55 | steroid metabolic process (2.6e-10) |

Interpretation:
- The sterol/steroid suppression at 10 h survives removal of ribosome genes, in both models.
- The ribosome-biogenesis term itself is removed by design, so its loss is expected and not evidence on its own.
- After removal, the up-regulated set still enriches **translation** and protein biosynthesis, with nucleobase metabolism. Removing the Rpl/Rps and biogenesis genes does not remove this translation signal. The 10 h up signal is therefore broader than ribosome biogenesis alone.
- Limit: "translation" genes overlap with ribosome genes (eIFs, tRNA synthetases). This test removes a defined set, not a biological process; treat as partial.

Result: sterol/steroid suppression is robust. The up-regulated ribosome/translation signal is partly, not fully, explained by ribosome genes. Novelty claim (§10n) still needs the paper's supplementary gene tables.

## 10p. Supplementary gene tables: not obtained

Supplement links are on PMC6599641 (files `NIHMS1527267-supplement-1..9`, `.xlsx`/`.pdf`/`.xml`). Automated download to `/articles/instance/6599641/bin/...` returned a reCAPTCHA challenge page, not the files. Not bypassed. Status: supplements not in hand. The gene-level novelty check (§10n) remains open until the user downloads the files manually from https://pmc.ncbi.nlm.nih.gov/articles/PMC6599641/.

## 10q. Author manuscript read (nihms-1527267.pdf, Downloads)

Text extracted with poppler `pdftotext -layout` (installed via Homebrew). Scratch copy: `scratchpad/nihms.txt`.

- Terms in full text: ribosom*, rRNA, biogenesis, steroid, sterol, cholesterol, Gclc, Gclm, Hmox1, Srxn1, Mt2A, Cdkn1a: 0 hits each. "translation" appears once (human translation of biomarkers, unrelated).
- DE method: FDR < 0.1, DAVID enrichment, Benjamini p < 0.1.
- Fig. 3 pathway enrichment uses only **metabolic genes mapped to the liver network model**. Non-metabolic genes (ribosome and translation genes) were excluded by design. Absence of ribosome terms is therefore expected and is not evidence against the 10 h signal.
- Reported: nucleotide, carbohydrate and lipid metabolism altered at both time points; pyrimidine metabolism down; amino-acid (GSH-precursor) metabolism up.
- Supplementary Table S4: described as "details of the total number of identified genes" per tissue and time point. Likely contains the full DE gene list. Not in hand (§10p). Supplementary Tables S1–S3, S5–S7 are model tasks, exchange rates, and metabolite predictions, not gene lists.

Status: novelty check (§10n) cannot be completed from the manuscript. Required next: Supplementary Table S4 (xlsx), to test ribosome and sterol genes against the full DE list.

## 10r. Source paper supplementary DEG table (Supplement 5) and novelty test

Source: NIHMS1527267-supplement-5.xlsx (PMC6599641, downloaded via built-in browser). Sheets: DEGs_Liver5h, DEGs_Liver10h, DEGs_Kidney5h, DEGs_Kidney10h. Columns: Ensembl transcript, pval, FDR, log fold change, Ensembl gene, gene name, Entrez.

Counts reproduce the paper's text exactly (FDR < 0.1): liver 5 h 1,383; liver 10 h 2,551; kidney 5 h 566; kidney 10 h 654. Sheets exported to `de_results/source_paper_supp/paper_S5_*.csv`. Script: `paper_go.R`.

Enrichment on the paper's own liver DEG lists (all genes, not only metabolic; GO BP, BH q < 0.05, universe = all rows in sheet):
- Liver 10 h up (1,259 genes): ribonucleoprotein complex biogenesis (padj 1.3e-25); ribosome biogenesis (1.1e-23); rRNA metabolic process (1.2e-14); rRNA processing (3.1e-14); translational initiation (2.6e-07).
- Liver 10 h down (1,185 genes): steroid metabolic process (3.8e-10); cholesterol biosynthetic process (8.8e-10); sterol biosynthetic process (8.8e-10).
- Liver 5 h down (801 genes): sterol metabolic process (3.3e-05); cholesterol biosynthesis (4.1e-05).
- Liver 5 h up: 0 terms.

Direct gene check, liver 10 h (log FC, FDR): Fdft1 −1.17 (1.6e-19); Hmgcs1 −1.37 (2.8e-14); Dhcr7 −1.08 (9.9e-13); Idi1 −1.48 (1.6e-09); Sqle −1.13 (1.8e-06); Fdps −1.24 (2.7e-10); Mvd −0.91 (2.2e-05). Ribosome biogenesis genes up: Ddx21 +0.61 (2.9e-14); Nop56 +0.53 (2.4e-06); Gnl3 +0.49 (7.1e-04).

Interpretation:
- The ribosome-biogenesis and sterol-suppression signals are **in the source paper's own gene-level data** at 10 h. The paper's text and Fig. 3 do not report them, because the pathway analysis was restricted to metabolic genes (§10q).
- This is a replication of our result, not an independent finding: it is the same GEO raw data analysed with Sleuth (FDR < 0.1) rather than DESeq2.
- Novelty status updated: "not discussed in the paper" is supported; "not present in the data" is refuted. A novelty claim must be framed as an unreported signal in an existing dataset, not a new observation.

## 10s. Concordance with source paper (liver 10 h)

Our primary adjusted model (§10e, DESeq2) vs source paper Supplement 5 (Sleuth, FDR < 0.1):
- Common genes: 9,870. Pearson r of log2FC = 0.857.
- Significant in both (ours padj < 0.05 ∩ paper FDR < 0.1): 1,978. Sign agreement: 1,978 / 1,978.
- Our log2FC magnitudes are larger than the paper's (e.g. Hmox1 4.49 vs 3.16; Idi1 −2.22 vs −1.48). Method difference (DESeq2 vs Sleuth, covariate adjustment), not a direction disagreement.

Result: our 10 h analysis reproduces the source paper's gene-level results. Ribosome-biogenesis up and sterol-biosynthesis down are present in both, with consistent direction.

Novelty (updated §10n): not a new observation. Both signals are in the source dataset's own table (§10r) and unreported in the paper's text. A claim would be a reanalysis finding, not independent discovery.

## 10t. WGCNA feasibility, 10 h (n = 16)

Input: 10 h samples (8 APAP, 8 Vehicle), VST, kidney score removed with `removeBatchEffect` (group kept in design), top 5,000 variable genes, signed network. Scripts: `de_results/outlier_review/wgcna_feas.R`, `wgcna_modules.R`. Outputs: `wgcna_module_group_10h.csv`.

Soft threshold: scale-free R² never reached 0.80. Best: power 16, R² = 0.777, mean k = 80. Default criterion not met, so the network is weakly scale-free at this n.

Modules (power 16, minModuleSize 30, mergeCutHeight 0.25): 9 modules, 190 genes unassigned (grey). Eigengene vs APAP (BH across modules):
- ME4 (542 genes): r = −0.98, padj 1.6e-10 (down in APAP).
- ME2 (1,323 genes): r = +0.92, padj 2.2e-06 (up in APAP).
- ME3 (653), ME8 (50): r ≈ −0.62, padj 0.03.
- ME1 (1,696): r = −0.50, padj 0.09. Others not associated.

Verdict: **feasibility failed on the standard criterion; exploratory only.**
- Scale-free fit below 0.80 at any power.
- Module stability was not tested. Split-half on 8 vs 8 is too small to be informative.
- Strong eigengene–group correlations are expected from unsupervised clustering with a two-group contrast. They are not evidence of biology until stability is shown.
- Not for publication-level modules at n = 16 per time point.

## 10u. WGCNA module stability, 10 h (bootstrap)

Method: 50 bootstrap resamples of the 16 samples (with replacement; resamples lacking both groups excluded, none occurred). Modules rebuilt at power 16 with the §10t settings. Adjusted Rand index (ARI) of gene module assignments vs the original run, over genes assigned to a module in the original. Script: `de_results/outlier_review/wgcna_stab.R`. Output: `wgcna_10h_bootstrap_ARI.csv`.

Result: ARI median 0.364, IQR 0.246–0.451 (valid resamples: 50/50).

Verdict: **modules are unstable.** ARI about 0.36 means most module membership changes under resampling. Module–APAP associations in §10t are not reliable at n = 16. WGCNA stays exploratory and is not a basis for claims.

## 10v. Search for independent APAP rat liver RNA-seq (validation)

Search: NCBI GDS, rat + acetaminophen/paracetamol + liver: 850 hits. Expression-by-sequencing candidates checked:

- **GSE148853**: superseries containing GSE148828 (same animals). Not independent.
- **GSE144219 (Rx-TGx)**: 743 samples; APAP arm = 3 liver samples, 1,000 mg/kg, 4 days repeated dosing. No 5 h or 10 h timepoint. Too few and wrong design for time-matched validation.
- **GSE122315**: 26 samples; APAP 1,000 mg/kg, 5 days repeated oral dosing. Wrong timepoint.
- **GSE152128**: TempO-seq in primary rat hepatocytes, not liver tissue in vivo.
- Microarray APAP series (GSE5595, GSE5860, GSE5652, GSE32891, GSE42182, GSE205202): array platform, not RNA-seq; no matched 10 h design checked in full.

Result: **no independent, time-matched (5 h / 10 h), in vivo rat liver RNA-seq dataset found.** External validation of the 10 h ribosome and sterol signals is not possible with current public data at this design. Microarray candidates (GSE205202, GSE5595) could give partial support on direction only; not checked yet.

## 10w. External check: GSE205202 (rat liver microarray, APAP 1,000 mg/kg)

Design (GEO): Sprague-Dawley rats, APAP 1,000 mg/kg oral vs vehicle at 3, 6, 9, 24 h, n = 5 per group; untreated 0 h. Platform GPL22499 (Rat230_2). Closest timepoint to our 10 h: **9 h (n = 5 vs 5)**. No 10 h.
Analysis: log2 RMA values from the series matrix. Probe → Entrez → symbol (org.Rn.eg.db). Per-gene mean difference and Welch t. Script: `de_results/external_GSE205202/gse205202_check.py`. Output: `gse205202_rat_apap_{9,24}h.csv`.

Replication of 10 h signals at 9 h (APAP vs vehicle, log2 difference):
- Sterol: Fdft1 −2.12 (t −13.1), Dhcr7 −1.66 (t −12.6), Hmgcs1 −0.93 (t −2.1), Mvd −0.48 (t −4.3): **down, replicated**. Idi1 +0.99 and Sqle +0.93: **up, not replicated**.
- Ribosome/rRNA: Nop56 +2.47 (t 32.1), Gnl3 +1.80 (t 10.0), Npm1 +1.07 (t 14.3): **up, replicated**.
- Markers: Srxn1 +4.70, Hmox1 +4.17, Cdkn1a +1.78: strong induction at 9 h.
- Global agreement with our 10 h adjusted model (9,285 shared genes): r = 0.41, sign agreement 64%. At 24 h: r = 0.23, 59%.

Caveats:
- Array, not RNA-seq. 9 h, not 10 h. n = 5 per group.
- Global r = 0.41 is moderate. Replication is gene-set level for sterol and ribosome, not genome-wide.
- Sterol replication is partial (Idi1, Sqle disagree).

Result: direction of the 10 h ribosome/rRNA induction and the Fdft1/Dhcr7/Hmgcs1 sterol suppression replicate in an independent rat dataset at 9 h. This supports the direction of these signals, not their magnitude or novelty. Confidence: moderate.

## §10x Gclc/Gclm direction check (all models and source paper)

Source: de_results/outlier_review/ DESeq2 tables (unadjusted, kidney-excluded, adjusted primary) and de_results/source_paper_supp/paper_S5_liver{5h,10h}.csv.

| Model | Gclc 5 h (log2FC, padj) | Gclm 5 h (log2FC, padj) | Gclc 10 h (log2FC, padj) | Gclm 10 h (log2FC, padj) |
|---|---|---|---|---|
| Unadjusted (32 samples) | −0.51, 0.011 | −0.72, 0.0016 | +0.66, 0.0009 | +0.57, 0.044 |
| Kidney-excluded (25 samples) | −0.43, 0.108 | −0.91, 0.0002 | +0.55, 0.0038 | +0.50, 0.112 |
| Primary adjusted (32 samples, kidney covariate) | −0.54, 0.011 | −0.68, 0.0067 | +0.51, 0.0077 | +0.45, 0.139 |
| Source paper Supplement 5 | −0.34, FDR 0.021 | −0.47, FDR 0.0059 | +0.44, FDR 0.0028 | +0.35, FDR 0.135 |

Findings:
- 5 h direction is negative in every model and in the source paper's table. Not a kidney-adjustment artifact.
- 10 h direction is positive in every model and in the source paper's table.
- Gclc 5 h is significant (padj < 0.05) in unadjusted and primary models, not in kidney-excluded (padj 0.108). Gclm 5 h is significant in all three models. Gclm 10 h is not significant in primary (padj 0.139) or kidney-excluded (0.112).
- Correction: earlier note "unadjusted and kidney-excluded models disagree" was wrong for these genes. They agree.
- Mouse literature reports Nrf2-driven Gclc/Gclm induction after APAP (24–48 h). Our 5 h down and 10 h up do not match that timing or sign at 5 h. Unexplained. Needs time-matched rat data or an explicit decision to omit.
- Confidence: high that the direction is consistent across models in this dataset; low on biological interpretation.

## §10y Source paper supplements 6–8

Downloaded via built-in browser from PMC6599641 (user approved). Copies in de_results/source_paper_supp/.
- Supplement 6 (Supplementary Table S5): global metabolomic profiling of blood. 261,724 bytes.
- Supplement 7 (Supplementary Table S6): model comparison and potential metabolites in highly enriched pathways. 18,844 bytes.
- Supplement 8 (Supplementary Table S7): multi-tissue model predictions for blood and urine metabolite changes. 64,000 bytes.

All three are valid xlsx archives (zip signature checked). Contents are metabolomic and model-prediction tables, not transcript-level DE. Captions taken from PMC page; sheet contents parsed in §10z (superseded: no longer 'not yet parsed'). No transcript DE result in these files. They do not change §10r–§10x.

## §10z Sheet check, supplements 6–8

Parsed with stdlib zipfile (no openpyxl). Not transcript-level; metabolite-level only.
- Supp 6 (blood metabolomics, measured): sheets "Explanation" and "Pathway Heat Map" (577 rows). Plasma ratios with p/q per comparison. Glutathione pathway: GSSG (p 6.99e-4 in one column), cysteine-glutathione disulfide, ophthalmate (up, p 7e-7 in one column). Sterols (cholesterol, 7-hydroxycholesterol) present with significant entries. Column-to-timepoint mapping not confirmed from header.
- Supp 7 (plasma and urine, FDR < 0.1, measured APAP log2FC vs model-predicted change): Purine/pyrimidine shifts (inosine −2.74 at 5 h; adenosine +2.21 at 5 h; AMP −1.64 at 5 h). Cysteine/methionine: cysteine −0.56, N-acetylmethionine +0.37. Glutathione block: GSSG −1.15 (plasma, 10 h; corrected from 5 h, see §10z-fix). Cholesterol +0.28 (5 h) and +1.07 (10 h) in the first measured column group; column mapping confirmed by cell refs in §10z-fix (this line superseded).
- Supp 8 (model-predicted TIMBR production scores, not measured): liver 5 h: GSH −0.44, GSSG −0.40, cysteine −0.68, guanosine +1.20, NAD+ +0.57. Liver 10 h: GSH −0.22, GSSG −0.21, cysteine −0.44, cholesterol −1.08, guanosine +1.73, NAD+ +0.66. Multi-tissue sheets same direction.

Relevance:
- Predicted GSH/GSSG decrease at 5 h is directionally consistent with our Gclc/Gclm 5 h decrease (§10x). Both are model or transcript signals, not measured glutathione in the same animals. Not confirmation.
- Predicted cholesterol decrease at 10 h (liver) matches our sterol-biosynthesis down signal (§10d/§10e). Same caveat.
- Supplements 6–8 do not validate ribosome or rRNA findings. They are metabolite-level only.
- Supp 8 values are predictions from the source paper's own model. Not independent evidence.


## §10z-fix Column mapping, supplements 6 and 7

- Supp 6 "Pathway Heat Map": fold-change column Q = Drug 5h / Vehicle 5h; column R = Drug 10h / Vehicle 10h. Verified: Q and R match the ratio of mean-value columns (AJ/AL and AI/AK) within 0.3 log2 for 569/569 metabolites. Mean columns AI–AL = Drug 10h, Drug 5h, Vehicle 10h, Vehicle 5h.
- Supp 6 p/q contrast columns (Z–AG) have inconsistent header labels across rows 6–8. The contrast each p/q pair tests is NOT resolved. Treat the GSSG (p 6.99e-4) and ophthalmate (p 7e-7) p-values in §10z as unassigned. Do not cite them as 5 h or 10 h effects.
- Supp 7 (Sheet1): columns are grouped Plasma (APAP 5 h log2FC, Model 5 h, APAP 10 h log2FC, Model 10 h) then Urine (same four). Plasma cholesterol: +0.275 at 5 h, +1.07 at 10 h. Plasma inosine −2.74 (5 h). Plasma AMP −1.64 (5 h). GSSG is E57 (APAP 10 h, plasma, −1.15) and F57 (Model 10 h, −0.43). Confirmed from cell references. Earlier 5 h attribution was wrong.
- Corrections to §10z: the cholesterol, inosine and AMP values are plasma. The GSSG −1.15 value is not confirmed as 5 h.

- Confirmed by cell refs (supp 7, sheet1): Plasma block = C–F (APAP 5 h, Model 5 h, APAP 10 h, Model 10 h); Urine block = H–K. Plasma inosine (C) and AMP (C) are 5 h; cholesterol C/E are 5 h/10 h.

## §10z-final Supp 6 p-value contrasts: not resolvable from files

- Supp 6 headers show "Two-Way ANOVA" and "ANOVA Contrasts" blocks, but contrast labels conflict across rows 6–8.
- Manuscript methods (scratchpad nihms.txt, lines ~404–413) say: log-transformed data, Welch's two-sample t-test (p < 0.05) between experimental groups, FDR (q-value). They do not define the Two-Way ANOVA contrasts in the heat map.
- Conclusion: supp 6 p/q pairs for individual contrasts (5 h vs 10 h, drug vs vehicle) cannot be assigned with confidence. Use fold-change columns Q (5 h) and R (10 h) only. Do not cite supp 6 p-values by timepoint.
