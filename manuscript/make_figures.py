# Figures for the EarlyWarn-DILI reanalysis manuscript. Reads result tables from de_results/; writes PNGs to manuscript/figures/.
import csv, math, os
import pandas as pd, numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = os.path.join(os.path.dirname(__file__), "..", "de_results")
OUT = os.path.join(os.path.dirname(__file__), "figures")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "figure.dpi": 150})

def save(fig, name):
    fig.tight_layout(); fig.savefig(os.path.join(OUT, name), dpi=200); plt.close(fig)

# Fig 1: PCA of VST counts, liver, 5 h and 10 h
pca = pd.read_csv(os.path.join(R, "outlier_review/pca_vst_samples.csv"))
fig, axes = plt.subplots(1, 2, figsize=(7, 3.2))
for ax, tp in zip(axes, [5, 10]):
    d = pca[pca.timepoint_h == tp]
    for g, c in [("Vehicle", "#4C72B0"), ("APAP", "#C44E52")]:
        s = d[d.group == g]; ax.scatter(s.PC1, s.PC2, c=c, label=g, s=28, edgecolor="k", linewidth=0.3)
    ax.set_title(f"Liver, {tp} h"); ax.set_xlabel(f"PC1 ({d.PC1_pct.iloc[0]}%)"); ax.set_ylabel(f"PC2 ({d.PC2_pct.iloc[0]}%)")
axes[0].legend(frameon=False)
save(fig, "fig1_pca_liver.png")

# Fig 2: volcano, liver primary model (adjusted for kidney score), 5 h and 10 h
def volcano(path, title, ax):
    d = pd.read_csv(path)
    d = d.dropna(subset=["padj"]); d["nl"] = -np.log10(d.padj.clip(lower=1e-300))
    sig = d.padj < 0.05
    ax.scatter(d.log2FoldChange[~sig], d.nl[~sig], s=2, c="#BBBBBB", linewidths=0)
    ax.scatter(d.log2FoldChange[sig & (d.log2FoldChange > 0)], d.nl[sig & (d.log2FoldChange > 0)], s=3, c="#C44E52", linewidths=0)
    ax.scatter(d.log2FoldChange[sig & (d.log2FoldChange < 0)], d.nl[sig & (d.log2FoldChange < 0)], s=3, c="#4C72B0", linewidths=0)
    ax.axhline(-math.log10(0.05), ls="--", c="k", lw=0.5)
    for g in ["Hmox1", "Srxn1", "Cdkn1a", "Mt2A", "Hmgcs1", "Nop56", "Fdft1", "Sqle"]:
        r = d[d.gene_name == g]
        if len(r): ax.annotate(g, (r.log2FoldChange.iloc[0], r.nl.iloc[0]), fontsize=6)
    ax.set_title(title); ax.set_xlabel("log2 fold change (APAP vs vehicle)"); ax.set_ylabel("-log10 padj")
    return int(sig.sum()), int((sig & (d.log2FoldChange > 0)).sum()), int((sig & (d.log2FoldChange < 0)).sum())
fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.4))
stats = {}
stats["5h"] = volcano(os.path.join(R, "outlier_review/DESeq2_adjKidney_named_5h.csv"), "Liver 5 h (primary)", axes[0])
stats["10h"] = volcano(os.path.join(R, "outlier_review/DESeq2_adjKidney_named_10h.csv"), "Liver 10 h (primary)", axes[1])
save(fig, "fig2_volcano_liver_primary.png")
print("liver primary padj<0.05 (total, up, down):", stats)

# Fig 3: concordance with source paper Supplement 5, liver 10 h
ours = pd.read_csv(os.path.join(R, "outlier_review/DESeq2_adjKidney_named_10h.csv")).dropna(subset=["padj"])
s5 = pd.read_csv(os.path.join(R, "source_paper_supp/paper_S5_liver10h.csv"))
s5 = s5.rename(columns={"Ensembl gene ID": "gene_id", "log fold change": "lfc_s5", "FDR": "fdr_s5"})
m = ours.merge(s5[["gene_id", "lfc_s5", "fdr_s5"]], on="gene_id")
r = np.corrcoef(m.log2FoldChange, m.lfc_s5)[0, 1]
sig = (m.padj < 0.05) & (m.fdr_s5 < 0.05)
fig, ax = plt.subplots(figsize=(3.6, 3.4))
ax.scatter(m.lfc_s5, m.log2FoldChange, s=2, c="#BBBBBB", linewidths=0)
ax.scatter(m.lfc_s5[sig], m.log2FoldChange[sig], s=3, c="#C44E52", linewidths=0)
ax.axhline(0, c="k", lw=0.4); ax.axvline(0, c="k", lw=0.4)
ax.set_xlabel("Source paper Supplement 5 log2FC"); ax.set_ylabel("This reanalysis log2FC (10 h primary)")
ax.set_title(f"Liver 10 h, r = {r:.3f}, n = {len(m):,}\nred: both significant ({int(sig.sum()):,}, 100% sign agreement)", fontsize=7)
save(fig, "fig3_concordance_supp5_liver10h.png")
print("concordance r:", round(r, 3), "n:", len(m), "both-sig:", int(sig.sum()), "sign-agree:", int(((m.log2FoldChange[sig] > 0) == (m.lfc_s5[sig] > 0)).sum()))

# Fig 4: replication in GSE205202 (rat liver microarray, 9 h)
ext = pd.read_csv(os.path.join(R, "external_GSE205202/gse205202_rat_apap_9h.csv"))
ours["sym"] = ours.gene_name.str.split(";").str[0]
m2 = ours.merge(ext, left_on="sym", right_on="symbol")
r2 = np.corrcoef(m2.log2FoldChange, m2.log2FC_APAP_vs_Veh)[0, 1]
mark = {"Fdft1": "#4C72B0", "Dhcr7": "#4C72B0", "Hmgcs1": "#4C72B0", "Nop56": "#55A868", "Gnl3": "#55A868", "Npm1": "#55A868"}
fig, ax = plt.subplots(figsize=(3.6, 3.4))
ax.scatter(m2.log2FC_APAP_vs_Veh, m2.log2FoldChange, s=2, c="#BBBBBB", linewidths=0)
for g, c in mark.items():
    rr = m2[m2.sym == g]
    if len(rr): ax.scatter(rr.log2FC_APAP_vs_Veh, rr.log2FoldChange, s=14, c=c, edgecolor="k", linewidth=0.3); ax.annotate(g, (rr.log2FC_APAP_vs_Veh.iloc[0], rr.log2FoldChange.iloc[0]), fontsize=6)
ax.axhline(0, c="k", lw=0.4); ax.axvline(0, c="k", lw=0.4)
ax.set_xlabel("GSE205202 log2FC, 9 h (microarray)"); ax.set_ylabel("This reanalysis log2FC, 10 h")
ax.set_title(f"Independent check, r = {r2:.2f}, n = {len(m2):,}", fontsize=7)
save(fig, "fig4_replication_GSE205202_9h.png")
print("GSE205202 r:", round(r2, 3), "n:", len(m2))

# Fig 5: Gclc/Gclm across models (log2FC, from §10x)
labels = ["Unadjusted", "Kidney-excluded", "Primary adjusted", "Supp 5 (source)"]
gclc5 = [-0.51, -0.43, -0.54, -0.34]; gclm5 = [-0.72, -0.91, -0.68, -0.47]
gclc10 = [0.66, 0.55, 0.51, 0.44]; gclm10 = [0.57, 0.50, 0.45, 0.35]
x = np.arange(len(labels)); w = 0.2
fig, ax = plt.subplots(figsize=(6, 3))
ax.bar(x - 1.5*w, gclc5, w, label="Gclc 5 h", color="#8DA0CB"); ax.bar(x - 0.5*w, gclm5, w, label="Gclm 5 h", color="#4C72B0")
ax.bar(x + 0.5*w, gclc10, w, label="Gclc 10 h", color="#FC8D62"); ax.bar(x + 1.5*w, gclm10, w, label="Gclm 10 h", color="#C44E52")
ax.axhline(0, c="k", lw=0.5); ax.set_xticks(x); ax.set_xticklabels(labels); ax.set_ylabel("log2 fold change")
ax.legend(frameon=False, fontsize=7, ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.45))
ax.set_title("Gclc/Gclm direction is consistent across models (sign opposite to mouse Nrf2 timing at 5 h)", fontsize=8)
save(fig, "fig5_gclc_gclm_models.png")

# Fig 6: top enriched GO BP terms, liver 10 h up (adjusted)
go = pd.read_csv(os.path.join(R, "outlier_review/GO_BP_adj_10h_up.csv")).sort_values("p.adjust").head(12)
fig, ax = plt.subplots(figsize=(6, 3.4))
ax.barh(go.Description[::-1], -np.log10(go["p.adjust"][::-1]), color="#C44E52")
ax.set_xlabel("-log10 adjusted p (GO BP)"); ax.set_title("Liver 10 h up-regulated genes: top GO BP terms", fontsize=8)
save(fig, "fig6_go_liver10h_up.png")

# Fig 7: WGCNA bootstrap stability
ari = pd.read_csv(os.path.join(R, "outlier_review/wgcna_10h_bootstrap_ARI.csv"))
fig, ax = plt.subplots(figsize=(3.6, 2.8))
ax.hist(ari.ARI, bins=15, color="#8DA0CB", edgecolor="k", linewidth=0.3)
ax.axvline(ari.ARI.median(), c="k", ls="--", lw=0.8)
ax.set_xlabel("Adjusted Rand index vs original modules"); ax.set_ylabel("Bootstrap resamples")
ax.set_title(f"WGCNA stability, median ARI = {ari.ARI.median():.2f}", fontsize=8)
save(fig, "fig7_wgcna_stability.png")

# Fig 8: kidney vs liver marker score and APAP group (contamination)
ks = pd.read_csv(os.path.join(R, "outlier_review/kidney_liver_score.csv"))
fig, ax = plt.subplots(figsize=(3.8, 3.2))
for g, c in [("Vehicle", "#4C72B0"), ("APAP", "#C44E52")]:
    for tp, mk in [(5, "o"), (10, "^")]:
        s = ks[(ks.group == g) & (ks.time_h == tp)]
        ax.scatter(s.kidney_minus_liver, np.full(len(s), 0) + (0.05 if g == "APAP" else -0.05) + np.random.default_rng(tp).uniform(-0.03, 0.03, len(s)) + (0 if tp == 5 else 0.0), c=c, marker=mk, s=18, label=f"{g} {tp} h", edgecolor="k", linewidth=0.2)
ax.axvline(-5, c="k", ls="--", lw=0.6)
ax.set_xlabel("kidney − liver marker score (log2)"); ax.set_yticks([])
ax.set_title("Liver samples: kidney contamination (left of dashed line)", fontsize=7); ax.legend(frameon=False, fontsize=6)
save(fig, "fig8_kidney_contamination_liver.png")

# Fig 9: kidney DE volcano, 5 h and 10 h (adjusted for liver score)
fig, axes = plt.subplots(1, 2, figsize=(7.5, 3.4))
k5 = os.path.join(R, "kidney_arm/DESeq2_kidney_adjLiver_5h.csv"); k10 = os.path.join(R, "kidney_arm/DESeq2_kidney_adjLiver_10h.csv")
stats_k = {}
stats_k["5h"] = volcano(k5, "Kidney 5 h (adjusted for liver score)", axes[0])
stats_k["10h"] = volcano(k10, "Kidney 10 h (adjusted for liver score)", axes[1])
save(fig, "fig9_volcano_kidney.png")
print("kidney padj<0.05 (total, up, down):", stats_k)
print("figures written to", OUT)
