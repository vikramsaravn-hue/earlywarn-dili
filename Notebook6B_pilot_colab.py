# EarlyWarn-DILI Notebook 6B (rebuilt): single-sample SRA -> FASTQ -> Kallisto pilot.
# Paste each "# ==== CELL" block into its own Colab cell, in order.
# Pilot sample: GSM4483563 (MS-24, 5 h Vehicle), SRR11561360, 882 MB SRA, 27,170,660 reads.
# Parameters taken from GEO SOFT: kallisto quant --single -l 200 -s 30 (GEO used -b 100; bootstraps do not change est_counts, so omitted here).
# Uses ~6-7 GB peak disk. Do NOT run all 32 samples in this notebook.

# ==== CELL 1: tools
import subprocess, os, gzip, pathlib, urllib.request
def sh(cmd):
    print("$", cmd, flush=True)
    r = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"Command failed ({r.returncode}):\n{r.stderr[-2000:]}")
    return r.stdout
WD = pathlib.Path("/content/EW_6B"); WD.mkdir(parents=True, exist_ok=True); os.chdir(WD)
SRR = "SRR11561360"; GSM = "GSM4483563"
# SRA Toolkit (NCBI) and Kallisto 0.42.4 (version stated by GEO). Confirm URLs still resolve before trusting the pilot.
sh("wget -q -O sratk.tar.gz https://ftp-trace.ncbi.nlm.nih.gov/sra/sdk/current/sratoolkit.current-ubuntu64.tar.gz && tar -xzf sratk.tar.gz")
sh("wget -q -O kal.tar.gz https://github.com/pachterlab/kallisto/releases/download/v0.42.4/kallisto_linux-v0.42.4.tar.gz && tar -xzf kal.tar.gz")
KAL = str(next(WD.glob("kallisto_linux-v0.42.4/kallisto")))
SRATK = str(next(WD.glob("sratoolkit*/bin")))
sh(f"{KAL} version")

# ==== CELL 2: reference index. Ensembl release 79, Rnor_5.0: all 28,420 GEO targets match this file by ID (AUDIT_REPORT §7).
CDNA = WD / "cdna79_rnor5.fa.gz"
if not CDNA.exists():
    sh(f"wget -q -O {CDNA} https://ftp.ensembl.org/pub/release-79/fasta/rattus_norvegicus/cdna/Rattus_norvegicus.Rnor_5.0.cdna.all.fa.gz")
IDX = WD / "rnor5_e79_cdna.idx"
if not IDX.exists():
    sh(f"{KAL} index -i {IDX} {CDNA}")
with gzip.open(CDNA, "rt") as h:
    n_ref = sum(1 for l in h if l.startswith(">"))
print("reference transcripts:", n_ref)

# ==== CELL 3: fetch one SRA run, convert to FASTQ, check read count
sh(f"{SRATK}/prefetch --max-size 20G {SRR}")
sh(f"{SRATK}/fasterq-dump --threads 2 --split-3 -O {WD}/fq {SRR}")  # single-end -> one file
fq = WD / "fq" / f"{SRR}.fastq"
if not fq.exists():
    fq = next((WD / "fq").glob(f"{SRR}*.fastq"))
n_reads = int(sh(f"wc -l < {fq}").strip()) // 4
print("reads in FASTQ:", n_reads, "| expected spots: 27170660")
if n_reads != 27170660:
    raise ValueError("Read count does not match SRA spots. Stop; do not quantify.")
sh(f"gzip -f {fq}")  # kallisto reads gzipped FASTQ
fq_gz = str(fq) + ".gz"

# ==== CELL 4: quantify and compare with GEO's processed file for the same sample
OUT = WD / ("quant_" + SRR)
sh(f"{KAL} quant -i {IDX} -o {OUT} --single -l 200 -s 30 -t 2 {fq_gz}")
import csv
mine = {}
with open(OUT / "abundance.tsv") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        mine[r["target_id"].split(".")[0]] = float(r["est_counts"])
geo_url = "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM448nnn/GSM4483563/suppl/GSM4483563_MS24.tsv.gz"
geo_path = WD / "GSM4483563_MS24.tsv.gz"
if not geo_path.exists():
    sh(f"wget -q -O {geo_path} {geo_url}")
geo = {}
with gzip.open(geo_path, "rt") as f:
    for r in csv.DictReader(f, delimiter="\t"):
        geo[r["target_id"].split(".")[0]] = float(r["est_counts"])
shared = set(mine) & set(geo)
only_mine, only_geo = set(mine) - set(geo), set(geo) - set(mine)
import math
xs = [math.log1p(mine[t]) for t in shared]; ys = [math.log1p(geo[t]) for t in shared]
mx, my = sum(xs)/len(xs), sum(ys)/len(ys)
cov = sum((x-mx)*(y-my) for x, y in zip(xs, ys))
r = cov / math.sqrt(sum((x-mx)**2 for x in xs) * sum((y-my)**2 for y in ys))
exact = sum(1 for t in shared if abs(mine[t]-geo[t]) < 1e-6) / len(shared)
print(f"targets: mine={len(mine)} geo={len(geo)} shared={len(shared)}")
print(f"only in mine={len(only_mine)} | only in GEO={len(only_geo)}")
print(f"log1p(est_counts) Pearson r = {r:.5f} | identical est_counts = {100*exact:.2f}%")
print(f"total est_counts: mine={sum(mine.values()):.0f} geo={sum(geo.values()):.0f}")
