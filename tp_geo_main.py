# -*- coding: utf-8 -*-
# ============================================================
# University of Batna 2
# TP M1 Bioinformatics - Automation & GEO Visualization
# ============================================================

import GEOparse
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import os
import numpy as np
from datetime import datetime

# =======================
# TP CONFIGURATION
# =======================
geo_id = "GSE11121"  # Stable and lightweight dataset
BASE_DIR = os.getcwd()
DATA_DIR = os.path.join(BASE_DIR, "data")
RESULTS_DIR = os.path.join(BASE_DIR, "results")
LOG_FILE = os.path.join(BASE_DIR, "logs", "tp_geo_log.txt")

os.makedirs(DATA_DIR, exist_ok=True)
os.makedirs(RESULTS_DIR, exist_ok=True)

# =======================
# LOG FUNCTION
# =======================
def log(msg):
    timestamp = datetime.now().strftime("%Y-%m-%d %H:%M:%S")
    message = f"[{timestamp}] {msg}"
    print(message)
    with open(LOG_FILE, "a", encoding="utf-8") as f:
        f.write(message + "\n")

# =======================
# STEP 1 — GEO Download
# =======================
log(f"🔽 Downloading dataset {geo_id} from NCBI GEO...")
gse = GEOparse.get_GEO(geo=geo_id, destdir=DATA_DIR)
log("✅ Download complete.")

# =======================
# STEP 2 — Metadata
# =======================
title = gse.metadata.get("title", ["Title not available"])[0]
log(f"Study title: {title}")
log(f"Number of samples: {len(gse.gsms)}")

# =======================
# STEP 3 — Expression Data Extraction
# =======================
log("📊 Extracting and merging expression data...")

tables = []
for gsm_name, gsm in gse.gsms.items():
    df = gsm.table.copy()

    # Automatic detection of the ID column
    id_col = None
    for candidate in ["ID_REF", "ID", "Gene", "GENE_SYMBOL", "SPOT_ID"]:
        if candidate in df.columns:
            id_col = candidate
            break

    if id_col is None or "VALUE" not in df.columns:
        log(f"⚠️ Sample ignored (missing columns): {gsm_name}")
        continue

    df = df[[id_col, "VALUE"]].set_index(id_col)
    df.rename(columns={"VALUE": gsm_name}, inplace=True)
    tables.append(df)

if not tables:
    raise ValueError("No valid table found — please check the GEO ID.")

expression_data = pd.concat(tables, axis=1).dropna()
expression_data["mean_expression"] = expression_data.mean(axis=1)
log(f"✅ Merge successful: {expression_data.shape[0]} genes, {expression_data.shape[1]-1} samples.")

# =======================
# STEP 4 — Statistics
# =======================
log("📈 Calculating descriptive statistics...")
stats = expression_data["mean_expression"].describe()
stats.to_csv(os.path.join(RESULTS_DIR, "summary_stats.txt"), sep="\t")
log("✅ Statistics saved in results/summary_stats.txt")

# =======================
# STEP 5 — Histogram
# =======================
plt.figure(figsize=(10, 5))
sns.histplot(expression_data["mean_expression"], bins=50, kde=True, color="#1f77b4")
plt.title("Distribution of Mean Gene Expression Levels")
plt.xlabel("Mean Expression (log2)")
plt.ylabel("Frequency")
plt.tight_layout()
plt.savefig(os.path.join(RESULTS_DIR, "hist_expression.png"))
plt.close()
log("📊 Histogram saved in results/hist_expression.png")

# =======================
# STEP 6 — Heatmap + Clustering
# =======================
log("🧠 Generating a heatmap with clustering...")

subset = expression_data.drop(columns=["mean_expression"]).sample(n=min(50, len(expression_data)), random_state=42)
sns.clustermap(
    subset,
    cmap="coolwarm",
    metric="euclidean",
    method="average",
    figsize=(10, 10)
)
plt.savefig(os.path.join(RESULTS_DIR, "heatmap_clustering.png"))
plt.close()
log("🔥 Heatmap saved in results/heatmap_clustering.png")

# =======================
# STEP 7 — Final Export
# =======================
expression_data.to_csv(os.path.join(RESULTS_DIR, "expression_cleaned.csv"))
log("✅ Data exported to results/expression_cleaned.csv")

log("🎉 TP executed successfully! Check the results/ folder.")