import os, numpy as np, pandas as pd, matplotlib.pyplot as plt

os.makedirs("results", exist_ok=True)
os.makedirs("figures", exist_ok=True)

# Load
v = pd.read_csv("data/sim_variants.csv")
sv = pd.read_csv("data/sv_breakpoints.csv")
v = v.sort_values(["chrom","pos"]).reset_index(drop=True)

# Compute IMD (inter-mutation distance)
v["imd"] = v["pos"].diff().fillna(np.nan)
# Simple kataegis call: windows of >=6 muts with median IMD < 2000 bp
window = 6
threshold = 2000
starts = []
for i in range(len(v)-window+1):
    med = v.loc[i:i+window-1, "imd"].median()
    if med < threshold:
        starts.append(i)

clusters = []
visited = set()
for s in starts:
    if any(j in visited for j in range(s, s+window)): 
        continue
    # Extend greedily while IMD stays short
    end = s + window
    while end < len(v) and v.loc[end, "imd"] < threshold:
        end += 1
    idx = list(range(s, end))
    for j in idx: visited.add(j)
    clusters.append(idx)

# Summarize clusters
rows = []
for idx in clusters:
    sub = v.iloc[idx]
    span = int(sub["pos"].max() - sub["pos"].min())
    n = len(sub)
    med_imd = float(sub["imd"].median())
    # "APOBEC-like" enrichment: fraction of TpCpW among cluster vs background
    frac_cluster = (sub["context"] == "TpCpW").mean()
    frac_bg = (v[~v.index.isin(sub.index)]["context"] == "TpCpW").mean()
    # Distance to nearest SV breakpoint
    d_bp = int(np.min(np.abs(sub["pos"].mean() - sv["pos"])))
    rows.append({"chrom":"chr1","start":int(sub["pos"].min()),"end":int(sub["pos"].max()),
                 "n_snvs":n,"span_bp":span,"median_imd":med_imd,
                 "frac_TpCpW_cluster":frac_cluster,"frac_TpCpW_background":frac_bg,
                 "nearest_sv_bp":d_bp})

res = pd.DataFrame(rows).sort_values("start")
res.to_csv("results/kataegis_calls.csv", index=False)

# Rainfall plot
plt.figure(figsize=(10,4))
plt.scatter(v["pos"], np.log10(v["imd"].replace(0, np.nan)), s=4)
for _, r in res.iterrows():
    plt.axvspan(r["start"], r["end"], alpha=0.2)
for bp in sv["pos"].values:
    plt.axvline(bp, linestyle="--", alpha=0.5)
plt.xlabel("Genomic position (chr1)")
plt.ylabel("log10(IMD)")
plt.title("Rainfall plot with called kataegis (shaded) and SV breakpoints (dashed)")
plt.tight_layout()
plt.savefig("figures/rainfall.png", dpi=200)
print("Wrote results/kataegis_calls.csv and figures/rainfall.png")
