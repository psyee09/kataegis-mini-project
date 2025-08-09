import argparse, os, numpy as np, pandas as pd
np.random.seed(0)

def simulate(chrom_len=5_000_000, n=3000, clusters=3, seed=13):
    rng = np.random.default_rng(seed)
    # Background mutations as inhomogeneous Poisson (here uniform for simplicity)
    positions = rng.integers(1, chrom_len, size=n)
    positions.sort()
    # Simulate a few kataegis clusters: tight groups with APOBEC-like contexts
    cluster_info = []
    mut_pos = positions.tolist()
    for i in range(clusters):
        center = int(rng.uniform(0.1*chrom_len, 0.9*chrom_len))
        size = rng.integers(10, 30)  # number of muts in cluster
        spread = rng.integers(100, 1000)  # ~100-1000 bp window
        pts = np.clip(rng.normal(center, spread/6, size=size).astype(int), 1, chrom_len-1)
        cluster_info.append((center, spread, size))
        mut_pos.extend(pts.tolist())
    mut_pos = np.array(mut_pos, dtype=int)
    mut_pos.sort()

    # Make ref/alt and a crude "APOBEC-like" context tag for cluster mutations
    ref = np.array(["C"]*len(mut_pos))
    alt = np.where(np.random.rand(len(mut_pos)) < 0.6, "T", "G")  # C>T or C>G
    # Mark cluster points (approximate by local density around simulated centers)
    is_cluster = np.zeros(len(mut_pos), dtype=bool)
    for (center, spread, size) in cluster_info:
        is_cluster |= (np.abs(mut_pos - center) < spread)

    # Mock motif context: tag a fraction of cluster muts as TpCpW
    context = np.where(is_cluster & (np.random.rand(len(mut_pos)) < 0.7), "TpCpW", "other")

    df = pd.DataFrame({
        "chrom": "chr1",
        "pos": mut_pos,
        "ref": ref,
        "alt": alt,
        "context": context,
        "is_cluster_truth": is_cluster
    })

    # SV breakpoints near each cluster center
    sv_bp = []
    for (center, spread, size) in cluster_info:
        sv_bp.append(center + int(rng.normal(0, spread/3)))
    sv = pd.DataFrame({"chrom": "chr1", "pos": np.clip(sv_bp, 1, chrom_len-1)})

    return df, sv

if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--chrom-len", type=int, default=5_000_000)
    ap.add_argument("--n", type=int, default=3000)
    ap.add_argument("--clusters", type=int, default=3)
    ap.add_argument("--seed", type=int, default=13)
    args = ap.parse_args()

    df, sv = simulate(args.chrom_len, args.n, args.clusters, args.seed)
    os.makedirs("data", exist_ok=True)
    df.to_csv("data/sim_variants.csv", index=False)
    sv.to_csv("data/sv_breakpoints.csv", index=False)
    print("Wrote data/sim_variants.csv and data/sv_breakpoints.csv")
