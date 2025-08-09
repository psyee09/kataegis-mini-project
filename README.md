# Kataegis Mini Project

A small, portfolio-friendly project to model and detect **kataegis** (APOBEC-like hypermutation clusters) and relate them to structural variant (SV) breakpoints.

## What you'll build
1. A simulator that creates background mutations plus a few kataegis clusters and optional SV breakpoints.
2. A detection notebook that:
   - computes inter-mutation distances (IMDs),
   - calls clusters via simple rules,
   - checks APOBEC-like trinucleotide motif enrichment (mocked here on simulated data),
   - measures distance to nearest SV breakpoint,
   - produces a rainfall plot and a summary table.
3. A short report (`report.md`) with your findings and figures, ready for GitHub.

> **Note:** You can swap the simulator with real VCF/MAF later and re-use the same pipeline.

## Quickstart
```bash
pip install -r requirements.txt
python src/simulate.py --seed 13 --n 3000 --clusters 3 --chrom-len 5_000_000
python src/detect.py
```

Outputs:
- `data/sim_variants.csv` — simulated variants (chrom,pos,ref,alt,context,is_cluster).
- `data/sv_breakpoints.csv` — simulated SV breakpoints.
- `figures/rainfall.png` — rainfall plot with called clusters.
- `results/kataegis_calls.csv` — table of detected clusters with stats.

## Next steps (ideas)
- Replace the simulator with public MAF/VCF to reproduce real kataegis.
- Add APOBEC motif calling from reference genome (hg38) using `pyfaidx`.
- Compare your calls to `katdetectr`/`SeqKat` (R) and discuss differences.
- Turn this into a Snakemake pipeline and a small Streamlit app for visualization.
