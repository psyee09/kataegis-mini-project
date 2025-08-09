# Results summary

- See `figures/rainfall.png` for the rainfall plot.
- `results/kataegis_calls.csv` lists called clusters with SNV counts, span, median IMD, APOBEC-like context enrichment, and distance to the nearest SV breakpoint.

## Notes
- This dataset is simulated; replace `data/sim_variants.csv` with real VCF/MAF-derived SNVs and `data/sv_breakpoints.csv` with real SV breakpoints to reproduce real kataegis.
- Thresholds (`window`, `threshold`) in `src/detect.py` are intentionally simple; feel free to re-implement with HMM or changepoint methods.
