# Validation and robustness

- `robustness.py`: 500-run Monte Carlo of the storm erosion ranking (C ±50% by land-cover class, K ±15%, CHIRPS rain ±20%, rain exponent 1.0–2.0, LS cap) and a Gi* scale test at 0.5, 1 and 2 km cells. Output: `robustness_summary.json`.
- `sdr_stats.py`: summary of the SuperMap sediment connectivity (IC, Borselli 2008) and delivery ratio (SDR, Vigiak 2012) layers. Output: `sdr_stream_summary.json` (streams = ≥1,000 cells) and `sdr_summary.json` (first run, flow length to the outlet instead of the nearest stream; kept for comparison).

The IC/SDR rasters themselves were made in SuperMap iDesktopX 2026 (Resample, Raster Algebra, weighted Flow Accumulation, weighted Flow Length). SDR uses InVEST default parameters and is not calibrated; read it as a ranking.
