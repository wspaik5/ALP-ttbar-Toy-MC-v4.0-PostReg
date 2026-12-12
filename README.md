# ALP-ttbar Toy MC v4.0 — Post-Registration

**Two-Stage Discriminator at a 3% Loss Budget in a Simplified Run 3 LHCb VELO Upgrade I Material Geometry — Results**

- DOI: [10.5281/zenodo.25116853](https://doi.org/10.5281/zenodo.25116853)
- Pre-registration: [10.5281/zenodo.25037192](https://doi.org/10.5281/zenodo.25037192)
- Predecessor: v3.7 post-registration, [10.5281/zenodo.24999100](https://doi.org/10.5281/zenodo.24999100)
- Date: 2026-12-12
- Author: Won Shik Paik (Independent Researcher, Auckland, New Zealand)

A toy Monte Carlo study (displaced ALP → e⁺e⁻ in tt̄), not a detector simulation.

## Result

**Registered verdict: SUPPORTED.** Gates G0–G2 passed; Core C1–C4 confirmed; Secondary/Diagnostic: 6 confirmed, 2 refuted (S6, D1). Arm M, x = 0, held-out stage-1 threshold, means over seeds 250–299 (calibration 300–349); R = reference geometry, V = simplified VELO geometry, same seeds:

| Geometry | Budget | cost (UL_2s/UL_full − 1) | f_fit | retention |
|---|---|---|---|---|
| R | 2% | -0.001% | 0.340 | 98.02% |
| R | 3% | +0.002% | 0.109 | 97.00% |
| R | 3.5% | +0.159% | 0.061 | 96.49% |
| V | 2% | +0.406% | 0.872 | 98.01% |
| V | 3% | +0.455% | 0.829 | 97.03% |
| V | 3.5% | +0.453% | 0.807 | 96.52% |

- **Cost carries over, benefit does not:** in V the 3% budget costs +0.455% with 97.03% retention, but stage 1 avoids the full fit for only 17.1% of conversion candidates (89.1% in R). C4 (2% budget < 0.5%) passed by 0.09 pp.
- **S6 refuted:** in V the position-only score used as the final tag gives a mean UL proxy 1.4% lower than the full tag (UL_pos/UL_full = 0.986; R: 1.034). The proxy max(3, 2√B)/S equals 3/S when B ≤ 2.25 in a seed; at x = 0 this holds for the position-only scan on all seeds and for the full tag on 48 of 50, so the x = 0 difference mainly reflects signal efficiency, while at x = 400 background also contributes: the position-only UL proxy was 14.0% higher than the full tag's, and with the background term held fixed and only the signal-efficiency difference taken into account it would be 5.2% higher. The ordering depends on the arm and changes several times across the overlay (x = 100: 1.008; x = 400: 1.140).
- **D1 refuted:** the 3% held-out cost in V rises with the toy overlay to +1.226% at x = 400 (R stays below 0.05%).

**Economic perspective (post hoc, constant-cost model, PDF §8.2):** the two-stage method saves computation only if c_pos/c_fit < 1 − f_fit, with c_pos the additional stage-1 cost beyond computation the full tag also needs; this break-even ratio is 0.891 in R but 0.171 in V, so with the current stage-1 score even a free stage 1 would cut the full-fit cost by at most 17% in the VELO geometry. A larger saving would need the position-only tag (the full fit used for the tag could possibly be omitted; total time saving to be measured; −1.4% UL proxy at x = 0 in arm M, but +14% at x = 400 and +22% in arm T) or a new stage-1 score with cheap kinematics; any net gain must be verified with measured processing time.

Possible implications and future directions (post hoc, not registered results) are in the PDF, Sections 8–9. Recommended v4.1 design: compare the position-only tag, the full tag and the two-stage method at fixed VELO layout across the overlay; vary the longitudinal fit term (as in v4.0 / removed / band distance d_z capped at 6.25 mm) as the single mechanism factor; use 100 new evaluation seeds with independent calibration seeds; report retention, conversion rejection, selected S and B separately, the UL proxy, f_fit and measured processing time per candidate. A VELO-like vertex resolution follows separately (v4.2).

## Execution

The registered runner (`run_v40_prereg.py`, MD5 `ce0ad3efd67139daa8af785354ce93dd`, identical to the published pre-registration archive) was started once, at 2026-12-12 03:55:35 UTC, after the pre-registration record was seen published, and completed in 2196 s. Before the run every code and data file of the published ZIP was compared byte by byte with the run directory (no difference). No new simulation was run for this post-registration; a check run from a fresh copy was not performed.

## Files

| File | Content |
|---|---|
| `ALP-ttbar_Toy-MC_v4.0_Post-Registration_..._Results_2026-12-12.pdf` | Post-registration document |
| `v40_prereg_results.json`, `v40_prereg_per_seed.csv`, `v40_prereg_prediction_scorecard.csv` | Registered outputs |
| `registered_run.log`, `registered_run_start_utc.txt` | Run log and start time |
| `generate_v40_postreg.py` | PDF generator (reads the registered outputs only) |
| `run_v40_prereg.py`, `velo_geom_v40.py`, `analytic_expectations_v40.py`, `.json` | Registered runner, geometry module, pre-run analytic expectation (unchanged) |
| `run_v37_prereg.py`, `v37_prereg_per_seed.csv`, `run_v36_prereg.py`, `v36_prereg_per_seed.csv`, `run_v35_prereg.py`, `v35_prereg_per_seed.csv`, `run_v34_prereg.py`, `run_v33_prereg.py`, `fitterm_v33.py`, `run_v32_prereg.py`, `pileup_v32.py`, `v34_prereg_per_seed.csv`, `v32_prereg_per_seed.csv` | Unchanged earlier modules and reference data |
| `frozen/` | `endcap_sim.py`, `mtag_v24.py`, `mtag_v22.py` (unchanged since v3.0) |

## Reproduce

```
pip install numpy scipy matplotlib reportlab
python run_v40_prereg.py          # registered run (G0 on seeds 150–199, then R and V on seeds 250–299)
python generate_v40_postreg.py
```

## MD5

```
cf01e6a94452ef18f29e5b933b521d1a  v40_prereg_results.json
f83809a9e18ec1402ba38771b3cbf2e8  v40_prereg_per_seed.csv
a82e9e6324f40ddbd9c97951dfd3433d  v40_prereg_prediction_scorecard.csv
ce0ad3efd67139daa8af785354ce93dd  run_v40_prereg.py
7648416a837f1e8488e5878c30840160  velo_geom_v40.py
14e4c89c0f2462ee1c916f0f1a5d2f15  run_v37_prereg.py
8ea9aca085146275d1033adb7ab83bb9  v37_prereg_per_seed.csv
7daa81b2723a1c13df68ee69b428c2d0  frozen/endcap_sim.py
39451a2189d71ec4a9d5990eacb54c6e  frozen/mtag_v24.py
a687701efe4476a999e27b32341c8c39  frozen/mtag_v22.py
```

PDF SHA-256: `27c245afa0f37e9d311b88597e9841826745203de33752bb11f9024638b96ee3`

## License

Text and figures: CC BY 4.0. Code: MIT.
