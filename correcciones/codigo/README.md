# Code of the revision (programmer agent)

All scripts import the original modules of the repository root (`model.py`, `pde.py`, `sens.py`),
which are not modified. Run from any folder with `python3 <script>`; outputs (`out_*.txt`,
`out_*.json`) are written to this folder. No script uses random numbers except
`verif_char.py` and `verif_counts_sec6.py` (Monte Carlo of Section 6.2, `numpy.random.default_rng`
with fixed seeds 0, 1, 2, which reproduce the ranges quoted in the manuscript), so all results are reproducible.

| Script | What it does | Numbers of the revised manuscript |
|---|---|---|
| `count_controlled.py` | Root count of the characteristic equation with explicit error control (tail bound `eq:tailbound`, Lipschitz bound `eq:lipbound`, sampling criterion `eq:sampling`, count `eq:count` of the Appendix); samples on the imaginary axis. Library module. | Method of Section 5.1 (referee 2, Major 2) |
| `thresholds_controlled.py` | Recomputes with `count_controlled.py` all thresholds of Figures 1 and 3 and those quoted in Sections 5.2 and 6, checks the sampling criterion at the bisection end points and the sign pattern of the count on a grid of 40 values of R0; compares with `thresholds.json`, `thr_vs_mus.json` of the root folder. | Section 5.1-5.2 (all R0^c, rho_min, Im range 14.58-15.80) |
| `verif_counts_sec6.py` | Re-checks with `count_controlled.py` the stability statements of Figures 5, 6, 8 and of the Monte Carlo samples (Section 6.2); ranges of Omega, L, eta. | Ranges quoted in Section 5.1; stability claims of Section 6 |
| `timing_vs_weight.py` | Senior-stage duration versus weighted senior contribution: R0^c and period of the critical pair for a_dag in {0.75, 0.9, 1.2, 1.5} with rho = 20 and with rho = 20*0.3/(a_dag-a2). | New table `tab:timing` (Table 2 of the revised version) and paragraph "Interpretation" of Section 5.2 (referee 2, Major 3) |
| `hopf_refinement.py` | Grid refinement (N = 900, 1800, 3600) of the limit-cycle amplitudes for R0 in {5.05, 5.1, 5.25, 5.5}; square-root fits. | Section 5.3 (amplitudes, 1.82, R0c_N = 4.964/4.976/4.983, c = 1.92/1.88/1.86) and caption of Figure 4 (referee 2, Major 3) |
| `verif_char.py` | Verification of the numbers of Sections 5-6 of the submitted version with the original procedure (`count_rhp`). | Check only |
| `verif_pde.py` | Verification of the PDE table `tab:pde` (Table 3 of the revised version), of the convergence to the equilibrium, of the limit cycle at R0 = 5.5 and of the decay at R0 = 4.8. | `tab:pde`; B/B* in [0.47, 1.78] (Section 5.3) |

Running times (4 cores): `thresholds_controlled.py` ~10 min, `verif_counts_sec6.py` ~10 min,
`hopf_refinement.py` ~5 min, `verif_char.py` ~10 min, the others < 2 min.
No figure was regenerated (the recomputed thresholds differ from those plotted by less than 1e-3, relative).
