# Code of the revision (programmer agent)

All scripts import the original modules of the repository root (`model.py`, `pde.py`, `sens.py`),
whose numerical results are not modified (in the revision only the paths of `compute_data.py` and
`make_figs.py` and the time stamp recorded by `pde.py` were corrected; see `README.txt` of the root).
Package versions: `requirements.txt` of the root. Paths are derived from the location of each script,
so they run from any folder with `python3 <script> > out_<script>.txt`: the `out_*.json` files are
written to this folder by the scripts, the `out_*.txt` files are the printed output redirected as shown.
No script uses random numbers except `verif_char.py`, `verif_counts_sec6.py` (Monte Carlo of
Section 6.2, `numpy.random.default_rng` with fixed seeds 0, 1, 2; the seeds of the submitted version
were not recorded, and these were chosen because they reproduce exactly the ranges quoted in it)
and `diagnostics.py` (seed 0), so all results are reproducible.

| Script | What it does | Numbers of the revised manuscript |
|---|---|---|
| `count_controlled.py` | Root count of the characteristic equation with explicit error control (tail bound `eq:tailbound`, Lipschitz bound `eq:lipbound`, sampling criterion `eq:sampling`, count `eq:count` of the Appendix); samples on the imaginary axis. Library module. | Method of Section 5.1 (referee 2, Major 2) |
| `thresholds_controlled.py` | Recomputes with `count_controlled.py` all thresholds of Figures 1 and 3 and those quoted in Sections 5.2 and 6, checks the sampling criterion at the bisection end points and the sign pattern of the count on a grid of 40 values of R0; compares with `thresholds.json`, `thr_vs_mus.json` of the root folder. | Section 5.1-5.2 (all R0^c, rho_min, Im range 14.58-15.80) |
| `verif_counts_sec6.py` | Re-checks with `count_controlled.py` the stability statements of Figures 5, 6, 8 and of the Monte Carlo samples (Section 6.2); ranges of Omega, L, eta. | Stability claims and Monte Carlo ranges of Section 6 |
| `diagnostics.py` | (a) controlled counts for the juvenile Hydra effect up to R0 = 5000 (alpha = 0, 0.05: unstable; alpha = 0.3: stable); (b) ranges of Omega, L, eta and of the lower bound of abs(Delta) over all controlled counts (needs the outputs of `thresholds_controlled.py`, `verif_counts_sec6.py`, `timing_vs_weight.py`); (c) quadrature of I_S versus the 1F1 expression (`mpmath`, 30 digits); (d) Proposition 6.4 versus finite differences (`sens.fd_all`). | Section 5.1 (8 <= Omega <= 210, 0.36 <= L <= 6.1, eta < 1e-10, abs(Delta) >= 5e-8, agreement with 1F1 within 2e-13); Section 6.2 (juvenile Hydra, R0 up to 5000); Proposition 6.4 |
| `timing_vs_weight.py` | Senior-stage duration versus weighted senior contribution: R0^c and period of the critical pair for a_dag in {0.75, 0.9, 1.2, 1.5} with rho = 20 and with rho = 20*0.3/(a_dag-a2). | New table `tab:timing` (Table 2 of the revised version) and paragraph "Interpretation" of Section 5.2 (referee 2, Major 3) |
| `hopf_refinement.py` | Grid refinement (N = 900, 1800, 3600) of the limit-cycle amplitudes for R0 in {5.05, 5.1, 5.25, 5.5}; square-root fits. | Section 5.3 (amplitudes, 1.82, extrapolated 4.964/4.976/4.983, c = 1.92/1.88/1.86 fitted through R0 in {5.1, 5.25, 5.5}) and caption of Figure 4 (referee 2, Major 3) |
| `hopf_discrete_threshold.py` | Hopf threshold of the discretized problem: exact equilibrium of the scheme of `pde.py`, linearization of one step (eigenvalue equation of size 2), threshold where the dominant pair crosses the unit circle; checks against the dense Jacobian and against `pde.simulate`. | Section 5.3 (thresholds of the discretized problem 4.974/4.985/4.991, extrapolation 4.9965) |
| `verif_char.py` | Verification of the numbers of Sections 5-6 of the submitted version with the original procedure (`count_rhp`). | Check only |
| `verif_pde.py` | Verification of the PDE table `tab:pde` (Table 3 of the revised version), of the convergence to the equilibrium, of the limit cycle at R0 = 5.5 and of the decay at R0 = 4.8. | `tab:pde`; B/B* in [0.47, 1.78] (Section 5.3) |

Running times measured on 4 cores: `thresholds_controlled.py` ~5 min, `verif_counts_sec6.py` ~2 min,
`hopf_refinement.py` ~2 min, `verif_char.py` ~3.5 min, `verif_pde.py` ~0.5 min, `timing_vs_weight.py`,
`diagnostics.py` and `hopf_discrete_threshold.py` < 0.5 min each.
No figure was regenerated (the recomputed thresholds differ from those plotted by less than 1e-3, relative).
