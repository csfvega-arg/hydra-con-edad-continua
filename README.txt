Python code that reproduces every number, table and figure of the submitted manuscript.
The additional computations of the revision (controlled root count, recomputed thresholds,
grid refinement, Table 2 of the revised version, diagnostics, 1F1 check with mpmath and
finite-difference check of the sensitivities) are in correcciones/codigo/ (see its README.md).
Requirements: see requirements.txt (Python 3, numpy, scipy, matplotlib; mpmath only for the
1F1 check in correcciones/codigo/diagnostics.py).

  model.py         equilibrium, characteristic function Delta(lambda), root counting (argument principle)
  pde.py           direct simulation of the PDE by the method of characteristics
  sens.py          sensitivities of P* (Proposition 6.4) and finite differences (fd_all, used by
                   correcciones/codigo/diagnostics.py)
  compute_data.py  computes the data sets *.json of this folder (can be run from any folder):
                   python3 compute_data.py thresholds | mus | leading | pde_series | pde_amp | hydra_map
  make_figs.py     draws figures/*.pdf (created inside this folder) from the *.json data sets:
                   python3 make_figs.py
                   (the figures used in the manuscript are the fig*.pdf of this folder, copied
                   unchanged to correcciones/figures/)
