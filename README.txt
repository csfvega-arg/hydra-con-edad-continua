Python code that reproduces every number, table and figure of the manuscript.
Requirements: Python 3, numpy, scipy, matplotlib (mpmath only for the 1F1 check).

  model.py         equilibrium, characteristic function Delta(lambda), root counting (argument principle)
  pde.py           direct simulation of the PDE by the method of characteristics
  sens.py          sensitivities of P* (Proposition 6.4) and finite-difference checks
  compute_data.py  computes the data sets in figdata/ (run from this folder:
                   python3 compute_data.py thresholds | mus | leading | pde_series | pde_amp | hydra_map)
  make_figs.py     draws figures/*.pdf from figdata/ (python3 make_figs.py)
