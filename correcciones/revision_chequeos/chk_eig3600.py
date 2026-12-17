import sys; sys.path.insert(0, '.')
from chk_pde_eig import leading
for R0 in [4.988, 4.993]:
    l = leading(R0, 3600)[0][0]
    print('N=3600 R0=%.3f  Re lambda_N=%.6f Im=%.4f' % (R0, l.real, abs(l.imag)), flush=True)
