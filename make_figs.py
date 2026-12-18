"""Draw every figure of the revised manuscript (vector PDF, grayscale-friendly)."""
import json, os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.optimize import brentq
from model import Model
from sens import Pstar, R0_of, prop7
from matplotlib.ticker import NullFormatter

HERE = os.path.dirname(os.path.abspath(__file__))
D = HERE                                   # data sets (*.json) written by compute_data.py
OUT = os.path.join(HERE, 'figures')        # figures/*.pdf, inside the repository
os.makedirs(OUT, exist_ok=True)

plt.rcParams.update({
    'font.family': 'STIXGeneral', 'mathtext.fontset': 'stix',
    'font.size': 9.5, 'axes.labelsize': 10, 'axes.titlesize': 10,
    'legend.fontsize': 8.5, 'xtick.labelsize': 8.5, 'ytick.labelsize': 8.5,
    'axes.linewidth': 0.6, 'lines.linewidth': 1.3,
    'xtick.major.width': 0.6, 'ytick.major.width': 0.6,
    'xtick.direction': 'in', 'ytick.direction': 'in',
    'legend.frameon': False, 'savefig.bbox': 'tight', 'savefig.pad_inches': 0.02,
    'pdf.fonttype': 42,
})
K = 'black'; G1 = '0.35'; G2 = '0.6'
STY = dict(J=dict(color=G1, ls='--'), A=dict(color=G1, ls='-.'),
           S=dict(color=G2, ls=':', lw=1.6), P=dict(color=K, ls='-', lw=1.7))
LAB = dict(J=r'$J^*$', A=r'$A^*$', S=r'$S^*$', P=r'$P^*$')


def save(fig, name):
    fig.savefig(f'{OUT}/{name}.pdf')
    plt.close(fig)


# ---------------------------------------------------------------- Fig: thresholds
def fig_thresholds():
    d = json.load(open(f'{D}/thresholds.json'))
    fig, ax = plt.subplots(figsize=(4.6, 3.1))
    for al, mk, ls in [('1', 'o', '-'), ('3', 's', '--'), ('5', '^', '-.')]:
        rows = np.array([[r[0], r[1]] for r in d[al]['rows']])
        ax.plot(rows[:, 0], rows[:, 1], ls=ls, color=K, marker=mk, ms=3.2, mfc='white', mew=0.8,
                label=rf'$\alpha={al}$')
    ax.set_yscale('log')
    ax.set_xlim(0, 82); ax.set_ylim(2.5, 62)
    ax.set_yticks([3, 5, 10, 20, 40, 60]); ax.set_yticklabels(['3', '5', '10', '20', '40', '60'])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r'$\rho$ (senior weight)'); ax.set_ylabel(r'$R_0^{c}$')
    ax.text(52, 30, 'unstable', fontsize=9, style='italic')
    ax.text(8, 3.0, 'asymptotically stable', fontsize=9, style='italic')
    ax.legend(loc='upper right', title=r'$\beta=1,\ \mu_s=4.1$', title_fontsize=8.5)
    save(fig, 'fig1_thresholds')


# ---------------------------------------------------------------- Fig: leading root
def fig_leading():
    L = np.array(json.load(open(f'{D}/leading.json')))
    Rc = json.load(open(f'{D}/pde_amp.json'))['Rc']
    fig, axs = plt.subplots(1, 2, figsize=(6.6, 2.5))
    ax = axs[0]
    ax.plot(L[:, 0], L[:, 1], color=K)
    ax.axhline(0, color=G2, lw=0.6)
    ax.axvline(Rc, color=G1, lw=0.7, ls=':')
    ax.text(Rc + 0.15, -0.95, rf'$R_0^c\approx{Rc:.2f}$', fontsize=8.5)
    ax.set_xlabel(r'$R_0$'); ax.set_ylabel(r'$\mathrm{Re}\,\lambda_1$'); ax.set_title('(a) real part', loc='left')
    ax = axs[1]
    ax.plot(L[:, 0], L[:, 2], color=K)
    ax.axvline(Rc, color=G1, lw=0.7, ls=':')
    ax.set_xlabel(r'$R_0$'); ax.set_ylabel(r'$\mathrm{Im}\,\lambda_1$'); ax.set_title('(b) imaginary part', loc='left')
    ax.set_ylim(-0.5, 16.5)
    fig.tight_layout(w_pad=2.0)
    save(fig, 'fig2_leading_root')


# ---------------------------------------------------------------- Fig: Rc vs mu_s
def fig_mus():
    m = json.load(open(f'{D}/thr_vs_mus.json'))
    fig, ax = plt.subplots(figsize=(4.6, 3.1))
    for rho, mk, ls in [('10', 'o', '-'), ('20', 's', '--'), ('40', '^', '-.')]:
        rows = np.array([[a, b] for a, b in m[rho] if b is not None])
        ax.plot(rows[:, 0], rows[:, 1], color=K, ls=ls, marker=mk, ms=3, mfc='white', mew=0.8,
                label=rf'$\rho={rho}$')
    ax.axvline(4.1, color=G2, lw=0.7, ls=':')
    ax.text(4.2, 40, r'$\mu_s=4.1$' + '\n(Table 1)', fontsize=8)
    ax.set_yscale('log'); ax.set_ylim(3, 62); ax.set_xlim(0, 12.3)
    ax.set_yticks([3, 5, 10, 20, 40, 60]); ax.set_yticklabels(['3', '5', '10', '20', '40', '60'])
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.set_xlabel(r'$\mu_s$'); ax.set_ylabel(r'$R_0^{c}$')
    ax.legend(loc='upper left', title=r'$\alpha=\beta=1$', title_fontsize=8.5)
    save(fig, 'fig3_threshold_mus')


# ---------------------------------------------------------------- Fig: PDE validation
def envelope(t, y):
    i = np.arange(1, len(y) - 1)
    pk = i[(y[i] > y[i - 1]) & (y[i] >= y[i + 1])]
    tr = i[(y[i] < y[i - 1]) & (y[i] <= y[i + 1])]
    ts, am = [], []
    for k in pk:
        j = tr[tr > k]
        if len(j) == 0:
            break
        ts.append(0.5 * (t[k] + t[j[0]])); am.append(y[k] - y[j[0]])
    return np.array(ts), np.array(am)


def fig_pde():
    s = json.load(open(f'{D}/pde_series.json'))
    amp = json.load(open(f'{D}/pde_amp.json'))
    Rc = amp['Rc']
    fig, axs = plt.subplots(1, 3, figsize=(6.8, 2.35), gridspec_kw=dict(width_ratios=[1.15, 1, 1]))
    ax = axs[0]
    for R0, ls in [('4.5', '-'), ('5.5', '--')]:
        t = np.array(s[R0]['t']); B = np.array(s[R0]['B'])
        ts, am = envelope(t, B)
        sel = ts > 1.5
        ax.semilogy(ts[sel], am[sel], color=K, ls=ls, lw=1.1, label=rf'$R_0={R0}$')
        lam = Model(float(R0), 1, 1, 20).leading_root()[0].real
        t0 = 10.0; a0 = np.interp(t0, ts, am)
        tt = np.linspace(3, 40 if R0 == '4.5' else 75, 50)
        ax.semilogy(tt, a0 * np.exp(lam * (tt - t0)), color=G2, lw=3.2, alpha=0.55, zorder=0,
                    label=r'$e^{(\mathrm{Re}\,\lambda_1) t}$' if R0 == '5.5' else None)
    ax.set_xlim(0, 120); ax.set_xlabel(r'$t$'); ax.set_ylabel(r'amplitude of $B(t)/B^*$')
    ax.set_title('(a) envelope', loc='left')
    ax.legend(loc='lower right', handlelength=2.2)
    ax = axs[1]
    t = np.array(s['5.5']['t']); B = np.array(s['5.5']['B'])
    w = (t >= 116) & (t <= 118.2)
    ax.plot(t[w], B[w], color=K, lw=1.0)
    ax.axhline(1, color=G2, lw=0.6, ls=':')
    ax.set_xlabel(r'$t$'); ax.set_ylabel(r'$B(t)/B^*$'); ax.set_title(r'(b) limit cycle, $R_0=5.5$', loc='left')
    ax = axs[2]
    rows = np.array(amp['rows'])
    x = rows[:, 0] - Rc
    cc = np.sum(rows[:3, 1] * np.sqrt(x[:3])) / np.sum(x[:3]); c = np.array([cc, 0.0])
    xx = np.linspace(0, x.max(), 100)
    ax.plot(rows[:, 0], rows[:, 1], 'o', color=K, ms=3.5, mfc='white', mew=0.9, label='PDE')
    ax.plot(Rc + xx, np.polyval(c, np.sqrt(xx)), color=G1, ls='--', lw=1.0, label=r'$\propto\sqrt{R_0-R_0^c}$')
    ax.axvline(Rc, color=G2, lw=0.7, ls=':')
    ax.set_xlabel(r'$R_0$'); ax.set_ylabel('peak-to-trough / $B^*$'); ax.set_title('(c) cycle amplitude', loc='left')
    ax.set_xlim(4.9, 7.1); ax.set_ylim(0, 2.6)
    ax.legend(loc='lower right')
    fig.tight_layout(w_pad=1.2)
    save(fig, 'fig4_pde_validation')
    return c


# ---------------------------------------------------------------- equilibria helpers
def eq_curve(al, be, rho, R0, var, xs, b=None):
    out = {k: [] for k in 'JASP'}
    for x in xs:
        if var == 'ms':
            M = Model(R0, al, be, rho, ms=x, nGL=16)
        else:
            mj = x if var == 'mj' else 0.3
            ma = x if var == 'ma' else 0.7
            r = R0_of(mj, ma, b)
            if r <= 1:
                for k in out: out[k].append(0.0)
                continue
            M = Model(r, al, be, rho, mj=mj, ma=ma, nGL=16)
        out['J'].append(M.J); out['A'].append(M.A); out['S'].append(M.S); out['P'].append(M.P)
    return {k: np.array(v) for k, v in out.items()}


def plot_eq(ax, xs, c, xlabel, title, base=None, legend=False):
    for k in 'PJAS':
        ax.plot(xs, c[k], label=LAB[k], **STY[k])
    if base is not None:
        ax.axvline(base, color=G2, lw=0.6, ls=':')
    ax.set_xlabel(xlabel); ax.set_title(title, loc='left', fontsize=9.5)
    ax.set_ylim(bottom=0)
    if legend:
        ax.legend(ncol=4, loc='upper center', bbox_to_anchor=(0.5, 1.02), columnspacing=1.0, handlelength=2.2)


def fig_mus_equilibria():
    xs = np.linspace(0.5, 12, 200)
    M = Model(1.3, 1, 1, 1); th = M.Jt / (M.Jt + M.At)
    cases = [(1, 2, 3, '(a)'), (2, 3, 1, '(b)'), (1, 5, 2, '(c)'), (1, 5, 4, '(d)')]
    fig, axs = plt.subplots(2, 2, figsize=(6.6, 4.7))
    for ax, (al, be, rho, tag) in zip(axs.ravel(), cases):
        c = eq_curve(al, be, rho, 1.3, 'ms', xs)
        rc = th * al + (1 - th) * be
        eff = 'Hydra' if rho > rc else 'anti-Hydra'
        plot_eq(ax, xs, c, r'$\mu_s$', rf'{tag} $\alpha={al},\ \beta={be},\ \rho={rho}$')
        ax.text(0.97, 0.11, rf'$\rho_c={rc:.2f}$, ' + eff, transform=ax.transAxes, ha='right', va='bottom', fontsize=8.5)
        ax.set_ylabel('equilibrium density')
        ax.set_ylim(0, c['P'].max() * 1.15)
    h, l = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, l, ncol=4, loc='upper center', bbox_to_anchor=(0.5, 1.0), columnspacing=1.6, handlelength=2.6)
    fig.tight_layout(h_pad=1.2, w_pad=1.5, rect=[0, 0, 1, 0.94])
    save(fig, 'fig5_equilibria_mus')


def fig_three_mortalities(al, be, rho, R0, name, xmaxs=None):
    M0 = Model(R0, al, be, rho); b = R0 * M0.bA
    mjmax = 0.3 + np.log(R0) / 0.3
    mamax = brentq(lambda x: R0_of(0.3, x, b) - 1, 0.71, 60)
    fig, axs = plt.subplots(1, 3, figsize=(6.8, 2.7), sharey=False)
    xs = np.linspace(0.5, 12, 200)
    plot_eq(axs[0], xs, eq_curve(al, be, rho, R0, 'ms', xs), r'$\mu_s$ (seniors)', '(a) senior mortality', base=4.1)
    xs = np.linspace(0, mjmax, 200)
    plot_eq(axs[1], xs, eq_curve(al, be, rho, R0, 'mj', xs, b), r'$\mu_j$ (juveniles)', '(b) juvenile mortality', base=0.3)
    xs = np.linspace(0.005, mamax, 200)
    plot_eq(axs[2], xs, eq_curve(al, be, rho, R0, 'ma', xs, b), r'$\mu_a$ (adults)', '(c) adult mortality', base=0.7)
    axs[0].set_ylabel('equilibrium density')
    ymax = max(a.get_ylim()[1] for a in axs)
    for a in axs:
        a.set_ylim(0, ymax * 1.12)
    h, l = axs[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=4, loc='upper center', bbox_to_anchor=(0.5, 1.0), columnspacing=1.6, handlelength=2.6)
    fig.tight_layout(w_pad=1.0, rect=[0, 0, 1, 0.88])
    save(fig, name)


def fig_hydra_map():
    on = json.load(open(f'{D}/hydra_onset.json'))
    extra = []
    for rho in np.linspace(3.7, 4.58, 14):
        g = lambda lR: prop7(1, 1, rho, np.exp(lR))[2]
        xs_ = np.linspace(np.log(1.001), np.log(20000), 900); v = np.array([g(x) for x in xs_])
        i = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
        if len(i):
            extra.append([rho, float(np.exp(brentq(g, xs_[i[0]], xs_[i[0] + 1])))])
    on = np.array(sorted(extra + on))
    print('onset extension', extra)
    th = json.load(open(f'{D}/thresholds.json'))['1']
    rc = np.array([[r[0], r[1]] for r in th['rows']])
    fig, ax = plt.subplots(figsize=(4.8, 3.4))
    ax.set_xscale('log'); ax.set_yscale('log')
    ax.set_xlim(0.3, 82); ax.set_ylim(1, 62)
    # unstable region: above Rc curve
    xr = rc[:, 0]; yr = rc[:, 1]
    ax.fill_between(np.concatenate([[xr[0]], xr]), np.concatenate([[62], yr]), 62, color='0.82', lw=0)
    # stable band with Hydra in both mu_s and mu_a: between onset curve and Rc (or 62)
    xo = on[:, 0]; yo = on[:, 1]
    top = np.interp(xo, xr, yr, left=62)
    top = np.where(xo < xr[0], 62, top)
    ax.fill_between(xo, yo, top, where=top > yo, color='0.93', lw=0)
    ax.plot(xo, yo, color=K, ls='--', lw=1.1)
    ax.plot(xr, yr, color=K, marker='o', ms=2.8, mfc='white', mew=0.8, lw=1.1)
    ax.axvline(1.0, color=K, ls='-.', lw=1.0)
    ax.set_xlabel(r'$\rho$ (senior weight), $\alpha=\beta=1$'); ax.set_ylabel(r'$R_0$')
    ax.set_xticks([0.3, 1, 3, 10, 30, 80]); ax.set_xticklabels(['0.3', '1', '3', '10', '30', '80'])
    ax.set_yticks([1, 2, 5, 10, 20, 50]); ax.set_yticklabels(['1', '2', '5', '10', '20', '50'])
    ax.yaxis.set_minor_formatter(NullFormatter()); ax.xaxis.set_minor_formatter(NullFormatter())
    fs = 8
    ax.text(0.33, 3.0, 'anti-Hydra\nin $\\mu_s$;\nno Hydra', fontsize=fs)
    ax.text(1.12, 1.15, r'$\rho_c=1$', fontsize=fs)
    ax.text(1.6, 1.6, r'Hydra in $\mu_s$ only', fontsize=fs)
    ax.text(30, 30, 'unstable', fontsize=fs, style='italic')
    ax.annotate(r'Hydra in $\mu_s$ and $\mu_a$' + '\n(stable)', xy=(13, 7.0), xytext=(1.25, 13.5),
                fontsize=fs, arrowprops=dict(arrowstyle='->', lw=0.6))
    ax.annotate(r'onset of Hydra in $\mu_a$', xy=(30, 2.55), xytext=(9, 1.45), fontsize=fs,
                arrowprops=dict(arrowstyle='->', lw=0.6))
    ax.annotate(r'$R_0^c(\rho)$', xy=(20, 5.0), xytext=(40, 8.5), fontsize=fs,
                arrowprops=dict(arrowstyle='->', lw=0.6))
    save(fig, 'fig7_hydra_map')


if __name__ == '__main__':
    fig_thresholds(); fig_leading(); fig_mus()
    c = fig_pde(); print('sqrt fit coeffs', c)
    fig_mus_equilibria()
    fig_three_mortalities(1, 2, 3, 1.3, 'fig6_mortalities_R13')
    fig_hydra_map()
    fig_three_mortalities(1, 1, 20, 4.0, 'fig8_mortalities_R4')
    print('done')
