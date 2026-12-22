"""Static figures for the simulation report."""
import numpy as np, sys, os, json, glob
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.font_manager import FontProperties
sys.path.insert(0, '/home/user/work/post')
from snap import read
from analysis import cyl, profiles, surface

from matplotlib import font_manager as fm
for _f in ('Regular','Bold','Medium'):
    fm.fontManager.addfont(f'/home/user/work/fonts/shs/SubsetOTF/CN/SourceHanSansCN-{_f}.otf')
plt.rcParams['font.family'] = 'sans-serif'
plt.rcParams['font.sans-serif'] = ['Source Han Sans CN']
plt.rcParams['axes.unicode_minus'] = False
FP = FontProperties(fname='/home/user/work/fonts/shs/SubsetOTF/CN/SourceHanSansCN-Regular.otf')
FPB = FontProperties(fname='/home/user/work/fonts/shs/SubsetOTF/CN/SourceHanSansCN-Bold.otf')
plt.rcParams['axes.unicode_minus'] = False
OUT = '/home/user/work/rep'
os.makedirs(OUT, exist_ok=True)

def geom_fig():
    M = np.load('/home/user/work/geo/mesh.npz')
    fig = plt.figure(figsize=(9.4, 3.2))
    ax = fig.add_subplot(1, 3, 1)
    F = M['Fluid_domain'].mean(1); A = M['Air_domain'].mean(1)
    T = np.vstack([F, A])
    r = np.hypot(T[:, 0], T[:, 2]); yy = T[:, 1]
    yb = np.arange(0.5, 113, 0.5)
    rw = np.array([r[(np.abs(yy-y) < 0.6)].max() if (np.abs(yy-y) < 0.6).any() else np.nan for y in yb])
    rb = np.array([r[(np.abs(yy-y) < 0.6)].min() if (np.abs(yy-y) < 0.6).any() else np.nan for y in yb])
    ax.plot(rw, yb, 'k-', lw=1.0, label='杯壁')
    ax.plot(rw, yb, 'k-', lw=0.4)
    ax.axhline(85.5, color='tab:blue', ls='--', lw=1.0, label='初始水位')
    ax.fill_betweenx(yb, rb, rw, color='tab:blue', alpha=0.08)
    ax.set_xlabel('r (mm)'); ax.set_ylabel('y (mm)'); ax.set_xlim(0, 90); ax.set_ylim(0, 118)
    ax.legend(fontsize=6.5, loc='upper left'); ax.grid(alpha=.25)
    ax.set_title('(a) 杯腔子午剖面与水位', fontproperties=FP)
    ax = fig.add_subplot(1, 3, 2)
    for nm, mk in (('knife1', 'o'), ('knife2', 's')):
        T = M[nm].mean(1); r = np.hypot(T[:, 0], T[:, 2]); th = np.degrees(np.arctan2(T[:, 2], T[:, 0])) % 360
        sc = ax.scatter(th, r, c=T[:, 1], s=0.6, cmap='viridis', marker=mk)
    ax.set_xlabel('周向角 φ (°)'); ax.set_ylabel('r (mm)'); ax.set_title('(b) 刀片展开图（颜色=高度 y）', fontproperties=FP)
    plt.colorbar(sc, ax=ax, fraction=0.046, pad=0.02).set_label('y (mm)')
    ax = fig.add_subplot(1, 3, 3)
    F = M['Fluid_domain'].mean(1); r = np.hypot(F[:, 0], F[:, 2]); th = np.degrees(np.arctan2(F[:, 2], F[:, 0])) % 360
    sel = (F[:, 1] > 18) & (F[:, 1] < 24)
    ax.plot(th[sel], r[sel], '.', ms=0.8, color='tab:blue')
    ax.set_xlabel('周向角 φ (°)'); ax.set_ylabel('r (mm)'); ax.set_title('(c) y=20 mm 杯壁：4 条竖筋', fontproperties=FP)
    plt.tight_layout(); plt.savefig(f'{OUT}/fig_geom.png', dpi=200); plt.close()

def flow_fig(snap, tq, name='fig_flow'):
    d = read(snap); c = cyl(d)
    fig = plt.figure(figsize=(9.2, 6.4))
    # (a) horizontal slice at blade
    ax = fig.add_subplot(2, 2, 1)
    j = np.argmin(abs(d['y']-12.0))
    u = c['u'][:, j, :]; wet = (d['fl'][:, j, :] == 3) | (d['fl'][:, j, :] == 2)
    im = np.where(wet, u, np.nan)
    m = ax.pcolormesh(d['x'], d['z'], im, shading='nearest', cmap='turbo', vmin=0, vmax=10)
    ax.add_patch(plt.Circle((0, 0), 79, fill=False, color='0.2', lw=0.7))
    ax.set_aspect('equal'); ax.set_xlabel('x (mm)'); ax.set_ylabel('z (mm)')
    ax.set_title('(a) y=12 mm 水平截面 |u| (m/s)', fontproperties=FP)
    plt.colorbar(m, ax=ax, fraction=0.046, pad=0.02)
    # (b) vertical slice
    ax = fig.add_subplot(2, 2, 2)
    k = np.argmin(abs(d['z']))
    uv = c['u'][k, :, :]; wetv = (d['fl'][k] == 3) | (d['fl'][k] == 2)
    m = ax.pcolormesh(d['x'], d['y'], np.where(wetv, uv, np.nan), shading='nearest', cmap='turbo', vmin=0, vmax=10)
    ax.contour(d['x'], d['y'], wetv.astype(float), levels=[0.5], colors='k', linewidths=0.8)
    ax.set_aspect('equal'); ax.set_xlabel('x (mm)'); ax.set_ylabel('y (mm)')
    ax.set_title('(b) z=0 竖直截面 |u| (m/s)', fontproperties=FP)
    plt.colorbar(m, ax=ax, fraction=0.046, pad=0.02)
    # (c) meridional mean velocity vectors
    ax = fig.add_subplot(2, 2, 3)
    rc, yc, pr = profiles(c)
    R, Y = np.meshgrid(rc, yc)
    q = ax.quiver(R[::2, ::2], Y[::2, ::2], pr['ur'][::2, ::2], pr['uy'][::2, ::2],
                  np.hypot(pr['ur'], pr['uy'])[::2, ::2], cmap='viridis', scale=60, width=0.004)
    ax.set_xlabel('r (mm)'); ax.set_ylabel('y (mm)'); ax.set_title('(c) 周向平均流 (u_r, u_y)', fontproperties=FP)
    plt.colorbar(q, ax=ax, fraction=0.046, pad=0.02)
    # (d) swirl and its fluctuation
    ax = fig.add_subplot(2, 2, 4)
    msk = c['m']; y = c['y']; r = c['r']
    for y0, col in ((12, 'tab:red'), (25, 'tab:orange'), (50, 'tab:green'), (75, 'tab:blue')):
        sel = msk & (abs(y-y0) < 1.5)
        rr, us = r[sel], c['us'][sel]
        b = np.arange(0, 82, 2.5); ii = np.digitize(rr, b)
        mu = np.array([us[ii == i].mean() if (ii == i).any() else np.nan for i in range(1, len(b))])
        sd = np.array([us[ii == i].std() if (ii == i).any() else np.nan for i in range(1, len(b))])
        ax.plot(0.5*(b[1:]+b[:-1]), mu, '-o', ms=2, lw=1, color=col, label=f'y={y0} mm 均值')
        ax.plot(0.5*(b[1:]+b[:-1]), sd, '--', lw=0.8, color=col, label=f'y={y0} mm 脉动 rms')
    ax.set_xlabel('r (mm)'); ax.set_ylabel('周向速度 (m/s)'); ax.legend(fontsize=5.5, ncol=2)
    ax.set_title('(d) 周向速度均值与湍流脉动', fontproperties=FP)
    plt.tight_layout(); plt.savefig(f'{OUT}/{name}.png', dpi=200); plt.close()

def history_fig(tqfile, name='fig_hist'):
    D = np.atleast_2d(np.loadtxt(tqfile))
    fig, ax = plt.subplots(1, 3, figsize=(9.2, 2.6))
    ax[0].plot(D[:, 1], -D[:, 5], lw=0.7, color='tab:red')
    ax[0].set_xlabel('转数'); ax[0].set_ylabel('刀片扭矩 (N·m)'); ax[0].set_title('(a) 扭矩', fontproperties=FP)
    ax[0].grid(alpha=.3)
    ax[1].plot(D[:, 1], D[:, 2], lw=0.7, color='tab:blue')
    ax[1].set_xlabel('转数'); ax[1].set_ylabel('动能 (mJ)'); ax[1].set_title('(b) 流体动能', fontproperties=FP)
    ax[1].grid(alpha=.3)
    ax[2].plot(D[:, 1], D[:, 3], lw=0.7, color='tab:green')
    ax[2].set_xlabel('转数'); ax[2].set_ylabel('|u|max (m/s)'); ax[2].set_title('(c) 最大速度', fontproperties=FP)
    ax[2].grid(alpha=.3)
    plt.tight_layout(); plt.savefig(f'{OUT}/{name}.png', dpi=200); plt.close()

def surface_fig(snap, name='fig_surf'):
    d = read(snap); c = cyl(d); h = surface(c)
    Z, X = np.meshgrid(c['z'], c['x'], indexing='ij')
    R = np.hypot(X, Z)
    fig = plt.figure(figsize=(9.2, 3.1))
    ax = fig.add_subplot(1, 2, 1)
    m = ax.pcolormesh(c['x'], c['z'], np.where(R < 81, h, np.nan), shading='nearest', cmap='viridis')
    ax.add_patch(plt.Circle((0, 0), 79, fill=False, color='w', lw=0.7))
    ax.set_aspect('equal'); ax.set_xlabel('x (mm)'); ax.set_ylabel('z (mm)')
    ax.set_title('(a) 自由液面高度 (mm)', fontproperties=FP)
    plt.colorbar(m, ax=ax, fraction=0.046, pad=0.02)
    ax = fig.add_subplot(1, 2, 2)
    b = np.arange(0, 82, 2.0); ii = np.digitize(R.ravel(), b)
    hh = h.ravel()
    mu = np.array([np.nanmean(hh[(ii == i) & (R.ravel() < 81)]) for i in range(1, len(b))])
    ax.plot(0.5*(b[1:]+b[:-1]), mu, '-o', ms=2.5)
    ax.axhline(85.5, color='0.5', ls='--', lw=0.8, label='初始水位 85.5 mm')
    ax.set_xlabel('r (mm)'); ax.set_ylabel('液面高度 (mm)'); ax.grid(alpha=.3); ax.legend(fontsize=7)
    ax.set_title('(b) 周向平均液面轮廓', fontproperties=FP)
    plt.tight_layout(); plt.savefig(f'{OUT}/{name}.png', dpi=200); plt.close()

if __name__ == '__main__':
    geom_fig()
    print('geom done')
