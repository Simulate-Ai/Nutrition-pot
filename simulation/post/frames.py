"""Render one animation frame from an fslbm snapshot: 3D surface view + slices + monitors."""
import numpy as np, sys, os
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import cm
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
from matplotlib.font_manager import FontProperties

sys.path.insert(0, '/home/user/work/post')
from snap import read
from analysis import cyl, surface

FONT = FontProperties(fname='/home/user/work/fonts/shs/SubsetOTF/CN/SourceHanSansCN-Regular.otf')
FONTB = FontProperties(fname='/home/user/work/fonts/shs/SubsetOTF/CN/SourceHanSansCN-Bold.otf')
plt.rcParams['axes.unicode_minus'] = False
GEOM = np.load('/home/user/work/geo/mesh.npz')

def rot_y(P, ang):
    c, s = np.cos(ang), np.sin(ang)
    Q = P.copy()
    Q[..., 0] = P[..., 0]*c - P[..., 2]*s
    Q[..., 2] = P[..., 0]*s + P[..., 2]*c
    return Q

def blade_geom(ang, dec=2):
    t = np.concatenate([GEOM['knife1'][::dec], GEOM['knife2'][::dec], GEOM['axi'][::dec]])
    return rot_y(t, np.radians(ang))

def draw3d(ax, d, c, ang, azimuth=-62, elev=24):
    x, y, z = d['x'], d['y'], d['z']
    h = surface(c)                                   # [z][x]
    step = max(1, len(x)//44)
    X, Z = np.meshgrid(x[::step], z[::step], indexing='ij')
    H = h[::step, ::step].T                          # [x][z]
    from matplotlib.colors import Normalize
    norm = Normalize(83.5, 86.5)
    cmap = matplotlib.colormaps['YlGnBu_r']
    Rq = np.hypot(X, Z)
    Hf = np.where(np.isfinite(H) & (Rq < 81), H, np.nan)
    Fc = cmap(norm(np.clip(np.nan_to_num(Hf, nan=84), 83.5, 86.5)))
    ax.plot_surface(X, Hf, Z, facecolors=Fc, rstride=1, cstride=1, linewidth=0,
                    antialiased=False, alpha=0.85, shade=False)
    # cup
    th = np.linspace(0, 2*np.pi, 90)
    for yy, rr in ((0.5, 66.0), (85, 80.0), (112.5, 80.3)):
        ax.plot(rr*np.cos(th), np.full_like(th, yy), rr*np.sin(th), color='0.45', lw=0.7)
    for a in np.linspace(0, 2*np.pi, 13)[:-1]:
        ax.plot([75*np.cos(a)]*2, [0, 112.5], [75*np.sin(a)]*2, color='0.72', lw=0.4)
    # blades + shaft
    tri = blade_geom(ang)
    bpc = Poly3DCollection(tri, facecolors='0.22', edgecolors='none', alpha=1.0)
    bpc.set_zsort('average')
    ax.add_collection3d(bpc)
    ax.set_xlim(-84, 84); ax.set_ylim(0, 118); ax.set_zlim(-84, 84)
    ax.set_box_aspect((1, 0.68, 1))
    ax.view_init(elev=elev, azim=azimuth)
    ax.set_axis_off()

def frame(snapfile, tq_file, out, idx, nframe, label=''):
    d = read(snapfile); c = cyl(d)
    UL = c['UL']
    fig = plt.figure(figsize=(13.2, 7.4), dpi=100)
    fig.patch.set_facecolor('white')
    # ---- 3D
    ax = fig.add_axes([-0.02, 0.06, 0.44, 0.86], projection='3d')
    draw3d(ax, d, c, d['ang'])
    fig.text(0.015, 0.105, '杯内三维视图（水面半透明，刀片按真实角度旋转）', fontproperties=FONT, fontsize=9.5)
    # ---- horizontal slice at blade height
    ax2 = fig.add_axes([0.45, 0.56, 0.26, 0.38])
    yb = d['y']; j = np.argmin(abs(yb-12.0))
    u = c['u'][:, j, :]
    wet = (d['fl'][:, j, :] == 3) | (d['fl'][:, j, :] == 2)
    im = np.where(wet, u, np.nan)
    m = ax2.pcolormesh(d['x'], d['z'], im, shading='nearest', cmap='turbo', vmin=0, vmax=8)
    tri = GEOM['knife2'].mean(1); tri = rot_y(tri, np.radians(d['ang']))
    ax2.plot(tri[:, 0], tri[:, 2], '.', ms=0.4, color='k')
    tri1 = GEOM['knife1'].mean(1); tri1 = rot_y(tri1, np.radians(d['ang']))
    ax2.plot(tri1[:, 0], tri1[:, 2], '.', ms=0.4, color='0.25')
    ax2.add_patch(plt.Circle((0, 0), 79, fill=False, color='0.3', lw=0.8))
    ax2.set_aspect('equal'); ax2.set_xlim(-82, 82); ax2.set_ylim(-82, 82)
    ax2.set_title('水平截面 y=12 mm：|u| (m/s)', fontproperties=FONT, fontsize=9)
    ax2.tick_params(labelsize=7)
    plt.colorbar(m, ax=ax2, fraction=0.046, pad=0.02).ax.tick_params(labelsize=6)
    # ---- vertical slice
    ax3 = fig.add_axes([0.45, 0.08, 0.26, 0.38])
    k = np.argmin(abs(d['z']))
    uv = c['u'][k, :, :]                            # [y][x]
    wetv = (d['fl'][k] == 3) | (d['fl'][k] == 2)
    imv = np.where(wetv, uv, np.nan)                # [y][x]
    m2 = ax3.pcolormesh(d['x'], yb, imv, shading='nearest', cmap='turbo', vmin=0, vmax=8)
    ax3.contour(d['x'], yb, wetv.astype(float), levels=[0.5], colors='k', linewidths=0.8)
    ax3.set_aspect('equal'); ax3.set_xlim(-82, 82); ax3.set_ylim(0, 116)
    ax3.set_title('竖直截面 z=0：|u| 与自由液面', fontproperties=FONT, fontsize=9)
    ax3.tick_params(labelsize=7)
    plt.colorbar(m2, ax=ax3, fraction=0.046, pad=0.02).ax.tick_params(labelsize=6)
    # ---- monitors
    ax4 = fig.add_axes([0.78, 0.56, 0.21, 0.38])
    ax5 = fig.add_axes([0.78, 0.08, 0.21, 0.38])
    if os.path.exists(tq_file):
        D = np.atleast_2d(np.loadtxt(tq_file))
        ax4.plot(D[:, 0], -D[:, 5], lw=0.8, color='tab:red')
        ax4.axvline(d['t'], color='k', lw=0.6)
        ax4.set_ylabel('扭矩 (N·m)', fontproperties=FONT, fontsize=8)
        ax4.tick_params(labelsize=7); ax4.grid(alpha=.3)
        ax5.plot(D[:, 0], D[:, 2], lw=0.8, color='tab:blue')
        ax5.axvline(d['t'], color='k', lw=0.6)
        ax5.set_ylabel('动能 (mJ)', fontproperties=FONT, fontsize=8)
        ax5.set_xlabel('t (s)', fontsize=8); ax5.tick_params(labelsize=7); ax5.grid(alpha=.3)
    # ---- header
    fig.text(0.015, 0.955, '破壁机 8000 rpm 搅拌过程瞬态仿真', fontproperties=FONTB, fontsize=15)
    fig.text(0.015, 0.915, f'杯体直径 160 mm  ·  水位 85.5 mm  ·  水量 1.52 L  ·  knife1/knife2 同轴 8000 r/min（自杯口俯视为逆时针）',
             fontproperties=FONT, fontsize=8.5, color='0.25')
    fig.text(0.985, 0.955, f't = {d["t"]*1e3:6.2f} ms   ({d["t"]*837.758/(2*np.pi):5.2f} 转)\n刀片角度 {d["ang"]%360:5.1f}°',
             fontproperties=FONT, fontsize=10, ha='right', va='top')
    fig.text(0.015, 0.045, label, fontproperties=FONT, fontsize=8.5, color='0.3')
    fig.text(0.985, 0.008, f'格子 Boltzmann 自由液面求解器 fslbm · 2 mm 网格 · 帧 {idx}/{nframe}', fontproperties=FONT,
             fontsize=7.5, ha='right', color='0.35')
    fig.savefig(out, dpi=100)
    plt.close(fig)

if __name__ == '__main__':
    snapfile, out = sys.argv[1], sys.argv[2]
    tq = sys.argv[3] if len(sys.argv) > 3 else ''
    idx = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    nf = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    lab = sys.argv[6] if len(sys.argv) > 6 else ''
    frame(snapfile, tq, out, idx, nf, lab)
