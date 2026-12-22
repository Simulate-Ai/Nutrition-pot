"""Final quantitative summary: torque statistics, energy balance, surface, turbulence."""
import numpy as np, sys, json, glob
sys.path.insert(0, '/home/user/work/post')
from snap import read
from analysis import cyl, profiles, surface

OM = 837.758
def torque_stats(tqfile, rev_from=10.0):
    D = np.atleast_2d(np.loadtxt(tqfile))       # t, rev, ke, umax, vol, torque, power
    sel = D[:, 1] >= rev_from
    t = D[sel, 0]; tq = D[sel, 5]
    return dict(tq_mean=float(-tq.mean()), tq_std=float(tq.std()), p_mean=float(-tq.mean()*OM),
                p_std=float(tq.std()*OM), rev_end=float(D[-1, 1]), t_end=float(D[-1, 0]),
                ke_end=float(D[-1, 2]), n=len(tq))

def flow_stats(snap):
    d = read(snap); c = cyl(d)
    m = c['m']; u = c['u'][m]
    dx = d['dx']*1e-3
    dt = 4.794626e-06 if d['dx'] == 2.0 else 2.996641e-06
    UL = c['UL']
    ux, uy, uz = d['ux'], d['uy'], d['uz']
    G = []
    for A in (ux, uy, uz):
        gz, gy, gx = np.gradient(A.astype(np.float64)*UL, dx)
        G.append((gx, gy, gz))
    SS = 0.0
    for a in range(3):
        for b in range(3):
            SS = SS + 0.25*(G[a][b] + G[b][a])**2
    liq = (d['fl'] == 3)
    Smag = np.sqrt(2*np.maximum(SS, 0.0))
    nut = np.minimum(0.12**2*(Smag*dt)*dx*dx/dt, 1.0e-3)
    eps_vol = 1000.0*2.0*(1.0e-6 + nut)*SS
    Vcell = dx**3
    Pdiss = float(np.nansum(eps_vol[liq])*Vcell)
    eps = Pdiss/(1000.0*max(liq.sum(), 1)*Vcell)
    hh = surface(c)
    Z, X = np.meshgrid(c['z'], c['x'], indexing='ij')
    R = np.hypot(X, Z)
    core = np.nanmean(hh[R < 8]); wall = np.nanmean(hh[(R > 68) & (R < 79)])
    return dict(umax=float(u.max()), umean=float(u.mean()),
                urms=float(np.sqrt(((u-u.mean())**2).mean())),
                eps=eps, Pdiss=Pdiss, h_core=float(core), h_wall=float(wall),
                h_min=float(np.nanmin(hh)), h_max=float(np.nanmax(hh)),
                ke=float(0.5*np.nansum(u**2)/1000*0), nu_eff=None, t=float(d['t']),
                nut_mean=float(np.nanmean(nut[liq])), SS_mean=float(np.nanmean(SS[liq])))

if __name__ == '__main__':
    out = {}
    out['torque'] = torque_stats('run/tq.txt', float(sys.argv[1]) if len(sys.argv) > 1 else 10.0)
    snaps = sorted(glob.glob('run/snap_*.bin'))
    out['flow'] = flow_stats(snaps[-1])
    out['flow_first'] = flow_stats(snaps[2])
    print(json.dumps(out, indent=1, ensure_ascii=False))
    json.dump(out, open('run/summary.json', 'w'), indent=1, ensure_ascii=False)
