import numpy as np, sys, glob, json
sys.path.insert(0, '/home/user/work/post')
from snap import read
from analysis import cyl, profiles, surface
d = read(sys.argv[1]); c = cyl(d)
m = c['m']; u = c['u'][m]; r = c['r'][m]; y = c['y'][m]
V = m.sum()
out = {}
out['t'] = d['t']; out['rev'] = d['t']*837.758/(2*np.pi)
out['umean'] = float(u.mean()); out['urms'] = float(np.sqrt((u**2).mean())); out['umax'] = float(u.max())
for th in (0.2, 0.5, 1.25, 2.0):
    out[f'frac_lt_{th}'] = float((u < th).mean())
# turbulent fluctuation: deviation from the azimuthal mean on (r,y) rings
rc, yc, pr = profiles(c)
ri = np.clip(np.digitize(r, np.linspace(0, 82, 31))-1, 0, 29)
yi = np.clip(np.digitize(y, np.linspace(0, 115, 41))-1, 0, 39)
up = 0.0; nn = 0
for a in range(30):
    for b in range(40):
        s = (ri == a) & (yi == b)
        if s.sum() > 3:
            up += ((u[s]-u[s].mean())**2).sum(); nn += s.sum()
out['uprime_rms'] = float(np.sqrt(up/max(nn, 1)))
# swirl near the top of the liquid and at mid height
for y0 in (25, 50, 75):
    s = (abs(y-y0) < 2)
    us = c['us'][m]
    out[f'us_y{y0}'] = float(us[s].mean()) if s.sum() else 0.0
    sel60 = s & (abs(r-60) < 4)
    out[f'us_y{y0}_r60'] = float(us[sel60].mean()) if sel60.sum() else 0.0
h = surface(c)
Z, X = np.meshgrid(c['z'], c['x'], indexing='ij'); R = np.hypot(X, Z)
out['h_core'] = float(np.nanmean(h[R < 8])); out['h_wall'] = float(np.nanmean(h[(R > 68) & (R < 79)]))
out['h_min'] = float(np.nanmin(h)); out['h_max'] = float(np.nanmax(h))
# volume-averaged specific kinetic energy
out['ke_specific'] = float(0.5*(u**2).mean())
out['ke_total'] = float(0.5*(u**2).mean()*m.sum()*(d['dx']*1e-3)**3*1000.0)
print(json.dumps(out, indent=1))
