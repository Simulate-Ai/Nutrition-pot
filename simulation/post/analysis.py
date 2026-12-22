"""Post-processing of fslbm snapshots for the blender case: cylindrical profiles,
free-surface shape, vortex depth, energy budget, and figures for the report."""
import numpy as np, sys, os, glob, json
sys.path.insert(0, '/home/user/work/post')
from snap import read

DX = None

def cyl(d):
    """Return r, y, u_s (co-rotating), u_r, u_y, |u| on the liquid cells."""
    ux, uy, uz, phi, fl = d['ux'], d['uy'], d['uz'], d['phi'], d['fl']
    UL = d['dx']*1e-3/4.794626e-06 if d['dx'] == 2.0 else d['dx']*1e-3/2.996641e-06
    Z, Y, X = np.meshgrid(d['z'], d['y'], d['x'], indexing='ij')
    m = (fl == 3) | (fl == 2)
    r = np.hypot(X, Z)
    with np.errstate(invalid='ignore', divide='ignore'):
        us = (Z*ux - X*uz)/r
        ur = (X*ux + Z*uz)/r
    return dict(r=r, y=Y, us=us*UL, ur=ur*UL, uy=uy*UL, u=np.sqrt(ux**2+uy**2+uz**2)*UL,
                phi=phi, m=m, z=d['z'], x=d['x'], yv=d['y'], t=d['t'], ang=d['ang'], UL=UL)

def profiles(c, nr=30, ny=40):
    m = c['m']
    r, y = c['r'][m], c['y'][m]
    rb = np.linspace(0, 82, nr+1); yb = np.linspace(0, 115, ny+1)
    out = {}
    for key in ('us', 'ur', 'uy', 'u'):
        H, _, _ = np.histogram2d(y, r, bins=(yb, rb), weights=c[key][m])
        N, _, _ = np.histogram2d(y, r, bins=(yb, rb))
        out[key] = np.where(N > 0, H/np.maximum(N, 1), np.nan)
    rc = 0.5*(rb[1:]+rb[:-1]); yc = 0.5*(yb[1:]+yb[:-1])
    return rc, yc, out

def surface(c):
    """top surface elevation per (x,z) column, NaN where dry"""
    phi = c['phi']
    wet = phi > 0.5                       # [z][y][x]
    any_ = wet.any(axis=1)                                            # [z][x]
    idx = np.where(any_, wet.shape[1]-1-np.argmax(wet[:, ::-1, :], axis=1), -1)
    yy = c['yv']
    hh = np.where(idx >= 0, yy[np.clip(idx, 0, len(yy)-1)], np.nan).astype(float)
    return hh                             # [z][x]

def summarize(fn):
    d = read(fn); c = cyl(d)
    h = surface(c)
    Z, X = np.meshgrid(c['z'], c['x'], indexing='ij')
    r = np.hypot(X, Z)
    core = np.nanmean(h[(r < 6)])
    wall = np.nanmean(h[(r > 72)])
    m = c['m']
    KE = 0.5*np.nansum(c['u'][m]**2)*1e-9*1000*(c['x'][1]-c['x'][0])**3  # mJ
    rc, yc, pr = profiles(c)
    # swirl ratio at mid height and near the wall
    j = np.argmin(abs(yc-40))
    q = pr['us'][j]
    wallr = 0.5*np.nansum(q[rc > 60])*1.0 if np.isfinite(q[rc > 60]).any() else np.nan
    omega_bulk = np.nanmean(q[rc > 60])/np.nanmean(rc[rc > 60]) if np.isfinite(q[rc > 60]).any() else np.nan
    return dict(t=d['t'], rev=d['t']*837.758/(2*np.pi), ang=d['ang'],
                h_core=float(np.nan_to_num(core, nan=0)), h_wall=float(np.nan_to_num(wall, nan=0)),
                h_max=float(np.nanmax(h)), h_min=float(np.nanmin(h)),
                ke=float(KE), umax=float(c['u'][m].max()), umean=float(c['u'][m].mean()),
                omega_bulk=float(omega_bulk), uwall=float(wallr))

if __name__ == '__main__':
    files = sorted(glob.glob(sys.argv[1]))
    out = []
    for f in files:
        s = summarize(f); out.append(s)
        print(f"{os.path.basename(f)} t={s['t']:.5f} rev={s['rev']:6.2f} core={s['h_core']:6.1f} wall={s['h_wall']:6.1f} "
              f"hmax={s['h_max']:6.1f} ke={s['ke']:8.2f} umax={s['umax']:6.2f} umean={s['umean']:5.2f} wbulk={s['omega_bulk']:7.1f}")
    json.dump(out, open(sys.argv[2], 'w'), indent=1)
