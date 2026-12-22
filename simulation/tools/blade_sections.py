import numpy as np, sys; sys.path.insert(0,'/home/user/work/geo')
import sdf, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
M=np.load('/home/user/work/geo/mesh.npz'); h=0.1; o=(-31,6.5,-31); dims=(621,96,621)
fig,axs=plt.subplots(3,4,figsize=(20,11))
S={}
for n in('knife1','knife2'):
    d=sdf.dist(M[n],o,h,dims,2.0); i=sdf.inside(M[n],o,h,dims); s=np.where(i,-d,d); S[n]=s; print(n,'voxel volume',i.sum()*h**3/1e3)
np.savez_compressed('/home/user/work/geo/blade_sdf_fine.npz',**S,o=np.array(o),h=h)
# rotation CCW seen from +y: v = w*(z,0,-x); phi=atan2(z,x) decreases
cases=[('knife1',44.2,(14,18,22,27)),('knife1',134.3,(14,18,22,27)),('knife2',359.8,(11.5,13,15,17.5))]
for row,(n,phi0,rs) in enumerate(cases):
    for col,rr in enumerate(rs):
        s=np.arange(-8,8.01,0.05); y=np.arange(6.6,15.9,0.05); ph=np.radians(phi0)-s/rr; x,z=rr*np.cos(ph),rr*np.sin(ph)
        X,Y=np.meshgrid(x,y); Z=np.meshgrid(z,y)[0]
        v=map_coordinates(S[n],[(Z-o[2])/h,(Y-o[1])/h,(X-o[0])/h],order=1); A=v<0
        ax=axs[row,col]; ax.contourf(s,y,A.astype(float),levels=[.5,1.5],colors=['#c0504d']); ax.set_aspect('equal'); ax.grid(alpha=.3)
        jj=np.where(A.any(0))[0]; ii=np.where(A.any(1))[0]; mid=np.array([y[A[:,j]].mean() for j in jj]); k=np.polyfit(s[jj],mid,1)[0]; th=np.array([A[:,j].sum()*0.05 for j in jj])
        t=f'{n} phi={phi0:.0f} r={rr} chord={s[jj[-1]]-s[jj[0]]:.1f} proj.h={y[ii[-1]]-y[ii[0]]:.2f}\npitch={np.degrees(np.arctan(k)):.1f}deg tmax={th.max():.2f} front={th[-6:].mean():.2f} rear={th[:6].mean():.2f}'
        print(t.replace('\n',' | ')); ax.set_title(t,fontsize=9); ax.set_xlabel('s (mm) -> motion direction (CCW from top)')
plt.tight_layout(); plt.savefig('/home/user/work/geo/blade_sections.png',dpi=60)
