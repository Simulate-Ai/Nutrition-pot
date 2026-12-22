import numpy as np, sys; sys.path.insert(0,'/home/user/work/geo')
import sdf, matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
from scipy.ndimage import map_coordinates
M=np.load('/home/user/work/geo/mesh.npz')
F,A,K1,K2,X=[M[n] for n in('Fluid_domain','Air_domain','knife1','knife2','axi')]
# --- cup wall triangles = fluid+air faces minus the y=85.5 interface and minus faces lying on blades/shaft
def notplane(t,y0=85.5): return ~(np.abs(t[:,:,1]-y0)<1e-6).all(1)
parts=np.concatenate([K1,K2,X])
c=F.mean(1); r=np.hypot(c[:,0],c[:,2]); near=(r<31)&(c[:,1]>5.0)&(c[:,1]<41)
d=np.full(len(F),9.0); d[near]=sdf.pdist(parts,c[near])
fw=F[notplane(F)&(d>0.02)]; aw=A[notplane(A)]
print('fluid tris',len(F),'touching blades/shaft',int((d<=0.02).sum()),'-> cup wall tris',len(fw),'lid tris',len(aw))
print('cup wall y-range',fw[:,:,1].min(),fw[:,:,1].max(),' lid y-range',aw[:,:,1].min(),aw[:,:,1].max())
cw=fw.mean(1); rr=np.hypot(cw[:,0],cw[:,2]); print('boss: r<20 wall tris y max',cw[rr<9][:,1].max() if (rr<9).any() else None)
np.savez('/home/user/work/geo/walls.npz',cup=fw,lid=aw,shaft=X)
# --- cavity mask at 1 mm for a look, and unwrapped wall radius
h=0.5; o=(-81.03,-1.02,-81.01); dims=(325,232,325)
cav=np.zeros((dims[2],dims[1],dims[0]),bool)
for t in(F,A,K1,K2,X): cav|=sdf.inside(t,o,h,dims)
print('cavity volume cm3',cav.sum()*h**3/1e3,' expected',1515.45+434.37+0.8137+0.3189+3.2572)
th=np.radians(np.arange(0,360,1.0)); ys=np.arange(1,112,1.0); R=np.zeros((len(ys),len(th)))
rs=np.arange(40,82,0.1)
for i,y in enumerate(ys):
    xx=np.outer(rs,np.cos(th)); zz=np.outer(rs,np.sin(th))
    v=map_coordinates(cav.astype(np.float32),[(zz-o[2])/h,np.full_like(xx,(y-o[1])/h),(xx-o[0])/h],order=1)>0.5
    R[i]=rs[np.where(v.any(0),len(rs)-1-np.argmax(v[::-1],axis=0),0)]
np.savez('/home/user/work/geo/wallmap.npz',R=R,th=th,ys=ys)
fig,ax=plt.subplots(1,2,figsize=(17,6)); 
# angle measured in the direction of rotation (CCW from top): psi=-phi
psi=(-np.degrees(th))%360; k=np.argsort(psi)
im=ax[0].pcolormesh(psi[k],ys,R[:,k],cmap='viridis',vmin=50,vmax=81); plt.colorbar(im,ax=ax[0],label='wall radius (mm)'); ax[0].set_xlabel('angle in direction of rotation (deg)  -> flow'); ax[0].set_ylabel('y (mm)'); ax[0].set_title('unwrapped cup wall')
base=np.sort(R,axis=1)[:,-90:].mean(1); 
dep=base[:,None]-R
for q in range(4):
    pts=[]
    for i,y in enumerate(ys):
        if y>70: break
        s=np.where(dep[i]>2.0)[0]
        if len(s)==0: continue
        ps=psi[s]; sel=(np.abs((ps-(45+90*q)+180)%360-180)<45)
        if sel.any(): pts.append((y,(np.mean((ps[sel]-(90*q))%360)+90*q)%360,dep[i][s][sel].max(),sel.sum()))
    pts=np.array(pts)
    if len(pts): sl=np.polyfit(np.radians((pts[:,1]-pts[0,1]+180)%360-180)*72,pts[:,0],1)[0] if len(pts)>3 else np.nan; print(f'rib {q+1}: y {pts[0,0]:.0f}..{pts[-1,0]:.0f} mm, angle {pts[0,1]:.0f} -> {pts[-1,1]:.0f} deg (dir. of rotation), max depth {pts[:,2].max():.1f} mm, width~{np.median(pts[:,3]):.0f} deg, rise angle {np.degrees(np.arctan(sl)):.0f} deg')
ax[1].plot(base,ys,label='wall radius (no rib)'); ax[1].plot(R.min(1),ys,label='at rib crest'); ax[1].legend(); ax[1].set_xlabel('r (mm)'); ax[1].grid()
plt.tight_layout(); plt.savefig('/home/user/work/geo/cup.png',dpi=60)
