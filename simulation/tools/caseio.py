"""Case writer for fslbm: converts solids + signed distances into the solver's binary input."""
import numpy as np, struct
from scipy.spatial import cKDTree
C=np.array([(x,y,z) for z in(-1,0,1) for y in(-1,0,1) for x in(-1,0,1)])
SOLID,GAS,IFACE,LIQ=0,1,2,3
def write_case(path,dx,org,cav,sdfw,phi0,wall_samples,rotor,meta):
    """cav[z,y,x] bool cavity cells; sdfw signed wall distance in mm (+ inside cavity); phi0 fill level 0..1;
    wall_samples=(pts,area_mm2,type); rotor=(sdf[z,y,x] in mm, org, h); type 0 = static wall, 1 = wall rotating with the rotor, 2 = wall rotating with Omega0"""
    nz,ny,nx=cav.shape; assert nx%16==0
    cavp=cav
    nb=np.zeros_like(cavp)
    for cx,cy,cz in C:
        if cx==cy==cz==0: continue
        nb|=~np.roll(cavp,(-cz,-cy,-cx),(0,1,2))
    w=np.argwhere(cavp&nb)                       # wall-adjacent cells z,y,x
    # normals from smoothed central differences of the signed distance
    g=np.stack(np.gradient(sdfw,dx),-1)[w[:,0],w[:,1],w[:,2]][:,::-1]   # -> x,y,z
    n=g/np.maximum(np.linalg.norm(g,axis=1,keepdims=True),1e-6)
    yw=np.maximum(sdfw[w[:,0],w[:,1],w[:,2]],0.25*dx)
    cen=np.array(org)+w[:,::-1]*dx
    pts,ar,ty=wall_samples; tree=cKDTree(cen); d,k=tree.query(pts); ok=d<1.9*dx
    area=np.bincount(k[ok],ar[ok],minlength=len(w)); 
    typ=np.zeros(len(w),np.int32)
    for t in(1,2):
        a=np.bincount(k[ok],ar[ok]*(ty[ok]==t),minlength=len(w)); typ[a>0.5*np.maximum(area,1e-9)]=t; typ[area==0]=0
    # reference point one cell further from the wall
    s=np.rint(n*1.05).astype(int); bad=(s==0).all(1); s[bad,1]=0
    zz,yy,xx=(w+s[:,::-1]).T; good=cavp[zz,yy,xx]&~bad; s[~good]=0
    refoff=s[:,0]+nx*(s[:,1]+ny*s[:,2]); yref=yw+(s*n).sum(1)*dx
    print(f'  grid {nx}x{ny}x{nz}, cavity cells {cavp.sum()}, liquid volume {phi0.sum()*dx**3/1e3:.2f} cm3, wall cells {len(w)}, wall area assigned {area.sum()/100:.2f} cm2 of {ar.sum()/100:.2f}')
    flag=np.where(cavp,np.where(phi0>=1,LIQ,np.where(phi0<=0,GAS,IFACE)),SOLID).astype(np.uint8)
    # closed interface layer: no liquid cell may touch gas
    liq=flag==LIQ; gas=flag==GAS; touch=np.zeros_like(liq)
    for cx,cy,cz in C: touch|=np.roll(gas,(-cz,-cy,-cx),(0,1,2))
    flag[liq&touch]=IFACE
    rs,ro,rh=rotor
    with open(path,'wb') as f:
        f.write(b'FSLBM01\0'); f.write(struct.pack('<4i',nx,ny,nz,len(w))); f.write(struct.pack('<4d',dx,*org)); f.write(struct.pack('<3i4d',rs.shape[2],rs.shape[1],rs.shape[0],rh,*ro))
        flag.tofile(f); phi0.astype(np.float32).tofile(f)
        (w[:,2]+nx*(w[:,1]+ny*w[:,0])).astype(np.int32).tofile(f); n.astype(np.float32).tofile(f); yw.astype(np.float32).tofile(f); area.astype(np.float32).tofile(f); typ.astype(np.uint8).tofile(f); refoff.astype(np.int32).tofile(f); yref.astype(np.float32).tofile(f)
        rs.astype(np.float32).tofile(f)
    np.savez(path.replace('.bin','_meta.npz'),dx=dx,org=np.array(org),shape=np.array(cav.shape),cav=np.packbits(cavp),**meta)
def sample_tris(t,typ,h):
    """points + area of triangles, spacing ~h"""
    a=0.5*np.linalg.norm(np.cross(t[:,1]-t[:,0],t[:,2]-t[:,0]),axis=1); n=np.maximum(1,np.ceil(a/h**2)).astype(int); k=np.repeat(np.arange(len(t)),n)
    rng=np.random.default_rng(1); u,v=rng.random(len(k)),rng.random(len(k)); f=u+v>1; u[f],v[f]=1-u[f],1-v[f]
    p=t[k,0]+u[:,None]*(t[k,1]-t[k,0])+v[:,None]*(t[k,2]-t[k,0]); return p,a[k]/n[k],np.full(len(k),typ)
