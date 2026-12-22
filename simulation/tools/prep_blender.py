"""CAD -> solver case for the blender. usage: prep_blender.py dx_mm out.bin [submodel]"""
import sys, numpy as np; sys.path.insert(0,'/home/user/work/geo')
import sdf; from caseio import *
dx=float(sys.argv[1]); out=sys.argv[2]; sub=len(sys.argv)>3 and sys.argv[3]=='submodel'
M=np.load('/home/user/work/geo/mesh.npz'); Wl=np.load('/home/user/work/geo/walls.npz')
F,A,K1,K2,X=[M[n] for n in('Fluid_domain','Air_domain','knife1','knife2','axi')]
if sub: RC,HT=46.0,42.0      # closed, completely filled cylinder around the blades, used for the blade-resolution study only
span=2*RC if sub else 160.0; top=HT if sub else 112.5
nx=16*int(np.ceil(span/dx/16-1e-9))+32; nz=int(np.ceil(span/dx/2-1e-9))*2+6
k0=int(np.ceil(12.0/dx))+3; oy=12.0-k0*dx                      # a cell centre lies on the knife2 mid-plane y=12 mm
ny=int(np.ceil((top-oy)/dx))+4
org=((-nx/2+0.5)*dx,oy,(-nz/2+0.5)*dx); dims=(nx,ny,nz); e=np.array((3e-4,2e-4,4e-4))   # tiny offset avoids ties with CAD planes
ins=lambda t: sdf.inside(t,np.array(org)+e,dx,dims)
cav=ins(F)|ins(A)|ins(K1)|ins(K2); 
band=5*dx; tri=np.concatenate([Wl['cup'],Wl['lid'],Wl['shaft']]); d=sdf.dist(tri,org,dx,dims,band); sd=np.where(cav,d,-d)
xs=org[0]+dx*np.arange(nx); ys=org[1]+dx*np.arange(ny); zs=org[2]+dx*np.arange(nz)
Z,Y,Xg=np.meshgrid(zs,ys,xs,indexing='ij'); r=np.hypot(Xg,Z)
smp=[sample_tris(Wl['cup'],0,0.3*dx),sample_tris(Wl['lid'],0,0.3*dx),sample_tris(Wl['shaft'],1,0.2*dx)]
P=np.concatenate([s[0] for s in smp]); AR=np.concatenate([s[1] for s in smp]); TY=np.concatenate([s[2] for s in smp])
parts=np.concatenate([K1,K2]); near=(TY==1); dd=np.full(len(P),9.0); dd[near]=sdf.pdist(parts,P[near]); keep=(dd>0.05)&~((TY==1)&(P[:,1]<5.51))     # shaft area hidden by the hubs / resting on the boss
P,AR,TY=P[keep],AR[keep],TY[keep]
if sub:
    sd2=np.minimum(RC-r,HT-Y); cav&=sd2>0; sd=np.minimum(sd,sd2); phi=cav.astype(np.float32)
    keep=(np.hypot(P[:,0],P[:,2])<RC)&(P[:,1]<HT); P,AR,TY=P[keep],AR[keep],TY[keep]
    rng=np.random.default_rng(2); n1=200000; th=rng.random(n1)*2*np.pi; yy=rng.random(n1)*HT; p1=np.c_[RC*np.cos(th),yy,RC*np.sin(th)]; a1=np.full(n1,2*np.pi*RC*HT/n1)
    rr=RC*np.sqrt(rng.random(n1)); p2=np.c_[rr*np.cos(th),np.full(n1,HT),rr*np.sin(th)]; a2=np.full(n1,np.pi*RC**2/n1)
    P=np.concatenate([P,p1,p2]); AR=np.concatenate([AR,a1,a2]); TY=np.concatenate([TY,np.ones(2*n1)])   # outer cylinder co-rotates with the blade
else:
    ysurf=85.5; phi=np.clip((ysurf-(Y-dx/2))/dx,0,1)*cav
h=0.25; ro=(-31.0,6.0,-31.0); rd=(249,43,249); q=np.concatenate([K1,K2]); u=sdf.dist(q,ro,h,rd,3.0); i=sdf.inside(K1,ro,h,rd)|sdf.inside(K2,ro,h,rd); rs=np.where(i,-u,u)
write_case(out,dx,org,cav,sd,phi,(P,AR,TY),(rs,ro,h),dict(ysurf=0 if sub else 85.5))
