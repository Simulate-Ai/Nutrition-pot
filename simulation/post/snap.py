import numpy as np
def read(fn):
    with open(fn,'rb') as f:
        assert f.read(8)[:6]==b'SNAP01'
        nx,ny,nz,_=np.frombuffer(f.read(16),dtype=np.int32)
        t,ang,dx,ox,oy,oz=np.frombuffer(f.read(48),dtype=np.float64)
        a=np.frombuffer(f.read(4*nx*ny*nz*4),dtype=np.float32).reshape(4,nz,ny,nx)
        phi=np.frombuffer(f.read(4*nx*ny*nz),dtype=np.float32).reshape(nz,ny,nx)
        fl=np.frombuffer(f.read(nx*ny*nz),dtype=np.uint8).reshape(nz,ny,nx)
    x=ox+dx*np.arange(nx); y=oy+dx*np.arange(ny); z=oz+dx*np.arange(nz)
    return dict(ux=a[0],uy=a[1],uz=a[2],rho=a[3],phi=phi,fl=fl,x=x,y=y,z=z,t=t,ang=ang,dx=dx)
