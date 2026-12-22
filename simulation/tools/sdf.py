import numpy as np, ctypes as C
L=C.CDLL('/home/user/work/geo/libsdf.so'); D=C.POINTER(C.c_double); F=C.POINTER(C.c_float); U=C.POINTER(C.c_uint8)
def _t(t): return np.ascontiguousarray(t.reshape(-1,9),dtype=np.float64)
def dist(t,o,dx,dims,band,near=False):
    t=_t(t); nx,ny,nz=dims; d=np.full((nz,ny,nx),band,np.float32); n=np.zeros((nz,ny,nx,3),np.float32) if near else None
    o=np.array(o,float); L.tri_dist(t.ctypes.data_as(D),C.c_long(len(t)),o.ctypes.data_as(D),C.c_double(dx),nx,ny,nz,C.c_double(band),d.ctypes.data_as(F),n.ctypes.data_as(F) if near else None)
    return (d,n) if near else d
def inside(t,o,dx,dims):
    t=_t(t); nx,ny,nz=dims; a=np.zeros((nz,ny,nx),np.uint8); o=np.array(o,float)
    L.tri_inside(t.ctypes.data_as(D),C.c_long(len(t)),o.ctypes.data_as(D),C.c_double(dx),nx,ny,nz,a.ctypes.data_as(U)); return a.astype(bool)
def pdist(t,p):
    t=_t(t); p=np.ascontiguousarray(p,dtype=np.float64); d=np.zeros(len(p)); L.pts_dist(t.ctypes.data_as(D),C.c_long(len(t)),p.ctypes.data_as(D),C.c_long(len(p)),d.ctypes.data_as(D)); return d
