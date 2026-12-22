import numpy as np, sys
sys.path.insert(0,'/home/user/work/geo')
from common import *
S=solids(); D={}
for n,d in zip(N,(0.05,0.05,0.01,0.01,0.01)):
    q,f=tris(S[n],d); D[n]=q; D[n+'_fid']=f
    v=np.einsum('ij,ij->i',q[:,0],np.cross(q[:,1],q[:,2])).sum()/6
    print(f'{n:13s} tris={len(q):6d} signed volume={v/1e3:.4f} cm3')
np.savez('/home/user/work/geo/mesh.npz',**D)
