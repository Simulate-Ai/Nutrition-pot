import numpy as np
from OCP.STEPControl import STEPControl_Reader
from OCP.TopExp import TopExp_Explorer
from OCP.TopAbs import *
from OCP.TopoDS import TopoDS
from OCP.TopLoc import TopLoc_Location
from OCP.BRep import BRep_Tool
from OCP.BRepMesh import BRepMesh_IncrementalMesh
STEP='/home/user/Nutrition-pot/Git-1.stp'
N=['Fluid_domain','Air_domain','knife1','knife2','axi']
def explore(s,t):
    e=TopExp_Explorer(s,t); o=[]
    while e.More(): o.append(e.Current()); e.Next()
    return o
def solids():
    r=STEPControl_Reader(); r.ReadFile(STEP); r.TransferRoots(); sh=r.OneShape()
    return dict(zip(N,explore(sh,TopAbs_ShapeEnum.TopAbs_SOLID)))
castF=TopoDS.Face_s if hasattr(TopoDS,'Face_s') else TopoDS.Face
def tris(s,defl,ang=0.15):
    BRepMesh_IncrementalMesh(s,defl,False,ang,True)
    out=[]; fid=[]
    for k,f in enumerate(explore(s,TopAbs_ShapeEnum.TopAbs_FACE)):
        loc=TopLoc_Location(); t=BRep_Tool.Triangulation_s(castF(f),loc)
        if t is None: continue
        tr=loc.Transformation()
        P=[]
        for i in range(1,t.NbNodes()+1):
            p=t.Node(i).Transformed(tr); P.append((p.X(),p.Y(),p.Z()))
        P=np.array(P); T=np.array([t.Triangle(i).Get() for i in range(1,t.NbTriangles()+1)])-1
        q=P[T]
        if f.Orientation()==TopAbs_Orientation.TopAbs_REVERSED: q=q[:,::-1]
        out.append(q); fid.append(np.full(len(q),k))
    return np.concatenate(out),np.concatenate(fid)
