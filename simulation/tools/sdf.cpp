// Unsigned narrow-band distance + inside test for closed triangle meshes on a uniform grid. index = i + nx*(j + ny*k)
#include <cmath>
#include <vector>
#include <algorithm>
#include <cstdint>
#include <omp.h>
struct V{double x,y,z;}; static inline V operator-(V a,V b){return{a.x-b.x,a.y-b.y,a.z-b.z};} static inline V operator+(V a,V b){return{a.x+b.x,a.y+b.y,a.z+b.z};}
static inline V operator*(double s,V a){return{s*a.x,s*a.y,s*a.z};} static inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
static V closest(V p,V a,V b,V c){ // Ericson
 V ab=b-a,ac=c-a,ap=p-a; double d1=dot(ab,ap),d2=dot(ac,ap); if(d1<=0&&d2<=0) return a; V bp=p-b; double d3=dot(ab,bp),d4=dot(ac,bp); if(d3>=0&&d4<=d3) return b;
 double vc=d1*d4-d3*d2; if(vc<=0&&d1>=0&&d3<=0) return a+(d1/(d1-d3))*ab; V cp=p-c; double d5=dot(ab,cp),d6=dot(ac,cp); if(d6>=0&&d5<=d6) return c;
 double vb=d5*d2-d1*d6; if(vb<=0&&d2>=0&&d6<=0) return a+(d2/(d2-d6))*ac; double va=d3*d6-d5*d4; if(va<=0&&(d4-d3)>=0&&(d5-d6)>=0) return b+((d4-d3)/((d4-d3)+(d5-d6)))*(c-b);
 double den=1/(va+vb+vc); return a+(vb*den)*ab+(vc*den)*ac; }
extern "C" {
// dist: in/out, initialise to band; near: optional nearest point (3 floats) 
void tri_dist(const double*t,long nt,const double*o,double dx,int nx,int ny,int nz,double band,float*dist,float*near){
 #pragma omp parallel for schedule(dynamic,2)
 for(int k=0;k<nz;k++){ double z=o[2]+k*dx; for(long q=0;q<nt;q++){ const double*T=t+9*q; double zmin=std::min({T[2],T[5],T[8]})-band,zmax=std::max({T[2],T[5],T[8]})+band; if(z<zmin||z>zmax) continue;
  double xmin=std::min({T[0],T[3],T[6]})-band,xmax=std::max({T[0],T[3],T[6]})+band,ymin=std::min({T[1],T[4],T[7]})-band,ymax=std::max({T[1],T[4],T[7]})+band;
  int i0=std::max(0,(int)std::ceil((xmin-o[0])/dx)),i1=std::min(nx-1,(int)std::floor((xmax-o[0])/dx)),j0=std::max(0,(int)std::ceil((ymin-o[1])/dx)),j1=std::min(ny-1,(int)std::floor((ymax-o[1])/dx));
  V a{T[0],T[1],T[2]},b{T[3],T[4],T[5]},c{T[6],T[7],T[8]};
  for(int j=j0;j<=j1;j++) for(int i=i0;i<=i1;i++){ V p{o[0]+i*dx,o[1]+j*dx,z}; V n=closest(p,a,b,c),d=p-n; double r=std::sqrt(dot(d,d)); long id=i+(long)nx*(j+(long)ny*k); if(r<dist[id]){dist[id]=r; if(near){near[3*id]=n.x;near[3*id+1]=n.y;near[3*id+2]=n.z;}} } } } }
// ray parity along +y
void tri_inside(const double*t,long nt,const double*o,double dx,int nx,int ny,int nz,uint8_t*in){ const double ex=1.234567e-6,ez=2.345671e-6;
 std::vector<std::vector<double>> hits((size_t)nx*nz);
 for(long q=0;q<nt;q++){ const double*T=t+9*q; double ax=T[0],az=T[2],bx=T[3],bz=T[5],cx=T[6],cz=T[8]; double xmin=std::min({ax,bx,cx}),xmax=std::max({ax,bx,cx}),zmin=std::min({az,bz,cz}),zmax=std::max({az,bz,cz});
  int i0=std::max(0,(int)std::floor((xmin-o[0])/dx)),i1=std::min(nx-1,(int)std::ceil((xmax-o[0])/dx)),k0=std::max(0,(int)std::floor((zmin-o[2])/dx)),k1=std::min(nz-1,(int)std::ceil((zmax-o[2])/dx));
  double den=(bz-cz)*(ax-cx)+(cx-bx)*(az-cz); if(std::fabs(den)<1e-14) continue;
  for(int k=k0;k<=k1;k++) for(int i=i0;i<=i1;i++){ double x=o[0]+i*dx+ex,z=o[2]+k*dx+ez; double u=((bz-cz)*(x-cx)+(cx-bx)*(z-cz))/den,v=((cz-az)*(x-cx)+(ax-cx)*(z-cz))/den,w=1-u-v; if(u>=0&&v>=0&&w>=0) hits[i+(size_t)nx*k].push_back(u*T[1]+v*T[4]+w*T[7]); } }
 #pragma omp parallel for schedule(dynamic,2)
 for(int k=0;k<nz;k++) for(int i=0;i<nx;i++){ auto&h=hits[i+(size_t)nx*k]; std::sort(h.begin(),h.end()); size_t c=0; for(int j=0;j<ny;j++){ double y=o[1]+j*dx; while(c<h.size()&&h[c]<y) c++; in[i+(long)nx*(j+(long)ny*k)]=c&1; } } }
// distance from arbitrary points to mesh (brute force)
void pts_dist(const double*t,long nt,const double*p,long np,double*d){
 #pragma omp parallel for schedule(dynamic,64)
 for(long i=0;i<np;i++){ V P{p[3*i],p[3*i+1],p[3*i+2]}; double best=1e30; for(long q=0;q<nt;q++){ const double*T=t+9*q; V n=closest(P,{T[0],T[1],T[2]},{T[3],T[4],T[5]},{T[6],T[7],T[8]}),e=P-n; best=std::min(best,dot(e,e)); } d[i]=std::sqrt(best); } }
}
