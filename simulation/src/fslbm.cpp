// ---------------------------------------------------------------------------
// fslbm.cpp -- free-surface lattice-Boltzmann solver (D3Q27, BGK + Smagorinsky)
// for the 8000 rpm high-speed blender of Git-1.stp.
//
//   * free surface after Koerner et al. (2005) / Thuerey et al. (2006):
//     liquid / interface / gas cells, cell mass advected with the populations,
//     missing populations rebuilt with the gas anti-bounce-back condition
//   * walls: halfway bounce-back; static walls no-slip, rotor walls with the
//     moving-wall momentum correction
//   * the blades (1.25 mm) are thinner than one grid cell, so they are carried
//     as *thin sheets*: a lattice link whose end points lie on different sides
//     of the blade surface is blocked and bounced back, and the blade is moved
//     every time step.  The blade is not voxel thickened.
//   * turbulence: Smagorinsky SGS from the strain rate of the resolved field
//   * outputs: ascii log, torque / power, binary snapshots, restart files
//
// usage: fslbm case.bin key=value ...
//   omega, nu, cs, vtip, steps, t0, log, snap, name, restart, save, blade
// ---------------------------------------------------------------------------
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <cstdint>
#include <vector>
#include <string>
#include <chrono>
#include <algorithm>
#include <omp.h>

static int NX, NY, NZ;
static long NN;
static inline long ID(int x, int y, int z) { return (long)x + (long)NX*((long)y + (long)NY*(long)z); }

static int EX[27], EY[27], EZ[27], OPP[27];
static float WT[27];
static long OFF[27];

enum { SOL = 0, GAS = 1, IFC = 2, LIQ = 3 };

static float *F, *G, *RHO, *UX, *UY, *UZ, *OMG, *PHI, *MS, *DMM;
static uint8_t *FL, *NFL, *TYP, *BSOL, *OSTAT;
static uint32_t *BLK;              // bit d: link c -> c+e_d is cut by the thin blade

// blade distance map (mm, negative inside the blade solid, at the CAD position)
static int RX, RY, RZ; static double RH, RORG[3];
static std::vector<float> RSDF;

// blade box in index space, with one cell halo
static int B0[3], B1[3], BN[3];
static std::vector<long> BIDX;
static std::vector<float> BSD;
static inline long LID(int i, int j, int k) { return (long)i + (long)BN[0]*((long)j + (long)BN[1]*(long)k); }

static double USCL = 1.0;
static double OMEGA = 837.758, NU = 1.0e-6, CSM = 0.12, VTIP = 0.06, GRAV = 9.81;
static long NSTEPS = 1000; static double T0 = 0.0;
static double DX, DT, ORG[3], RTIP = 29.875;
static int LOGN = 100, BLADE_ON = 1, DBG = 0, SHEET = 1, SLD = 1, BLKINJ = 1, VOXEL = 0, WBC = 1;
static std::vector<long> SNAPS;
static const char *NAME = "run";
static double g_sweep = 0, tqsweep = 0, g_torque = 0, g_torque2 = 0, g_mass_out = 0, g_mass_in = 0, g_vol = 0;
static double GLAT = 0;
static double V0 = 0;
static int VCORR = 1;                    // gravity in lattice units (points -y)

// ---------------------------------------------------------------------------
static inline float feq(int i, double r, double ux, double uy, double uz) {
  double cu = EX[i]*ux + EY[i]*uy + EZ[i]*uz;
  double u2 = ux*ux + uy*uy + uz*uz;
  return (float)(WT[i]*r*(1.0 + 3.0*cu + 4.5*cu*cu - 1.5*u2));
}
static double VSCL = 0;                    // physical velocity (mm/s) -> lattice units
static inline void wallvel(double x, double z, int type, double &vx, double &vz) {
  if (type) { vx = USCL*OMEGA*z*VSCL; vz = -USCL*OMEGA*x*VSCL; } else { vx = vz = 0; }
}
static void init_dirs() {
  for (int iz = 0; iz < 3; iz++) for (int iy = 0; iy < 3; iy++) for (int ix = 0; ix < 3; ix++) {
    int i = ix + 3*iy + 9*iz;
    EX[i] = ix-1; EY[i] = iy-1; EZ[i] = iz-1;
    int s = abs(EX[i]) + abs(EY[i]) + abs(EZ[i]);
    WT[i] = (s == 0) ? 8.0f/27 : (s == 1) ? 2.0f/27 : (s == 2) ? 1.0f/54 : 1.0f/216;
    OPP[i] = 26 - i;
    OFF[i] = (long)EX[i] + (long)NX*((long)EY[i] + (long)NY*(long)EZ[i]);
  }
}
static void allocs() {
  NN = (long)NX*NY*NZ;
  F = (float*)malloc(4*27*NN); G = (float*)malloc(4*27*NN);
  RHO=(float*)malloc(4*NN); UX=(float*)malloc(4*NN); UY=(float*)malloc(4*NN); UZ=(float*)malloc(4*NN);
  OMG=(float*)malloc(4*NN); PHI=(float*)malloc(4*NN); MS=(float*)malloc(4*NN); DMM=(float*)malloc(4*NN);
  FL=(uint8_t*)malloc(NN); NFL=(uint8_t*)malloc(NN); TYP=(uint8_t*)malloc(NN);
  BSOL=(uint8_t*)malloc(NN); OSTAT=(uint8_t*)malloc(NN); BLK=(uint32_t*)malloc(4*NN);
  if (!F||!G||!RHO||!UX||!UY||!UZ||!OMG||!PHI||!MS||!DMM||!FL||!NFL||!TYP||!BSOL||!OSTAT||!BLK) {
    fprintf(stderr, "out of memory (%ld cells, %.0f MB)\n", NN, NN*225.0/1e6); exit(1); }
  memset(F,0,4*27*NN); memset(G,0,4*27*NN); memset(TYP,0,NN); memset(BSOL,0,NN); memset(OSTAT,0,NN);
  memset(BLK,0,4*NN); memset(PHI,0,4*NN); memset(MS,0,4*NN); memset(RHO,0,4*NN); memset(UX,0,4*NN);
  memset(UY,0,4*NN); memset(UZ,0,4*NN); memset(OMG,0,4*NN);
}

// ---------------------------------------------------------------------------
static void load_case(const char *path) {
  FILE *fp = fopen(path, "rb"); if (!fp) { fprintf(stderr,"cannot open %s\n",path); exit(1); }
  char magic[8]; if (fread(magic,1,8,fp)!=8 || memcmp(magic,"FSLBM01\0",8)) { fprintf(stderr,"bad case file\n"); exit(1); }
  int32_t nx=0,ny=0,nz=0,nw=0,rnx=0,rny=0,rnz=0; double dx=0,o[3]={0,0,0},rh=0,ro[3]={0,0,0};
  if (fread(&nx,4,1,fp)!=1||fread(&ny,4,1,fp)!=1||fread(&nz,4,1,fp)!=1||fread(&nw,4,1,fp)!=1) exit(1);
  if (fread(&dx,8,1,fp)!=1||fread(o,8,3,fp)!=3) exit(1);
  if (fread(&rnx,4,1,fp)!=1||fread(&rny,4,1,fp)!=1||fread(&rnz,4,1,fp)!=1||fread(&rh,8,1,fp)!=1||fread(ro,8,3,fp)!=3) exit(1);
  NX=nx; NY=ny; NZ=nz; DX=dx; for (int i=0;i<3;i++) ORG[i]=o[i];
  RX=rnx; RY=rny; RZ=rnz; RH=rh; for (int i=0;i<3;i++) RORG[i]=ro[i];
  allocs();
  init_dirs();
  std::vector<float> phi0(NN);
  if (fread(FL,1,NN,fp)!=(size_t)NN) { fprintf(stderr,"short flags\n"); exit(1); }
  if (fread(phi0.data(),4,NN,fp)!=(size_t)NN) { fprintf(stderr,"short phi\n"); exit(1); }
  std::vector<int32_t> wc(nw), rof(nw); std::vector<float> nb(3*nw), yr(nw), ar(nw), yref(nw); std::vector<uint8_t> ty(nw);
  if (nw > 0) {
    if (fread(wc.data(),4,nw,fp)!=(size_t)nw) exit(1);
    if (fread(nb.data(),4,3*nw,fp)!=(size_t)3*nw) exit(1);
    if (fread(yr.data(),4,nw,fp)!=(size_t)nw) exit(1);
    if (fread(ar.data(),4,nw,fp)!=(size_t)nw) exit(1);
    if (fread(ty.data(),1,nw,fp)!=(size_t)nw) exit(1);
    if (fread(rof.data(),4,nw,fp)!=(size_t)nw) exit(1);
    if (fread(yref.data(),4,nw,fp)!=(size_t)nw) exit(1);
  }
  long nrp = (long)RX*RY*RZ; RSDF.resize(nrp);
  if (fread(RSDF.data(),4,nrp,fp)!=(size_t)nrp) { fprintf(stderr,"short rotor map\n"); exit(1); }
  fclose(fp);
  for (int w = 0; w < nw; w++) if (wc[w]>=0 && wc[w]<NN) TYP[wc[w]] = ty[w];
  for (long c = 0; c < NN; c++) {
    if (FL[c]==SOL || FL[c]==GAS) continue;
    double ph = (FL[c]==LIQ) ? 1.0 : phi0[c];
    PHI[c] = (float)ph; MS[c] = (float)ph; RHO[c] = 1.f;
    for (int i = 0; i < 27; i++) F[i*NN+c] = feq(i,1.0,0,0,0);
  }
  double vol = 0; for (long c = 0; c < NN; c++) if (FL[c]!=SOL && FL[c]!=GAS) vol += PHI[c];
  printf("# case %s: %dx%dx%d = %.0f kcells, dx=%.4f mm, org=(%.3f %.3f %.3f), walls=%d\n",
         path, NX, NY, NZ, NN/1e3, DX, ORG[0], ORG[1], ORG[2], nw);
  V0 = vol;
  printf("# initial liquid volume %.3f cm3, memory %.0f MB\n", vol*DX*DX*DX/1000.0, NN*225.0/1e6);
}

// ---------------------------------------------------------------------------
static void save_state(const char *fn, double t) {
  FILE *fp = fopen(fn,"wb"); if (!fp) { fprintf(stderr,"cannot write %s\n",fn); return; }
  fwrite(&t,8,1,fp); fwrite(F,4,27*NN,fp); fwrite(FL,1,NN,fp); fwrite(PHI,4,NN,fp); fwrite(MS,4,NN,fp);
  fwrite(TYP,1,NN,fp); fwrite(BLK,4,NN,fp); fwrite(BSOL,1,NN,fp); fwrite(OSTAT,1,NN,fp);
  fclose(fp); printf("# saved %s (t=%.6f s)\n", fn, t);
}
static double load_state(const char *fn) {
  FILE *fp = fopen(fn,"rb"); if (!fp) { fprintf(stderr,"cannot read %s\n",fn); return -1; }
  double t = -1;
  if (fread(&t,8,1,fp)!=1) { fclose(fp); return -1; }
  if (fread(F,4,27*NN,fp)!=(size_t)27*NN || fread(FL,1,NN,fp)!=(size_t)NN ||
      fread(PHI,4,NN,fp)!=(size_t)NN || fread(MS,4,NN,fp)!=(size_t)NN ||
      fread(TYP,1,NN,fp)!=(size_t)NN || fread(BLK,4,NN,fp)!=(size_t)NN ||
      fread(BSOL,1,NN,fp)!=(size_t)NN || fread(OSTAT,1,NN,fp)!=(size_t)NN) { fclose(fp); return -1; }
  fclose(fp); printf("# resumed %s (t=%.6f s)\n", fn, t); return t;
}

// ---------------------------------------------------------------------------
// signed distance of the blade rotated by ca=cos(angle), sa=sin(angle)
static inline float blade_sd(double x, double y, double z, double ca, double sa) {
  double x0 = x*ca - z*sa, z0 = x*sa + z*ca;
  double fx = (x0 - RORG[0])/RH, fy = (y - RORG[1])/RH, fz = (z0 - RORG[2])/RH;
  if (fx < 0 || fy < 0 || fz < 0 || fx >= RX-1 || fy >= RY-1 || fz >= RZ-1) return 9.f;
  int ix = (int)fx, iy = (int)fy, iz = (int)fz;
  double wx = fx-ix, wy = fy-iy, wz = fz-iz;
  const float *p0 = &RSDF[((long)iz*RY + iy)*RX + ix];
  const float *p1 = p0 + (long)RX*RY;
  float a = (float)((1-wy)*((1-wx)*p0[0] + wx*p0[1]) + wy*((1-wx)*p0[RX] + wx*p0[RX+1]));
  float b = (float)((1-wy)*((1-wx)*p1[0] + wx*p1[1]) + wy*((1-wx)*p1[RX] + wx*p1[RX+1]));
  return (float)((1-wz)*a + wz*b);
}

static void setup_box() {
  double ylo = 4.0, yhi = 18.0, rmax = std::min((RX-2)*RH*0.5, 31.2);
  B0[0] = NX; B0[1] = NY; B0[2] = NZ; B1[0] = -1; B1[1] = -1; B1[2] = -1;
  for (int k = 0; k < NZ; k++) { double z = ORG[2]+k*DX;
    for (int j = 0; j < NY; j++) { double y = ORG[1]+j*DX; if (y < ylo || y > yhi) continue;
      for (int i = 0; i < NX; i++) { double x = ORG[0]+i*DX;
        if (x*x+z*z > rmax*rmax) continue;
        B0[0]=std::min(B0[0],i); B1[0]=std::max(B1[0],i);
        B0[1]=std::min(B0[1],j); B1[1]=std::max(B1[1],j);
        B0[2]=std::min(B0[2],k); B1[2]=std::max(B1[2],k);
      } } }
  int nxyz[3] = {NX,NY,NZ};
  for (int d = 0; d < 3; d++) { B0[d] = std::max(1, B0[d]-1); B1[d] = std::min(nxyz[d]-2, B1[d]+1); BN[d] = B1[d]-B0[d]+1; }
  BIDX.resize((size_t)BN[0]*BN[1]*BN[2]); BSD.resize(BIDX.size());
  for (int k = B0[2]; k <= B1[2]; k++) for (int j = B0[1]; j <= B1[1]; j++)
    for (int i = B0[0]; i <= B1[0]; i++) BIDX[LID(i-B0[0], j-B0[1], k-B0[2])] = ID(i,j,k);
  printf("# blade box x[%d..%d] y[%d..%d] z[%d..%d] = %ld points\n",
         B0[0],B1[0],B0[1],B1[1],B0[2],B1[2],(long)BIDX.size());
}

// ---------------------------------------------------------------------------
// the blade is carried as a thin sheet: a cell is solid only if it is fully
// inside the blade solid (all corners inside), everything else is handled by
// blocking the links that cross the blade surface
static double THICK = 1.0;
static void update_blade(double angle, int first) {
  double ca = cos(angle), sa = sin(angle);
  for (int k = B0[2]; k <= B1[2]; k++) { double z = ORG[2]+k*DX;
    for (int j = B0[1]; j <= B1[1]; j++) { double y = ORG[1]+j*DX;
      for (int i = B0[0]; i <= B1[0]; i++) {
        double x = ORG[0]+i*DX;
        BSD[LID(i-B0[0], j-B0[1], k-B0[2])] = blade_sd(x, y, z, ca, sa);
      } } }
  double lost = 0, gained = 0;
  if (SLD) for (int k = B0[2]; k <= B1[2]; k++) for (int j = B0[1]; j <= B1[1]; j++) for (int i = B0[0]; i <= B1[0]; i++) {
    long L = LID(i-B0[0], j-B0[1], k-B0[2]);
    long c = BIDX[L];
    if (OSTAT[c]) continue;
    float v = BSD[L];
    double thr = VOXEL ? 0.0 : -THICK;
    double HB = 0.15*DX;                 // hysteresis: stops the blade mask flickering
    BLK[c] = 0;
    if (first && !BSOL[c] && v >= thr && FL[c] == SOL) {      // coarse CAD cell of the thin blade -> fluid
      FL[c] = LIQ; TYP[c] = 0; PHI[c] = 1.f; MS[c] = 1.f; RHO[c] = 1.f;
      for (int d = 0; d < 27; d++) F[d*NN+c] = feq(d,1.0,0,0,0);
    }
    if ((BSOL[c] ? (v < thr + HB) : (v < thr - HB))) {
      if (FL[c] != SOL) {
        // the blade displaces this cell: hand its mass and momentum to the
        // neighbouring fluid cells instead of deleting it
        double m = (FL[c]==LIQ || FL[c]==IFC) ? PHI[c]*RHO[c] : 0.0;
        double px = RHO[c]*PHI[c]*UX[c], py = RHO[c]*PHI[c]*UY[c], pz = RHO[c]*PHI[c]*UZ[c];
        int cnt = 0;
        for (int d = 1; d < 27; d++) { long s = c + OFF[d]; uint8_t fs = FL[s];
          if (fs == LIQ || fs == IFC) cnt++; }
        if (cnt) for (int d = 1; d < 27; d++) { long s = c + OFF[d]; uint8_t fs = FL[s];
          if (fs != LIQ && fs != IFC) continue;
          MS[s] += (float)(m/cnt); }
        lost += m;
        double rx = ORG[0]+i*DX, rz = ORG[2]+k*DX;
        tqsweep += (rx*pz - rz*px);          // momentum handed to the blade
        FL[c] = SOL; BSOL[c] = 1;
        for (int d = 0; d < 27; d++) F[d*NN+c] = 0.f;
      }
      TYP[c] = 1;
    } else if (BSOL[c]) {
      // the blade leaves this cell: refill it from the surrounding fluid, so no
      // angular momentum is created for free
      double vx = 0, vy = 0, vz = 0, wsum = 0;
      for (int d = 1; d < 27; d++) {
        long s2 = c + OFF[d]; uint8_t fs2 = FL[s2];
        if (fs2 != LIQ && fs2 != IFC) continue;
        double w2 = 1.0/std::sqrt((double)(EX[d]*EX[d]+EY[d]*EY[d]+EZ[d]*EZ[d]));
        vx += w2*UX[s2]; vy += w2*UY[s2]; vz += w2*UZ[s2]; wsum += w2;
      }
      if (wsum > 0) { vx /= wsum; vy /= wsum; vz /= wsum; } else { vx = vy = vz = 0; }
      FL[c] = LIQ; TYP[c] = 0; BSOL[c] = 0;
      PHI[c] = 1.f; MS[c] = 1.f; RHO[c] = 1.f;
      UX[c] = (float)vx; UY[c] = (float)vy; UZ[c] = (float)vz;
      for (int d = 0; d < 27; d++) F[d*NN+c] = feq(d,1.0,vx,vy,vz);
      gained += 1.0;
    }
  }
  if (SHEET && !VOXEL) for (int k = B0[2]+1; k < B1[2]; k++) for (int j = B0[1]+1; j < B1[1]; j++) for (int i = B0[0]+1; i < B1[0]; i++) {
    long L = LID(i-B0[0], j-B0[1], k-B0[2]);
    long c = BIDX[L];
    if (FL[c] == SOL || FL[c] == GAS) continue;
    bool pos = BSD[L] >= 0.f;
    uint32_t bits = 0;
    for (int d = 1; d < 27; d++) {
      int ii = i-B0[0]+EX[d], jj = j-B0[1]+EY[d], kk = k-B0[2]+EZ[d];
      long LL = LID(ii,jj,kk);
      long s = BIDX[LL];
      if (FL[s] == SOL || FL[s] == GAS) continue;
      if ((BSD[LL] >= 0.f) != pos) { bits |= (1u<<d); BLK[s] |= (1u<<OPP[d]); }
    }
    BLK[c] |= bits;
  }
  g_mass_out += lost*DX*DX*DX/1000.0; g_mass_in += gained*DX*DX*DX/1000.0;
  g_sweep = tqsweep; tqsweep = 0;
}

// ---------------------------------------------------------------------------
static void moments(double &ke, double &umax) {
  double KE = 0, um = 0;
  #pragma omp parallel for schedule(static) reduction(+:KE) reduction(max:um)
  for (int k = 0; k < NZ; k++) for (int j = 0; j < NY; j++) {
    long c = ID(0,j,k);
    for (int i = 0; i < NX; i++, c++) {
      if (FL[c]==SOL || FL[c]==GAS) { RHO[c]=1.f; UX[c]=UY[c]=UZ[c]=0.f; continue; }
      double r=0, mx=0, my=0, mz=0;
      for (int q = 0; q < 27; q++) { double v = F[q*NN+c]; r += v; mx += EX[q]*v; my += EY[q]*v; mz += EZ[q]*v; }
      if (r < 1e-4) r = 1e-4;
      double ux = mx/r, uy = my/r, uz = mz/r;
      RHO[c]=r; UX[c]=ux; UY[c]=uy; UZ[c]=uz;
      if (FL[c]==IFC) { double ph = MS[c]/r; if (ph < 0) ph = 0; PHI[c] = (float)ph; }
      double u2 = ux*ux+uy*uy+uz*uz;
      KE += 0.5*r*u2*PHI[c];
      if (u2 > um) um = u2;
    }
  }
  ke = KE; umax = sqrt(um);
}

// ---------------------------------------------------------------------------
static void sgs() {
  double nul = NU*DT/(DX*DX*1e-6);
  double lmax = 20*nul + 1e-4;
  double csm2 = CSM*CSM;
  double omcap = 1.99;
  double om0 = std::min(1.0/(3.0*nul+0.5), omcap);
  long nyz = (long)NX*NY;
  #pragma omp parallel for schedule(static)
  for (int k = 0; k < NZ; k++) for (int j = 0; j < NY; j++) {
    long c = ID(0,j,k);
    for (int i = 0; i < NX; i++, c++) {
      if (FL[c]==SOL || FL[c]==GAS) { OMG[c]=1.9f; continue; }
      if (csm2 <= 0) { OMG[c] = (float)om0; continue; }
      if (i==0||j==0||k==0||i==NX-1||j==NY-1||k==NZ-1) { OMG[c]=(float)om0; continue; }
      // zero gradient where the neighbour is solid
      double ux0 = UX[c], uy0 = UY[c], uz0 = UZ[c];
      double xp[3], xm[3], yp[3], ym[3], zp[3], zm[3];
      const double *nb[6] = {nullptr};
      double sx[6][3];
      for (int q = 0; q < 6; q++) {
        long off = (q==0)?1:(q==1)?-1:(q==2)?NX:(q==3)?-NX:(q==4)?nyz:-nyz;
        long s = c + off;
        if (FL[s]==SOL) { sx[q][0]=ux0; sx[q][1]=uy0; sx[q][2]=uz0; }
        else { sx[q][0]=UX[s]; sx[q][1]=UY[s]; sx[q][2]=UZ[s]; }
      }
      (void)nb; (void)xp; (void)xm; (void)yp; (void)ym; (void)zp; (void)zm;
      double uxx=(sx[0][0]-sx[1][0])*0.5, uxy=(sx[2][0]-sx[3][0])*0.5, uxz=(sx[4][0]-sx[5][0])*0.5;
      double uyx=(sx[0][1]-sx[1][1])*0.5, uyy=(sx[2][1]-sx[3][1])*0.5, uyz=(sx[4][1]-sx[5][1])*0.5;
      double uzx=(sx[0][2]-sx[1][2])*0.5, uzy=(sx[2][2]-sx[3][2])*0.5, uzz=(sx[4][2]-sx[5][2])*0.5;
      double S3 = 0.5*(uxy+uyx), S4 = 0.5*(uxz+uzx), S5 = 0.5*(uyz+uzy);
      double s2 = 2*(uxx*uxx + uyy*uyy + uzz*uzz) + 4*(S3*S3 + S4*S4 + S5*S5);
      double nut = csm2*sqrt(s2);
      if (nut > lmax) nut = lmax;
      if (!(nut >= 0)) nut = lmax;
      double om = 1.0/(3.0*(nul+nut)+0.5);
      if (om > omcap) om = omcap;
      OMG[c] = (float)om;
    }
  }
}

// ---------------------------------------------------------------------------
static void collide() {
  #pragma omp parallel for schedule(static)
  for (int k = 0; k < NZ; k++) for (int j = 0; j < NY; j++) {
    long c = ID(0,j,k);
    for (int i = 0; i < NX; i++, c++) {
      uint8_t f0 = FL[c];
      if (f0==SOL || f0==GAS) continue;
      double r = RHO[c]; if (r < 0.2) r = 0.2;
      double ux = UX[c], uy = UY[c], uz = UZ[c], om = OMG[c];
      for (int d = 0; d < 27; d++) {
        float v = F[d*NN+c];
        // body force g points along -y (gravity down): F_i = -3 w_i rho (e_i . g_f) with g_f = GLAT * y_hat
        F[d*NN+c] = (float)(v - om*(v - feq(d, r, ux, uy, uz)) - 3.0*WT[d]*r*EY[d]*GLAT);
      }
    }
  }
}

// ---------------------------------------------------------------------------
static void stream() {
  double tq = 0, tqs = 0;
  #pragma omp parallel for schedule(static) reduction(+:tq,tqs)
  for (int k = 0; k < NZ; k++) for (int j = 0; j < NY; j++) {
    long c = ID(0,j,k);
    for (int i = 0; i < NX; i++, c++) {
      uint8_t fc = FL[c];
      if (fc==SOL || fc==GAS) { for (int d = 0; d < 27; d++) G[d*NN+c] = 0.f; continue; }
      double x = ORG[0] + i*DX, z = ORG[2] + k*DX;
      uint32_t blk = BLK[c];
      for (int d = 0; d < 27; d++) {
        if (d == 13) continue;
        int sxx = i - EX[d], syy = j - EY[d], szz = k - EZ[d];
        if (sxx<0||syy<0||szz<0||sxx>=NX||syy>=NY||szz>=NZ) { G[d*NN+c] = F[d*NN+c]; continue; }
        long s = c - OFF[d];
        uint8_t fs = FL[s];
        float v;
        if (fs == SOL || (blk & (1u<<OPP[d]))) {
          int ty = (fs == SOL) ? TYP[s] : BLKINJ;
          double vx, vz; wallvel(x - 0.5*EX[d]*DX, z - 0.5*EZ[d]*DX, ty, vx, vz);
          float fout = F[OPP[d]*NN + c];
          if (ty) {
            // two standard moving-wall conditions: Latt & Chopard equilibrium
            // wall (wbc=1) or the plain momentum-injecting bounce-back (wbc=0)
            double r = RHO[c];
            if (WBC) v = feq(d, r, vx, 0, vz) + fout - feq(OPP[d], r, UX[c], UY[c], UZ[c]);
            else     v = fout + (float)(6.0*WT[d]*r*(EX[d]*vx + EZ[d]*vz));
            double rx = x - 0.5*EX[d]*DX, rz = z - 0.5*EZ[d]*DX;
            double p0 = (double)fout + (double)v;
            double tt = (rx*EZ[d] - rz*EX[d])*p0;
            if (ty == 1) tq += tt; else tqs += tt;
          } else {
            v = fout;
            double rx = x - 0.5*EX[d]*DX, rz = z - 0.5*EZ[d]*DX;
            double p0 = 2.0*(double)fout;
            tqs += (rx*EZ[d] - rz*EX[d])*p0;
          }
        } else if (fs == GAS) {
          v = feq(d,1.0,UX[c],UY[c],UZ[c]) + feq(OPP[d],1.0,UX[c],UY[c],UZ[c]) - F[OPP[d]*NN + c];
        } else {
          v = F[d*NN + s];
        }
        G[d*NN+c] = v;
      }
      G[13*NN+c] = F[13*NN+c];
    }
  }
  g_torque = tq; g_torque2 = tqs;
}

// ---------------------------------------------------------------------------
static void interfaces() {
  long bad = 0, nifc = 0;
  #pragma omp parallel for schedule(static) reduction(+:bad,nifc)
  for (int k = 0; k < NZ; k++) for (int j = 0; j < NY; j++) {
    long c = ID(0,j,k);
    for (int i = 0; i < NX; i++, c++) {
      if (FL[c] != IFC) { DMM[c] = 0.f; continue; }
      if (!std::isfinite(PHI[c]) || PHI[c] > 1.5f || PHI[c] < -0.5f) PHI[c] = 0.5f;
      nifc++;
      double dm = 0; float pc = PHI[c];
      uint32_t blk = BLK[c];
      for (int d = 0; d < 27; d++) {
        if (d == 13 || (blk & (1u<<d))) continue;
        long s = c + OFF[d];
        uint8_t fs = FL[s];
        if (fs==GAS || fs==SOL) continue;
        if (BLK[s] & (1u<<OPP[d])) continue;
        double C = (fs == LIQ) ? 1.0 : 0.5*((double)pc + PHI[s]);
        dm += C*((double)G[OPP[d]*NN + c] - (double)G[d*NN + s]);
      }
      if (!std::isfinite(dm)) { bad++; dm = 0; }
      DMM[c] = (float)dm;
    }
  }
  memcpy(NFL, FL, NN);
  double vol = 0; long nliq = 0;
  for (long c = 0; c < NN; c++) {
    if (FL[c] == LIQ) { nliq++; continue; }
    if (FL[c] != IFC) continue;
    double r = RHO[c]; if (r < 1e-4) r = 1e-4;
    MS[c] += DMM[c];
    double ph = MS[c]/r;
    if (ph > 1.2) ph = 1.2; if (ph < -0.2) ph = -0.2;
    PHI[c] = (float)ph; vol += ph;
    if (ph > 1.0 + 1e-3) { NFL[c] = LIQ; PHI[c] = 1.f; MS[c] = (float)r; }
    else if (ph < -1e-3) { NFL[c] = GAS; PHI[c] = 0.f; MS[c] = 0.f; }
  }
  for (long c = 0; c < NN; c++) {
    uint8_t f0 = NFL[c];
    if (f0 != LIQ && f0 != GAS) continue;
    uint32_t blk = BLK[c];
    for (int d = 0; d < 27; d++) {
      if (d == 13 || (blk & (1u<<d))) continue;
      long s = c + OFF[d];
      if (NFL[s] != ((f0 == LIQ) ? GAS : LIQ)) continue;
      NFL[s] = IFC;
      if (f0 == LIQ) { PHI[s] = 0.f; MS[s] = 0.f; }
      else { PHI[s] = 1.f; MS[s] = RHO[s]; }
      for (int q = 0; q < 27; q++) F[q*NN+s] = feq(q,1.0,0,0,0);
    }
  }
  memcpy(FL, NFL, NN);
  g_vol = vol;
  if (VCORR > 0) {
    static long cnt = 0;
    if ((++cnt % 10) == 0) {
      double target = V0;
      double tot = (double)nliq + vol;
      if (tot > 1e-9) {
        double scale = target/tot;
        if (scale > 1.0002 || scale < 0.9998) {
          for (long c = 0; c < NN; c++) if (FL[c]==IFC) {
            double r = RHO[c]; if (r < 1e-4) r = 1e-4;
            MS[c] = (float)(MS[c]*scale); PHI[c] = (float)(PHI[c]*scale);
          }
        }
      }
    }
  }
  if (bad) printf("# warn: %ld non-finite interface mass updates\n", bad);
}

// ---------------------------------------------------------------------------
static void dbg(const char *what, long step) {
  for (long c = 0; c < NN; c++) {
    bool bad = false;
    for (int d = 0; d < 27; d++) { float v = F[d*NN+c]; if (!std::isfinite(v)) { bad = true; break; } }
    if (!bad) { float v = RHO[c]; if (!std::isfinite(v)) bad = true; }
    if (bad) {
      long x = c % NX, y = (c/NX)%NY, z = c/((long)NX*NY);
      printf("# DBG step %ld phase %s: cell (%ld,%ld,%ld) flag %d typ %d blk %08x rho %g u (%g %g %g) phi %g ms %g\n",
             step, what, x, y, z, FL[c], TYP[c], BLK[c], RHO[c], UX[c], UY[c], UZ[c], PHI[c], MS[c]);
      for (int d = 0; d < 27; d++) if (!std::isfinite(F[d*NN+c])) printf("#   dir %d = %g\n", d, F[d*NN+c]);
      return;
    }
  }
}
static void snapshot(const char *base, long step, double t, double angleDeg) {
  char fn[512]; snprintf(fn, sizeof fn, "%s_%06ld.bin", base, step);
  FILE *fp = fopen(fn,"wb"); if (!fp) return;
  int32_t hd[4] = {NX,NY,NZ,0}; double hh[6] = {t, angleDeg, DX, ORG[0], ORG[1], ORG[2]};
  fwrite("SNAP01\0\0",1,8,fp); fwrite(hd,4,4,fp); fwrite(hh,8,6,fp);
  fwrite(UX,4,NN,fp); fwrite(UY,4,NN,fp); fwrite(UZ,4,NN,fp); fwrite(RHO,4,NN,fp);
  fwrite(PHI,4,NN,fp); fwrite(FL,1,NN,fp); fclose(fp);
  printf("# snapshot %s (t=%.6f, angle %.2f deg)\n", fn, t, angleDeg);
}

// ---------------------------------------------------------------------------
int main(int argc, char **argv) {
  if (argc < 2) { fprintf(stderr,"usage: fslbm case.bin key=value ...\n"); return 1; }
  std::vector<std::pair<std::string,std::string>> kv;
  for (int a = 2; a < argc; a++) { std::string s = argv[a]; size_t e = s.find('=');
    if (e != std::string::npos) kv.push_back({s.substr(0,e), s.substr(e+1)}); }
  auto gets = [&](const char *k, const std::string &d) { std::string kk = k;
    for (auto &p : kv) if (p.first == kk) return p.second; return d; };
  auto getd = [&](const char *k, double d) { std::string s = gets(k, std::to_string(d)); return atof(s.c_str()); };
  OMEGA = getd("omega", OMEGA); NU = getd("nu", 1.0)*1e-6; CSM = getd("cs", CSM); GRAV = getd("g", GRAV);
  VTIP = getd("vtip", VTIP); NSTEPS = (long)getd("steps",(double)NSTEPS);
  T0 = getd("t0", 0.0); LOGN = (int)getd("log",(double)LOGN); RTIP = getd("rtip", RTIP);
  BLADE_ON = (int)getd("blade",1); DBG = (int)getd("dbg",0); SHEET = (int)getd("sheet",1); SLD = (int)getd("sld",1); BLKINJ = (int)getd("blkinj",1); VOXEL = (int)getd("voxel",0); WBC = (int)getd("wbc",1); USCL = getd("uscl",1.0);
  std::string nm = gets("name","run"); NAME = strdup(nm.c_str());
  { std::string s = gets("snap",""); size_t p = 0;
    while (p < s.size()) { size_t q = s.find(',',p); if (q == std::string::npos) q = s.size();
      if (q > p) SNAPS.push_back(atol(s.substr(p,q-p).c_str())); p = q+1; } }
  std::string rs = gets("restart",""), sv = gets("save","");

  load_case(argv[1]);
  DT = VTIP*(DX*1e-3)/(OMEGA*RTIP*1e-3);
  GLAT = GRAV*DT*DT/(DX*1e-3);
  VSCL = DT/DX;
  printf("# omega=%.4f rad/s (%.1f rpm), dt=%.6e s (%.3f deg/step), nu=%.3e m2/s, cs=%.3f, threads=%d\n",
         OMEGA, OMEGA*60/(2*M_PI), DT, OMEGA*DT*180/M_PI, NU, CSM, omp_get_max_threads());
  double t = T0, t_start = T0, angle = t*OMEGA;
  if (!rs.empty()) { double tt = load_state(rs.c_str()); if (tt >= 0) { T0 = tt; t = tt; t_start = tt; angle = t*OMEGA; } }

  setup_box();
  // classify original static solids, then put the blade in place
  {
    double ca = cos(angle), sa = sin(angle);
    THICK = 0.87*DX;
    // solid cells of the case file that the thin blade sheet does not cover are
    // static geometry (shaft, boss) and must never be opened by the blade
    for (int k = B0[2]; k <= B1[2]; k++) { double z = ORG[2]+k*DX;
      for (int j = B0[1]; j <= B1[1]; j++) { double y = ORG[1]+j*DX;
        for (int i = B0[0]; i <= B1[0]; i++) {
          long c = ID(i,j,k);
          if (FL[c] != SOL) continue;
          if (blade_sd(ORG[0]+i*DX, y, z, ca, sa) >= -THICK) OSTAT[c] = 1;
        } } }
    if (BLADE_ON) update_blade(angle, 1);
    long ns = 0, nst = 0, nbs = 0; for (long c = 0; c < NN; c++) { if (FL[c]==SOL) ns++; if (OSTAT[c]) nst++; if (BSOL[c]) nbs++; }
    long nblk = 0; for (long c = 0; c < NN; c++) if (BLK[c]) nblk++;
    printf("# solid cells %ld (static %ld, blade voxels %ld), blocked blade links %ld, %.1f%% solid\n", ns, nst, nbs, nblk, 100.0*ns/NN);
  }
  { // blocked-link histogram
    int hist[28] = {0}; long nb2 = 0;
    for (long c = 0; c < NN; c++) { uint32_t v = BLK[c]; if (!v) continue; int k2 = 0; while (v) { k2 += v&1; v >>= 1; } hist[k2]++; nb2++; }
    printf("# blocked links per cell:"); for (int q = 1; q < 28; q++) if (hist[q]) printf(" %d:%d", q, hist[q]); printf("\n");
    long nfull = 0; for (long c = 0; c < NN; c++) { uint32_t v = BLK[c] & 0x3ffffffu; int k2 = 0; while (v) { k2 += v&1; v >>= 1; } if (k2 == 26) nfull++; }
    printf("# fully isolated fluid cells: %ld\n", nfull);
  }
  { double vv = 0; long nl = 0, ni = 0;
    for (long c = 0; c < NN; c++) { if (FL[c]==LIQ) nl++; else if (FL[c]==IFC) { ni++; vv += PHI[c]; } }
    V0 = (double)nl + vv;
    printf("# liquid volume after blade setup: %.3f cm3 (%ld liq, %ld iface cells)\n", V0*DX*DX*DX/1000.0, nl, ni); }
  printf("#    step        t(s)    rev      ke(mJ)  umax(m/s)   vol(cm3)   torque(Nm)  power(W)   ms/step\n");
  auto T0c = std::chrono::steady_clock::now();

  for (long step = 1; step <= NSTEPS; step++) {
    double ke, umax;
    moments(ke, umax); if (DBG) dbg("moments", step);
    sgs(); collide(); if (DBG) dbg("collide", step);
    stream(); if (DBG) dbg("stream", step);
    interfaces(); std::swap(F, G); if (DBG) dbg("iface+swap", step);
    t = t_start + step*DT;
    angle = t*OMEGA;
    if (BLADE_ON) update_blade(angle, 0);
    if (step % LOGN == 0) {
      double tq_si = (g_torque + g_sweep)*1000.0*pow(DX*1e-3,5)/(DT*DT);
      double pw = -tq_si*OMEGA;
      double ke_si = ke*1000.0*pow(DX*1e-3,3)*pow(DX*1e-3/DT,2);
      double rmin = 1e9, rmax2 = -1e9, umaxl = 0;
      for (long c = 0; c < NN; c++) if (FL[c]==LIQ || FL[c]==IFC) { double v = RHO[c]; if (v < rmin) rmin = v; if (v > rmax2) rmax2 = v; }
      long nl = 0, ni = 0; double vi = 0;
      for (long c = 0; c < NN; c++) { if (FL[c]==LIQ) nl++; else if (FL[c]==IFC) { ni++; vi += PHI[c]; } }
      auto now = std::chrono::steady_clock::now();
      double el = std::chrono::duration<double>(now-T0c).count();
      printf("%8ld %11.6f %6.2f %11.4f %9.4f %10.3f %12.5f %9.2f %8.2f   ifc=%ld\n",
             step, t, t*OMEGA/(2*M_PI), ke_si*1e3, umax*DX*1e-3/DT, (nl+vi)*DX*DX*DX/1000.0, tq_si, pw, el/step*1000, ni);
      double L = 0;
      for (long c = 0; c < NN; c++) if (FL[c]==LIQ || FL[c]==IFC) {
        long i2 = c % NX, k2 = c/((long)NX*NY);
        double xx = ORG[0]+i2*DX, zz = ORG[2]+k2*DX;
        L += RHO[c]*PHI[c]*(xx*UZ[c] - zz*UX[c]);            // mm * lattice velocity
      }
      L = L*1e-3*pow(DX*1e-3,3)*(DX*1e-3/DT)*1000.0;         // kg m^2/s
      double tqs_si = g_torque2*1000.0*pow(DX*1e-3,5)/(DT*DT);
      printf("#   rho[%.4f %.4f]  torque rotor %.4f Nm  static walls %.4f Nm  L_y %.6f kg m2/s  mass lost %.4f gained %.4f cm3\n",
             rmin, rmax2, tq_si, tqs_si, L, g_mass_out, g_mass_in);
      fflush(stdout);
    }
    for (long s : SNAPS) if (s == step) snapshot(NAME, step, t, angle*180/M_PI);
  }
  if (!sv.empty()) save_state(sv.c_str(), t);
  double el = std::chrono::duration<double>(std::chrono::steady_clock::now()-T0c).count();
  printf("# done: %.3f ms/step, mass lost %.4f cm3 gained %.4f cm3\n", el/NSTEPS*1000, g_mass_out, g_mass_in);
  return 0;
}
