// HingeBrace2 (see header). Mirrors deliver/smooth/hb2.py, with springback applied at commit (as HingeBrace).
#include "HingeBrace2Material.h"
#include <elementAPI.h>
#include <OPS_Globals.h>
#include <cmath>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
void *OPS_HingeBrace2Material()
{
  if (OPS_GetNumRemainingInputArgs() != 14) { opserr << "WARNING HingeBrace2 tag E A I Z Fy LH Py kL e0overL mf gamma s2 a1\n"; return 0; }
  int tag; int one = 1; if (OPS_GetIntInput(&one, &tag) < 0) return 0;
  double d[13]; int n = 13; if (OPS_GetDoubleInput(&n, d) < 0) return 0;
  return new HingeBrace2Material(tag, d[0], d[1], d[2], d[3], d[4], d[5], d[6], d[7], d[8], d[9], d[10], d[11], d[12]);
}
HingeBrace2Material::HingeBrace2Material(int tag, double e, double a, double i, double z, double fy, double lh, double py, double kl, double e0, double m, double g, double S2, double A1)
  : UniaxialMaterial(tag, 99045), E(e), A(a), I(i), Z(z), Fy(fy), LH(lh), Py(py), kL(kl), e0r(e0), mf(m), gam(g), s2(S2), a1(A1)
{
  L = kL*LH; K0 = E*A/LH; Mp = mf*Z*Fy; Pn = Fy*A; th0 = 4.0*e0r;
  k0 = 0.8*M_PI*M_PI*E*I/(4.0*L); kk[0] = (1.0 - s2)*k0; kk[1] = s2*k0; aa[0] = a1; aa[1] = 1.0 - a1;
  this->revertToStart();
}
HingeBrace2Material::HingeBrace2Material() : UniaxialMaterial(0, 99045), E(0), A(0), I(0), Z(0), Fy(0), LH(1), Py(1), kL(1), e0r(0), mf(1), gam(0), s2(0), a1(1)
{ L = 1; K0 = 1; Mp = 1; Pn = 1; th0 = 0; k0 = 1; kk[0] = 1; kk[1] = 0; aa[0] = 1; aa[1] = 0; this->revertToStart(); }
double HingeBrace2Material::tau(double P) { if (P >= 0.0) return 1.0; double q = -P/Pn; if (q <= 0.5) return 1.0; double t = 4.0*q*(1.0 - q); return t < 1e-6 ? 1e-6 : t; }
double HingeBrace2Material::Mpc(double P) { double r = 1.0 - (P/Py)*(P/Py); if (r < 1.0e-4) r = 1.0e-4; return Mp*r; }
double HingeBrace2Material::Mof(double th, double P, const double *thp)
{
  double ph = th - th0, t = tau(P), c = Mpc(P), M = 0.0;
  for (int i = 0; i < 2; i++) { double m = kk[i]*t*(ph - thp[i]), cap = aa[i]*c; if (m > cap) m = cap; if (m < -cap) m = -cap; M += m; }
  return M;
}
void HingeBrace2Material::stateAt(double th, const double *thp, double &P, double &M)
{
  double a = th*L/4.0, lo = -Py, hi = Py;
  if (lo*a + Mof(th, lo, thp) > 0.0) P = lo;
  else if (hi*a + Mof(th, hi, thp) < 0.0) P = hi;
  else { for (int k = 0; k < 60; k++) { double m = 0.5*(lo + hi); if (m*a + Mof(th, m, thp) > 0.0) hi = m; else lo = m; } P = 0.5*(lo + hi); }
  M = Mof(th, P, thp);
}
double HingeBrace2Material::deltaAt(double th, const double *thp, double dp, double &P, double &M) { stateAt(th, thp, P, M); return P/K0 + dp - (th*th - th0*th0)*L/8.0; }
void HingeBrace2Material::commitSprings(double th, double P, const double *thp, double *out)
{
  double ph = th - th0, t = tau(P), c = Mpc(P);
  for (int i = 0; i < 2; i++) {
    out[i] = thp[i]; double el = kk[i]*t*(ph - thp[i]), cap = aa[i]*c;
    if (kk[i] > 0.0 && fabs(el) > cap*(1.0 + 1e-12)) out[i] = ph - (el > 0 ? 1.0 : -1.0)*cap/(kk[i]*t);
    if (th0 + out[i] < 1.0e-6) out[i] = 1.0e-6 - th0;
  }
}
void HingeBrace2Material::solve(double d, const double *thp, double dp, double &P, double *thpN, double &dpN)
{
  double lo = 1.0e-9, hi = 1.5, M, Plo, Mlo; dpN = dp;
  deltaAt(lo, thp, dp, Plo, Mlo);
  if (Plo >= Py*(1.0 - 1.0e-6)) {
    double a = lo, b = hi, Pm, Mm;
    for (int k = 0; k < 100; k++) { double m = sqrt(a*b); stateAt(m, thp, Pm, Mm); if (Pm > Py*(1.0 - 1.0e-6)) a = m; else b = m; }
    double thy = sqrt(a*b), Py_, My_; double dy = deltaAt(thy, thp, dp, Py_, My_);
    if (d >= dy) { dpN = dp + d - dy; P = Py; commitSprings(thy, Py, thp, thpN); return; }
  }
  double a = lo, b = hi, Pm;
  for (int k = 0; k < 100; k++) { double m = sqrt(a*b); if (deltaAt(m, thp, dp, Pm, M) > d) a = m; else b = m; if (b/a < 1.0 + 1.0e-12) break; }
  double th = sqrt(a*b); deltaAt(th, thp, dp, P, M); if (P > Py) P = Py;
  commitSprings(th, P, thp, thpN);
}
int HingeBrace2Material::setTrialStrain(double strain, double rate)
{
  Tstrain = strain; solve(strain, Cthp, Cdp, TP, Tthp, Tdp);
  double h = 1.0e-7*(Py/K0), P1, P2, t1[2], t2[2], d1, d2;
  solve(strain + h, Cthp, Cdp, P2, t2, d2); solve(strain - h, Cthp, Cdp, P1, t1, d1);
  Ttan = (P2 - P1)/(2.0*h); if (!(Ttan == Ttan)) Ttan = K0; if (fabs(Ttan) < 1.0e-6*K0) Ttan = (Ttan >= 0 ? 1.0e-6 : -1.0e-6)*K0;
  double w0 = kk[0]/k0, w1 = kk[1]/k0, ksf = th0 + w0*Tthp[0] + w1*Tthp[1]; Tkmax = Ckmax > ksf ? Ckmax : ksf;
  return 0;
}
int HingeBrace2Material::commitState(void)
{
  if (gam > 0.0 && CP > 0.0 && TP <= 0.0) {                  // converged step unloaded from tension through zero force: springback
    double w0 = kk[0]/k0, w1 = kk[1]/k0, k = th0 + w0*Cthp[0] + w1*Cthp[1], kn = gam*Ckmax;
    if (kn > k) {
      double tp[2] = {Cthp[0] + (kn - k), Cthp[1] + (kn - k)}, dp0 = Cdp + (kn*kn - k*k)*L/8.0;
      solve(Tstrain, tp, dp0, TP, Tthp, Tdp);
      double ksf = th0 + w0*Tthp[0] + w1*Tthp[1]; Tkmax = Ckmax > ksf ? Ckmax : ksf;
    }
  }
  Cthp[0] = Tthp[0]; Cthp[1] = Tthp[1]; Cdp = Tdp; Ckmax = Tkmax; Cstrain = Tstrain; CP = TP; return 0;
}
int HingeBrace2Material::revertToLastCommit(void) { Tthp[0] = Cthp[0]; Tthp[1] = Cthp[1]; Tdp = Cdp; Tkmax = Ckmax; Tstrain = Cstrain; TP = CP; return 0; }
int HingeBrace2Material::revertToStart(void)
{ Cthp[0] = Cthp[1] = Tthp[0] = Tthp[1] = 0.0; Cdp = Tdp = 0.0; Ckmax = Tkmax = th0; Cstrain = Tstrain = 0.0; CP = TP = 0.0; Ttan = K0; return 0; }
UniaxialMaterial *HingeBrace2Material::getCopy(void) { return new HingeBrace2Material(this->getTag(), E, A, I, Z, Fy, LH, Py, kL, e0r, mf, gam, s2, a1); }
void HingeBrace2Material::Print(OPS_Stream &s, int) { s << "HingeBrace2 tag: " << this->getTag() << endln; }
