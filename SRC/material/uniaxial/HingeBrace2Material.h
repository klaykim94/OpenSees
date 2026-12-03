// HingeBrace2: HingeBrace (AISC Direct Analysis, springback at commit) with a SMOOTH plastic hinge:
//   two parallel elastic-plastic rotational springs: stiffness (1-s2) k and s2 k, capacities a1 Mpc(P) and (1-a1) Mpc(P),
//   k = 0.8 tau_b(P) pi^2 EI/(4L), Mpc = mf Mp (1-(P/Py)^2). First yield at a1/(1-s2) Mpc (section S/Z), full Mpc later (section M-phi).
// Syntax: uniaxialMaterial HingeBrace2 tag E A I Z Fy LH Py kL e0overL mf gamma s2 a1
#ifndef HingeBrace2Material_h
#define HingeBrace2Material_h
#include <UniaxialMaterial.h>
class HingeBrace2Material : public UniaxialMaterial
{
  public:
    HingeBrace2Material(int tag, double E, double A, double I, double Z, double Fy, double LH, double Py, double kL, double e0r, double mf, double gam, double s2, double a1);
    HingeBrace2Material();
    ~HingeBrace2Material() {}
    const char *getClassType(void) const {return "HingeBrace2Material";};
    int setTrialStrain(double strain, double strainRate = 0.0);
    double getStrain(void) {return Tstrain;}
    double getStress(void) {return TP;}
    double getTangent(void) {return Ttan;}
    double getInitialTangent(void) {return K0;}
    int commitState(void);
    int revertToLastCommit(void);
    int revertToStart(void);
    UniaxialMaterial *getCopy(void);
    int sendSelf(int, Channel &) {return -1;}
    int recvSelf(int, Channel &, FEM_ObjectBroker &) {return -1;}
    void Print(OPS_Stream &s, int flag = 0);
  private:
    double E, A, I, Z, Fy, LH, Py, kL, e0r, mf, gam, s2, a1;
    double L, K0, Mp, k0, th0, Pn, kk[2], aa[2];
    double Cthp[2], Tthp[2], Cdp, Tdp, Ckmax, Tkmax, Cstrain, Tstrain, CP, TP, Ttan;
    double tau(double P);
    double Mpc(double P);
    double Mof(double th, double P, const double *thp);
    void stateAt(double th, const double *thp, double &P, double &M);
    double deltaAt(double th, const double *thp, double dp, double &P, double &M);
    void commitSprings(double th, double P, const double *thp, double *out);
    void solve(double d, const double *thp, double dp, double &P, double *thpN, double &dpN);
};
#endif
