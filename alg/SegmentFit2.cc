///////////////////////////////////////////////////////////////////////////////
// SegmentFit2: segment fit with R(u) = V*u + U*u^2, u = t - tau. See SegmentFit2.hh.
// fgDebugMode = 1: enables debug printouts, some printouts require specific
//                  fgDebugBits to be non-zero
// fgDebugBits[0] = 1 : printout from DisplaySegment
///////////////////////////////////////////////////////////////////////////////
#include <algorithm>
#include <cmath>
#include <format>
#include <iostream>

#include "TLine.h"
#include "TEllipse.h"

#include "daqana/alg/SegmentFit2.hh"

#include <limits>
#include <vector>


namespace {
  constexpr int    kMaxNewtonIter = 50;
  constexpr double kTauTolerance  = 1.e-10;   // ns
}

//-----------------------------------------------------------------------------
SegmentFit2::SegmentFit2(TrkSegment* Seg) : SegmentFitBase(Seg), fTauSeed(0.) {
  Init();
}

//-----------------------------------------------------------------------------
SegmentFit2::~SegmentFit2() {
}

//-----------------------------------------------------------------------------
int SegmentFit2::Init() {
  // seed for the tau solve: mean hit time of the good hits
  int    n(0);
  double st(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    st += pt->t;
    ++n;
  }
  fTauSeed = (n > 0) ? st/n : 0.;
  return 0;
}

//-----------------------------------------------------------------------------
int SegmentFit2::NGood() const {
  int n(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    if (fSegment->Hit(i)->IsGood() == 1) ++n;
  }
  return n;
}

//-----------------------------------------------------------------------------
double SegmentFit2::XMean() const {
  double sum(0);
  int    n(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    sum += pt->wx;
    ++n;
  }
  return (n > 0) ? sum/n : 0.;
}

//-----------------------------------------------------------------------------
double SegmentFit2::YMean() const {
  double sum(0);
  int    n(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    sum += pt->wy;
    ++n;
  }
  return (n > 0) ? sum/n : 0.;
}

//-----------------------------------------------------------------------------
double SegmentFit2::MeanR(double Tau) const {
  double sum(0);
  int    n(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    sum += pt->drs*RDrift(pt->t - Tau);
    ++n;
  }
  return (n > 0) ? sum/n : 0.;
}

//-----------------------------------------------------------------------------
double SegmentFit2::MeanRp(double Tau) const {
  double sum(0);
  int    n(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    sum += pt->drs*RDriftP(pt->t - Tau);
    ++n;
  }
  return (n > 0) ? sum/n : 0.;
}

//-----------------------------------------------------------------------------
// b(A,tau) from sum_i r_i = 0:  b = ybar - A*xbar + sqrt(1+A^2)*mean(s_i*R(u_i))
//-----------------------------------------------------------------------------
double SegmentFit2::B(double A, double Tau) const {
  return YMean() - A*XMean() + std::sqrt(1.+A*A)*MeanR(Tau);
}

//-----------------------------------------------------------------------------
// db/dA at fixed tau: -xbar + A/sqrt(1+A^2)*mean(s_i*R(u_i))
//-----------------------------------------------------------------------------
double SegmentFit2::BA(double A, double Tau) const {
  return -XMean() + A/std::sqrt(1.+A*A)*MeanR(Tau);
}

//-----------------------------------------------------------------------------
// db/dtau at fixed A: -sqrt(1+A^2)*mean(s_i*R'(u_i))
//-----------------------------------------------------------------------------
double SegmentFit2::BTau(double A, double Tau) const {
  return -std::sqrt(1.+A*A)*MeanRp(Tau);
}

//-----------------------------------------------------------------------------
// G = sum_i s_i*R'(u_i)*r_i ;  r_i = c*(A*x_i + b - y_i) - s_i*R(u_i), c = 1/sqrt(1+A^2)
//-----------------------------------------------------------------------------
double SegmentFit2::G(double A, double Tau) const {
  double c   = 1./std::sqrt(1.+A*A);
  double b   = B(A,Tau);
  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    double s  = pt->drs;
    double u  = pt->t - Tau;
    double r  = c*(A*pt->wx + b - pt->wy) - s*RDrift(u);
    sum      += s*RDriftP(u)*r;
  }
  return sum;
}

//-----------------------------------------------------------------------------
// dG/dtau = sum_i [ -2*U*s_i*r_i + s_i*R'_i*(c*db/dtau + s_i*R'_i) ]
//-----------------------------------------------------------------------------
double SegmentFit2::GTau(double A, double Tau) const {
  double c    = 1./std::sqrt(1.+A*A);
  double b    = B(A,Tau);
  double btau = BTau(A,Tau);
  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    double s  = pt->drs;
    double u  = pt->t - Tau;
    double rp = RDriftP(u);
    double r  = c*(A*pt->wx + b - pt->wy) - s*RDrift(u);
    sum      += -2.*SegmentHit::fgUDrift*s*r + s*rp*(c*btau + s*rp);
  }
  return sum;
}

//-----------------------------------------------------------------------------
// dG/dA at fixed tau: sum_i s_i*R'_i * dr_i/dA|tau
//   dr_i/dA|tau = c'*(A*x_i + b - y_i) + c*(x_i + db/dA|tau),  c' = -A/(1+A^2)^(3/2)
//-----------------------------------------------------------------------------
double SegmentFit2::GA(double A, double Tau) const {
  double c    = 1./std::sqrt(1.+A*A);
  double cp   = -A/std::pow(1.+A*A, 1.5);
  double b    = B(A,Tau);
  double ba   = BA(A,Tau);
  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    double s    = pt->drs;
    double u    = pt->t - Tau;
    double drdA = cp*(A*pt->wx + b - pt->wy) + c*(pt->wx + ba);
    sum        += s*RDriftP(u)*drdA;
  }
  return sum;
}

//-----------------------------------------------------------------------------
// tau(A): Newton iteration on G(A,tau) = 0, seeded by the previous solution (fTauSeed)
//-----------------------------------------------------------------------------
double SegmentFit2::Tau(double A) {
  double tau = fTauSeed;
  bool   converged(false);
  for (int it = 0; it < kMaxNewtonIter; ++it) {
    double gt = GTau(A,tau);
    if (gt == 0.) break;
    double dt = -G(A,tau)/gt;
    tau      += dt;
    if (std::fabs(dt) < kTauTolerance) { converged = true; break; }
  }
  if (!converged && fgDebugMode) {
    std::cout << std::format("-- SegmentFit2::{}:{} tau solve not converged at A:{:10.5f}\n",__func__,__LINE__,A);
  }
  // 2026-12-22: ad-hoc
  fTauSeed = tau-0.25;
  return fTauSeed;
}

//-----------------------------------------------------------------------------
// F(A) = sum_i r_i*(x_i + A*y_i) at tau = tau(A)
//-----------------------------------------------------------------------------
double SegmentFit2::F(double A) {
  double tau = Tau(A);
  double b   = B(A,tau);
  double c   = 1./std::sqrt(1.+A*A);
  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    double r  = c*(A*pt->wx + b - pt->wy) - pt->drs*RDrift(pt->t - tau);
    sum      += r*(pt->wx + A*pt->wy);
  }
  return sum;
}

//-----------------------------------------------------------------------------
// dF/dA (total): dtau/dA = -(dG/dA)/(dG/dtau);
//   dr_i/dA = c'*(A*x_i + b - y_i) + c*(x_i + db/dA|tau + db/dtau*dtau/dA) + s_i*R'_i*dtau/dA
//   dF/dA   = sum_i [ dr_i/dA * (x_i + A*y_i) + r_i*y_i ]
//-----------------------------------------------------------------------------
double SegmentFit2::DfDa(double A) {
  double tau   = Tau(A);
  double b     = B(A,tau);
  double c     = 1./std::sqrt(1.+A*A);
  double cp    = -A/std::pow(1.+A*A, 1.5);
  double ba    = BA(A,tau);
  double bt    = BTau(A,tau);
  double taup  = -GA(A,tau)/GTau(A,tau);

  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    double s    = pt->drs;
    double u    = pt->t - tau;
    double rp   = RDriftP(u);
    double r    = c*(A*pt->wx + b - pt->wy) - s*RDrift(u);
    double drdA = cp*(A*pt->wx + b - pt->wy) + c*(pt->wx + ba + bt*taup) + s*rp*taup;
    sum        += drdA*(pt->wx + A*pt->wy) + r*pt->wy;
  }
  return sum;
}

//-----------------------------------------------------------------------------
// Fit: same iteration as SegmentFit::Fit, with the non-linear tau(A) and b(A,tau).
// Convergence: successive values of A and tau both change by less than fTolA and fTolTau.
// rc = 1: converged
//-----------------------------------------------------------------------------
int SegmentFit2::FitIterate(int NItMax, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) {
  int converged(0);

  if (fgDebugMode) std::cout << std::format("-- SegmentFit2::{}:{} START\n",__func__,__LINE__);

  const TrkSegment::Par_t* pin = Pin;
  if (pin == nullptr) pin = &fSegment->fPar4;

  double a0   = pin->a;
  double tau0 = pin->tau;
  fTauSeed    = tau0;

  for (int iter = 0; iter < NItMax; iter++) {
    if (fgDebugMode) {
      std::cout << std::format("SegmentFit2::{} -- fit iteration:{} a0:{:10.5}\n", __func__, iter, a0);
    }

    int nrad = UpdateMinRadiusMask(tau0);  // radius cut from the tau of the previous iteration

    double f0    = F(a0);
    double dfda0 = DfDa(a0);
    double a1    = a0 - f0/dfda0;
    double tau   = Tau(a1);
    double b1    = B(a1,tau);

    if (fgDebugMode) {
      std::cout << std::format(" f0:{:10.3f} dfda0:{:10.5f} a1:{:10.5f} b1:{:10.5f} tau:{:10.5f}\n",
                               f0,dfda0,a1,b1,tau);
    }

    fSegment->UpdateParameters(a1,b1,tau);

    if (nrad == 0 and std::fabs(a1 - a0) < fTolA and std::fabs(tau - tau0) < fTolTau) {
      converged = 1;
      break;
    }
    a0   = a1;
    tau0 = tau;
  }

  *Par = fSegment->fPar;
  if (fgDebugMode) CheckStationarity("SegmentFit2::FitIterate");

  if (fgDebugMode) std::cout << std::format("-- SegmentFit2::{} END  Par->chi2_dof:{:8.2f} converged:{}\n",__func__,Par->chi2dof,converged);

  return converged;
}

//-----------------------------------------------------------------------------
// task 011: "unbiased" residuals. For each good hit: exclude it, refit the N-1 remaining hits
// starting from the N-hit parameters, store the residual of the excluded hit to the N-1 segment
// in SegmentHit::fUbdr. The N-hit segment parameters and hit masks are restored at the end.
//-----------------------------------------------------------------------------
int SegmentFit2::UnbiasedResiduals() {
  const int kExcludedBit(0x1);        // same bit as the "bad hit" flag
  const int kNItUnbiased(10);
  const int kMinNGood(4);             // fits of N-1 hits need at least this many good hits

  TrkSegment::Par_t saved = fSegment->fPar;     // parameters of the fit with all N hits
  const double tauSeed0   = fTauSeed;           // tau seed of the fit with all N hits
  std::vector<double> chi2s(fSegment->NStraws());   // hit chi2 of the fit with all N hits (Chi2() overwrites it)
  for (int i=0; i<fSegment->NStraws(); ++i) chi2s[i] = fSegment->Hit(i)->fChi2;

  int nh = fSegment->NStraws();
  std::vector<int> masks(nh);
  int ngood(0);
  for (int i=0; i<nh; ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    masks[i]       = pt->fMask;
    if (pt->IsGood()) ++ngood;
  }

  for (int i=0; i<nh; ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    if (ngood-1 < kMinNGood) {
      pt->fUbdr = std::numeric_limits<double>::quiet_NaN();
      continue;
    }
    pt->fMask |= kExcludedBit;
    TrkSegment::Par_t par1;
    FitIterate(kNItUnbiased, &saved, &par1);

    double A       = fSegment->fPar.a;
    double B       = fSegment->fPar.b;
    double tau     = fSegment->fPar.tau;
    double c       = 1./std::sqrt(1.+A*A);
    double dist    = c*(A*pt->wx + B - pt->wy);                      // signed distance, as in F()
    double rdrift  = RDrift(pt->t - tau);                          // R = V*u + U*u^2, as in SegmentFit2
    pt->fUbdr      = dist - pt->drs*rdrift;
    pt->fMask      = masks[i];
  }

  // restore everything the N-1 fits changed: hit masks, segment parameters, hit chi2, tau seed
  for (int i=0; i<nh; ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    pt->fMask = masks[i];
    pt->fChi2 = chi2s[i];
  }
  fSegment->fPar = saved;
  fTauSeed       = tauSeed0;

  return 0;
}

//-----------------------------------------------------------------------------
// nearest-side drift sign wrt the current line and tau, radius RDrift(t - tau) (unclamped, as in F)
//-----------------------------------------------------------------------------
int SegmentFit2::ReassignSigns() {
  double a   = fSegment->fPar.a;
  double b   = fSegment->fPar.b;
  double tau = fSegment->fPar.tau;
  double sq  = std::sqrt(1.+a*a);
  int    nchg(0);
  for (int i = 0; i < fSegment->NStraws(); i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if ((pt->fMask & ~TrkSegment::kSmallRadiusBit) != 0 or pt->drs == 0) continue;
    double d = (a*pt->wx + b - pt->wy)/sq;
    double R = RDrift(pt->t - tau);
    int    s = (std::fabs(d-R) <= std::fabs(d+R)) ? 1 : -1;
    if (s != pt->drs) { pt->drs = s; nchg++; }
  }
  return nchg;
}

// //-----------------------------------------------------------------------------
// // drift directions: same logic as SegmentFit::DefineDriftDirections; the radius is RDrift(t - tau)
// // clamped at zero, as in TrkSegment::R
// //-----------------------------------------------------------------------------
// int SegmentFit2::DefineDriftDirections(const TrkSegment::Par_t* Pin) {
//   ClearMinRadiusMask();               // trial fits below set it again
//   int sgn[4][2] = {{-1,-1}, {-1,1}, {1,-1}, {1,1}};
//   int ifirst(-1), ilast(-1);

//   if (fgDebugMode != 0) {
//     std::cout << std::format("-- SegmentFit2::{}:{} START\n",__func__,__LINE__);
//   }

//   int nhits = fSegment->NStraws();
//   for (int i = 0; i < nhits; ++i) {
//     if (fSegment->Hit(i)->IsGood() == 0) continue;
//     ifirst = i;
//     break;
//   }
//   for (int i = nhits-1; i >= 0; --i) {
//     if (fSegment->Hit(i)->IsGood() == 0) continue;
//     ilast = i;
//     break;
//   }

//   SegmentHit* pt[2];
//   pt[0] = fSegment->Hit(ifirst);
//   pt[1] = fSegment->Hit(ilast );

//   int    ibest(-1);
//   double chi2_best(1.e12);

//   const TrkSegment::Par_t* pin = Pin;
//   if (pin == nullptr) pin = &fSegment->fTangentLine;

//   TrkSegment::Par_t fit_res[4];
//   for (int i = 0; i < 4; i++) {
//     pt[0]->drs = sgn[i][0];
//     pt[1]->drs = sgn[i][1];

//     if (fgDebugMode != 0) {
//       std::cout << std::format("-- SegmentFit2::{}:{} signs: {}:{}\n",__func__,__LINE__,pt[0]->drs,pt[1]->drs);
//     }
//     int nit{3};
//     FitIterate(nit,pin,&fit_res[i]);
//     if (fit_res[i].chi2dof < chi2_best) {
//       ibest     = i;
//       chi2_best = fit_res[i].chi2dof;
//     }
//   }

//   TrkSegment::Par_t* pbest = &fit_res[ibest];
//   fSegment->fPar4 = *pbest;
//   fSegment->fPar  = *pbest;

//   pt[0]->drs = sgn[ibest][0];
//   pt[1]->drs = sgn[ibest][1];

//   for (int i = 0; i < nhits; ++i) {
//     SegmentHit* p = fSegment->Hit(i);
//     if ((p->fMask & ~TrkSegment::kSmallRadiusBit) != 0) continue;   // radius cut from the trial fits is not a reason to skip
//     if (p->drs != 0) continue;
//     double dist   = (pbest->X0()-p->wx)*pbest->Nux()+(pbest->Y0()-p->wy)*pbest->Nuy();
//     double rdrift = std::max(RDrift(p->t - pbest->tau), 0.);
//     double dr1    = dist-rdrift;
//     double dr2    = dist+rdrift;
//     double min_dist(1.e6);
//     if (std::fabs(dr1) < std::fabs(dr2)) {
//       p->drs   =  1;
//       min_dist = std::fabs(dr1);
//     }
//     else {
//       p->drs   = -1;
//       min_dist = std::fabs(dr2);
//     }
//     if (min_dist > 1.) p->fMask |= TrkSegment::kLargeDrhoBit;
//   }

//   if (fgDebugMode != 0) {
//     fSegment->print();
//     std::cout << std::format("-- SegmentFit2::{}:{} END\n",__func__,__LINE__);
//   }

//   return 0;
// }

// //-----------------------------------------------------------------------------
// // draw the segment and the drift circles, using RDrift(t - tau)
// //-----------------------------------------------------------------------------
// int SegmentFit2::DisplaySegment() {
//   if (fgDebugMode) std::cout << std::format("-- SegmentFit2::{}:{} START\n",__func__,__LINE__);

//   int nhits = fSegment->NStraws();

//   double xm = (fSegment->Hit(nhits-1)->wx+fSegment->Hit(0)->wx)/2;
//   double dx = (fSegment->Hit(nhits-1)->wx-fSegment->Hit(0)->wx);
//   if (dx < 10) dx = 10;

//   double xmin = xm-dx/2-10.;
//   double xmax = xm+dx/2+10.;
//   double ymin = fSegment->DyDx()*xmin+fSegment->Y0();
//   double ymax = fSegment->DyDx()*xmax+fSegment->Y0();
//   TLine* l = new TLine(xmin,ymin,xmax,ymax);
//   l->SetLineColor(kRed+2);
//   l->Draw();

//   double tau = fSegment->T0();
//   for (int i = 0; i < nhits; i++) {
//     SegmentHit* pt = fSegment->Hit(i);
//     if (fgDebugMode and fgDebugBits[0] and (pt->fComboHit != nullptr)) {
//       pt->print(pt->ComboHit());
//     }
//     TEllipse* e = new TEllipse(pt->wx,pt->wy,2.5,0,0,360);
//     e->SetLineColor(kRed);
//     e->SetFillStyle(0);
//     e->Draw();

//     double r = std::max(RDrift(pt->t - tau), 0.);
//     TEllipse* e2 = new TEllipse(pt->wx,pt->wy,r,0,0,360);
//     if (pt->fMask == 0) {
//       e2->SetFillColor(kBlue-10);
//       e2->SetFillStyle(3003);
//     }
//     else {
//       e2->SetFillColor(kRed-10);
//       e2->SetFillStyle(3001);
//     }
//     e2->Draw();
//   }
//   if (fgDebugMode) std::cout << std::format("-- SegmentFit2::{}:{} END\n",__func__,__LINE__);
//   return 0;
// }

//-----------------------------------------------------------------------------
// validation helpers: residuals as in F(), partial derivatives at fixed (A,B,Tau)
//   DChi2Db   = sum_i r_i/c           -> sum of (A*x+B-y)/sqrt(1+A^2) - s_i*R(u_i)
//   DChi2Dtau = sum_i s_i*R'_i*r_i
//   DChi2Da   = sum_i r_i*(x_i + A*y_i - A*B)
//-----------------------------------------------------------------------------
double SegmentFit2::DChi2Db(double A, double B, double Tau) const {
  double c   = 1./std::sqrt(1.+A*A);
  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* p = fSegment->Hit(i);
    if (p->IsGood() != 1) continue;
    double r  = c*(A*p->wx + B - p->wy) - p->drs*RDrift(p->t - Tau);
    sum      += r;
  }
  return sum;
}

double SegmentFit2::DChi2Dtau(double A, double B, double Tau) const {
  double c   = 1./std::sqrt(1.+A*A);
  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* p = fSegment->Hit(i);
    if (p->IsGood() != 1) continue;
    double u  = p->t - Tau;
    double r  = c*(A*p->wx + B - p->wy) - p->drs*RDrift(u);
    sum      += p->drs*RDriftP(u)*r;
  }
  return sum;
}

double SegmentFit2::DChi2Da(double A, double B, double Tau) const {
  double c   = 1./std::sqrt(1.+A*A);
  double sum(0);
  for (int i = 0; i < fSegment->NStraws(); ++i) {
    SegmentHit* p = fSegment->Hit(i);
    if (p->IsGood() != 1) continue;
    double r  = c*(A*p->wx + B - p->wy) - p->drs*RDrift(p->t - Tau);
    sum      += r*(p->wx + A*p->wy - A*B);
  }
  return sum;
}
