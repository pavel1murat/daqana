///////////////////////////////////////////////////////////////////////////////
// fgDebugMode = 1: enables debug printouts, some printouts require specific 
//                  fgDebugBits to be non-zero
// fgDebugBits[0] = 1 : pritnout from DisplaySegment
///////////////////////////////////////////////////////////////////////////////
#include "TLine.h"
#include "TEllipse.h"

#include "daqana/alg/SegmentFit.hh"

#include <limits>
#include <vector>
#include <memory>

#include "TRACE/trace.h"
#define TRACE_NAME "SegmentFit"

//-----------------------------------------------------------------------------
SegmentFit::SegmentFit(TrkSegment* Seg) : SegmentFitBase(Seg) {
  Init();
}

//-----------------------------------------------------------------------------
SegmentFit::~SegmentFit() {
}

//-----------------------------------------------------------------------------
int SegmentFit::Init() {
  CalculateLsqSums();
  return 0;
}

//-----------------------------------------------------------------------------
// find line tangent to two circles defined by the two hits with known drift signs
//-----------------------------------------------------------------------------
double SegmentFit::F(double A) {
  double vd  = SegmentHit::fgVDrift;

  int npt = fSegment->NStraws();

  double sum = 0;

  double b   = B(A);
  double tau = Tau(A);

  for (int i=0; i<npt; i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;

    //    double ds = ((pt->wy-A*pt->wx-b)/sqrt(1+A*A)-(pt->t-tau)*pt->drs*vd)*(pt->wx+A*pt->wy);
    double ds = ((A*pt->wx+b-pt->wy)/sqrt(1+A*A) + (tau-pt->t)*pt->drs*vd)*(pt->wx+A*pt->wy);
    sum += ds;
  }

  return sum;
}

//-----------------------------------------------------------------------------
double SegmentFit::DfDa(double A) {
  double vd  = SegmentHit::fgVDrift;

  double sum = 0;

  double b       = B(A);
  double db_da   = DbDa(A);
  double tau     = Tau(A);
  double dtau_da = DtauDa(A);

  int npt = fSegment->NStraws();
  for (int i=0; i<npt; i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    int    si = pt->drs;
    //    double x1 = ((A*b-db_da*(A*A+1)-pt->wx-A*pt->wy)/pow(1+A*A,3/2.)+si*vd*dtau_da)*(pt->wx+A*pt->wy);
    double x1 = ((pt->wx + A*pt->wy - A*b + db_da*(A*A+1))/pow(1+A*A,3/2.) + si*vd*dtau_da)*(pt->wx+A*pt->wy);
    //    double x2 = ((pt->wy-A*pt->wx-b)/sqrt(1+A*A)-pt->drs*vd*(pt->t-tau))*pt->wy;
    double x2 = ((A*pt->wx+b-pt->wy)/sqrt(1+A*A) + si*vd*(tau-pt->t))*pt->wy;
    sum += x1+x2;
  }

  return sum;
}

//-----------------------------------------------------------------------------
// call in the beginning, and them - only if the point content chages
// calculate the sums using only points with defined drift directions
//-----------------------------------------------------------------------------
int SegmentFit::CalculateLsqSums() {
  int rc(0);

  fSxs.clear();
  fSys.clear();
  fSts.clear();

  int nhits = fSegment->NStraws();
  for (int i=0; i<nhits; i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1)                      continue;
    if (pt->drs != 0) {
      fSxs.addPoint(pt->wx,pt->drs);
      fSys.addPoint(pt->wy,pt->drs);
      fSts.addPoint(pt->t,pt->drs);
    }
  }

  return rc;
}

//-----------------------------------------------------------------------------
// rc = 1: fit converged ???
// assume that the initial tangent line is defined
//-----------------------------------------------------------------------------
int SegmentFit::FitIterate(int NItMax, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) {
  int  converged(0);

  if (fgDebugMode) std::cout << std::format("-- SegmentFit::{}:{} START\n",__func__,__LINE__);

                                        // pin: initial parameter values
  const TrkSegment::Par_t* pin = Pin;
  if (pin == nullptr) pin = &fSegment->fPar4;

  double a0   = pin->a;
  double tau0 = pin->tau;

  for (int iter=0; iter<NItMax; iter++) {
    if (fgDebugMode) {
      std::cout << std::format("SegmentFit::{} -- fit iteration:{} a0:{:10.5}\n", __func__,iter,a0);
    }
                                        // radius cut from the tau of the previous iteration
    int nrad = UpdateMinRadiusMask(tau0);
                                        // all drift directions have to be defined
    CalculateLsqSums();

    double f0    = F(a0);
    double dfda0 = DfDa(a0);
                                        // parameters of the line at the next iteration
    double a1    = a0-f0/dfda0;
    double b1    = B  (a1);
    double tau   = Tau(a1);

    if (fgDebugMode) {
      std::cout << std::format(" f0:{:10.3f} dfda0:{:10.5f} a1:{:10.5f} b1:{} tau:{:10.5f}\n",
                               f0,dfda0,a1,b1,tau);
    }
//-----------------------------------------------------------------------------
// update parameters, recalculate the chi2
//-----------------------------------------------------------------------------
    fSegment->UpdateParameters(a1,b1,tau);
//-----------------------------------------------------------------------------
// the rest is an attempt to remove bad hits if any, ignore for now
//-----------------------------------------------------------------------------
//     double x0    = 0;
//     double y0    = b1;
//     double ny    = a1/sqrt(1+a1*a1); // keep nx > 0;
//     double nx    =  1/sqrt(1+a1*a1);
//     double nux   = -ny;
//     double nuy   =  nx;

//     std::cout << std::format("-- {} iteration:{:2} a0:{:12.7f}  a1:{:12.7f} b1:{:12.7f} tau:{:10.3f}\n",
//                              __func__,iter,a0,a1,b1,tau);

//                                         // at this point need to recalculate the radii
//     double   chi2_tot   = 0;
//     double   chi2_dof   = 0;
//     double   drho       = 0;
//     double   chi2_worst (-1);
//     double   rho_worst(0);
//     Point2D* worst_hit(nullptr);

//     int nhits = fSegment->points.size();
//     int n_good_hits = 0;
//     if (nhits > 3) {
//       if (fgDebugMode) {
//         std::cout << std::format(" i     xi       yi      ri       si      rho     chi2\n");
//         std::cout << std::format("-----------------------------------------------------\n");
//       }
//       for (int i=0; i<nhits; i++) {
//         Point2D* pt = &fSegment->points[i];
//         if (pt->IsGood() != 1)                           continue;
//         n_good_hits += 1;
//         int    si  = pt->drs;
//         double ri  = fSegment->R(i)*si;
//         double xi  = pt->wx+nux*ri;
//         double yi  = pt->wy+nuy*ri;
//         double rho = ((x0-xi)*nux+(y0-yi)*nuy)*si;
//         double chi2_hit = rho*rho/(0.2*0.2);
//         if (fgDebugMode) {
//           std::cout << std::format("{:2} {:10.4f} {:10.4f} {:10.4f} {:2} {:10.4f} {:10.3f}",
//                                    i,xi,yi,ri,si,rho,chi2_hit)
//                     << std::endl;
//         }
//         drho     += rho;
//         chi2_tot += chi2_hit;

//         if (chi2_hit > chi2_worst) {
//           worst_hit  = pt;
//           chi2_worst = chi2_hit;
//           rho_worst  = rho;
//         }
//       }

//       chi2_dof = chi2_tot/(n_good_hits-2.99999);
//       drho    /= n_good_hits;

//       Par->chi2dof  = chi2_dof;

//       if (chi2_dof > 5.) {
//         if (DoCleanup) {
// //-----------------------------------------------------------------------------
// // check if the chi2 is dominated by a single hit and remove it if needed
// // one could do it better, but should be good enough for the purpose
// // in case of a cleanup, do we need to recalculate the fit parameters ?
// //-----------------------------------------------------------------------------
//           if (chi2_tot - chi2_worst < n_good_hits) {
//             worst_hit->fMask = 0x1;
//             chi2_tot    -= chi2_worst;
//             drho        -= rho_worst;
//             n_good_hits -= 1;
//                                         // and recalculate the chi2
//             chi2_dof     = chi2_tot/(n_good_hits-2.99999);
//             drho        /= n_good_hits;
//           }
//         }
//       }
//       std::cout << std::format("SegmentFit::{}:{} chi2:{:8.3f} drho:{:8.5f}",__func__,__LINE__,chi2_dof,drho) << std::endl;
//     }
    if (nrad == 0 and fabs(a1 - a0) < fTolA and fabs(tau - tau0) < fTolTau) {
      converged = 1;
      break;
    }
//-----------------------------------------------------------------------------
// continue iterations
//-----------------------------------------------------------------------------
    a0   = a1;
    tau0 = tau;
  }
                                        // return best parameters
  *Par = fSegment->fPar;
  if (fgDebugMode) CheckStationarity("SegmentFit::FitIterate");

  if (fgDebugMode)  std::cout << std::format("-- SegmentFit::{} END  Par->chi2_dof:{:8.2f} converged:{}\n",__func__,Par->chi2dof,converged);

  return converged;
}

//-----------------------------------------------------------------------------
// task 011: "unbiased" residuals. For each good hit: exclude it, refit the N-1 remaining hits
// starting from the N-hit parameters, store the residual of the excluded hit to the N-1 segment
// in SegmentHit::fUbdr. The N-hit segment parameters and hit masks are restored at the end.
//-----------------------------------------------------------------------------
int SegmentFit::UnbiasedResiduals() {
  const int kExcludedBit(0x1);        // same bit as the "bad hit" flag
  const int kNItUnbiased(10);
  const int kMinNGood(4);             // fits of N-1 hits need at least this many good hits

  TrkSegment::Par_t saved = fSegment->fPar;     // parameters of the fit with all N hits
  std::vector<double> chi2s(fSegment->NStraws());   // hit chi2 of the fit with all N hits (Chi2() overwrites it)
  for (int i=0; i<fSegment->NStraws(); ++i) chi2s[i] = fSegment->Hit(i)->fChi2;

  int nh = fSegment->NStraws();
  std::vector<int> masks(nh);
  int ngood(0);
  for (int i=0; i<nh; ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    masks[i] = pt->fMask;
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
    double rdrift  = SegmentHit::fgVDrift*(pt->t - tau);           // linear drift relation (SegmentFit)
    pt->fUbdr    = dist - pt->drs*rdrift;
    pt->fMask      = masks[i];
  }

  // restore everything the N-1 fits changed: hit masks, segment parameters, hit chi2,
  // and the least-squares sums (they were built from the N-1 hits in the last iteration)
  for (int i=0; i<nh; ++i) {
    SegmentHit* pt = fSegment->Hit(i);
    pt->fMask = masks[i];
    pt->fChi2 = chi2s[i];
  }
  fSegment->fPar = saved;
  CalculateLsqSums();

  return 0;
}

//-----------------------------------------------------------------------------
// nearest-side drift sign of every good hit with a sign, wrt the current line and tau:
// d = signed distance hit-line (same as F), R = V*(t - tau); sign s minimizes |d - s*R|
//-----------------------------------------------------------------------------
int SegmentFit::ReassignSigns() {
  double a   = fSegment->fPar.a;
  double b   = fSegment->fPar.b;
  double tau = fSegment->fPar.tau;
  double vd  = SegmentHit::fgVDrift;
  double sq  = sqrt(1.+a*a);
  int    nchg(0);
  for (int i = 0; i < fSegment->NStraws(); i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if ((pt->fMask & ~TrkSegment::kSmallRadiusBit) != 0 or pt->drs == 0) continue;
    double d = (a*pt->wx + b - pt->wy)/sq;
    double R = vd*(pt->t - tau);
    int    s = (std::fabs(d-R) <= std::fabs(d+R)) ? 1 : -1;
    if (s != pt->drs) { pt->drs = s; nchg++; }
  }
  return nchg;
}

//-----------------------------------------------------------------------------
double SegmentFit::DChi2Db  (double A, double B, double Tau) {
  double sum = 0;
  int nstraws = fSegment->NStraws();
  for (int i=0; i<nstraws; ++i) {
    SegmentHit* p  = fSegment->Hit(i);
    if (not p->IsGood())                                    continue;
                                        // do we need to skip bad hits ? - I think, we do! 
    double tdrift = p->t+fSegment->fTMean-Tau;
    double dist   = (A*p->wx + B - p->wy)/sqrt(1+A*A) - p->drs*tdrift*SegmentHit::fgVDrift;
    sum += dist;
  }

  return sum;
}

//-----------------------------------------------------------------------------
double SegmentFit::DChi2Dtau  (double A, double B, double Tau) {
  double sum = 0;
  int nhits = fSegment->NStraws();
  for (int i=0; i<nhits; ++i) {
    SegmentHit* p = fSegment->Hit(i);
    if (not p->IsGood())                                    continue; 
    double tdrift = p->t+fSegment->fTMean-Tau;
    double dist   = (A*p->wx + B - p->wy)/sqrt(1+A*A) - p->drs*tdrift*SegmentHit::fgVDrift;
    sum          += dist*p->drs;
  }

  return sum;
}

//-----------------------------------------------------------------------------
double SegmentFit::DChi2Da  (double A, double B, double Tau) {
  double sum = 0;
  int nhits = fSegment->NStraws();
  for (int i=0; i<nhits; ++i) {
    SegmentHit* p = fSegment->Hit(i);
    if (not p->IsGood())                                    continue; 
    double tdrift = p->t+fSegment->fTMean-Tau;
    double rdrift = tdrift*SegmentHit::fgVDrift;
    double d1     = (p->wy-A*p->wx-B)/sqrt(1+A*A);
    double dist   = d1+rdrift*p->drs;
    printf("i:%2i  d1:%12.5f dist:%12.5f  rdrift:%12.5f\n",i,d1,dist,rdrift);
    double d2     = p->wx*(1+A*A)+A*(p->wy-A*p->wx-B);
    sum          += dist*d2;
  }

  return sum;
}
