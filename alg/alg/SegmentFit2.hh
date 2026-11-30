#ifndef __SegmentFit2_hh__
#define __SegmentFit2_hh__
///////////////////////////////////////////////////////////////////////////////
// SegmentFit2: segment fit with a non-linear time-to-distance relation
//
//   R(u) = V*u + U*u^2,   u = t - tau,   V = SegmentHit::fgVDrift, U = SegmentHit::fgUDrift
//
// U = 0 gives the linear model of SegmentFit (except for the radius clamp described below).
// SegmentFit itself is not modified.
//
// Residual of good hit i (s_i = drs):
//   r_i = (A*x_i + b - y_i)/sqrt(1+A^2) - s_i*R(u_i)
// Profile over b and tau:
//   sum_i r_i = 0                 -> b(A,tau) = ybar - A*xbar + sqrt(1+A^2)*mean(s_i*R(u_i))
//   sum_i s_i*R'(u_i)*r_i = 0     -> tau(A), root found by Newton iteration
// Estimating function (its root is the chi2 stationary point):
//   F(A) = sum_i r_i*(x_i + A*y_i)
//
// Note: chi2(A) can have more than one stationary point when U != 0. The Newton iteration for
// tau and the fit iteration for A both follow the root near the previous value, so the fit
// must start from a good linear estimate.
///////////////////////////////////////////////////////////////////////////////
#include "daqana/art_obj/TrkSegment.hh"
#include "daqana/alg/SegmentFitBase.hh"

class SegmentFit2 : public SegmentFitBase {
public:

  double        fTauSeed;                          // last solved tau, seed for the next tau solve

  SegmentFit2(TrkSegment* Seg);
  ~SegmentFit2() override;

// drift radius and its derivative with respect to u = t - tau
  static double RDrift (double U)  { return SegmentHit::fgVDrift*U + SegmentHit::fgUDrift*U*U; }
  static double RDriftP(double U)  { return SegmentHit::fgVDrift + 2.*SegmentHit::fgUDrift*U; }

  int    NGood() const;
  double XMean () const;                           // mean x over good hits
  double YMean () const;                           // mean y over good hits
  double MeanR (double Tau) const;                 // mean over good hits of s_i*R(u_i)
  double MeanRp(double Tau) const;                 // mean over good hits of s_i*R'(u_i)

  double B   (double A, double Tau) const;         // intercept profiled over tau (closed form)
  double BA  (double A, double Tau) const;         // db/dA at fixed tau
  double BTau(double A, double Tau) const;         // db/dtau at fixed A

  double G    (double A, double Tau) const;        // sum_i s_i*R'_i*r_i (tau stationarity)
  double GTau (double A, double Tau) const;        // dG/dtau
  double GA   (double A, double Tau) const;        // dG/dA at fixed tau

  double Tau  (double A);                          // Newton root of G, seeded by fTauSeed
  double F    (double A);                          // sum_i r_i*(x_i + A*y_i)
  double DfDa (double A);                          // dF/dA, total derivative including dtau/dA

  //  int    Fit(int NItMax, int DoCleanup, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) override;
  // int    DisplaySegment       () override;
  // int    DefineDriftDirections(const TrkSegment::Par_t* Pin = nullptr) override;
  // Newton iterations only  
  int    FitIterate           (int NItMax, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) override;
  int    UnbiasedResiduals    () override;
  int    ReassignSigns        () override; // nearest-side drift signs from the current line; returns number changed
  int    Init();

// validation helpers (partial derivatives of the residuals, same sign conventions as SegmentFit)
  double DChi2Db  (double A, double B, double Tau) const;
  double DChi2Dtau(double A, double B, double Tau) const;
  double DChi2Da  (double A, double B, double Tau) const;

};

#endif
