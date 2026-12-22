#ifndef __SegmentFit_hh__
#define __SegmentFit_hh__

#include "Offline/Mu2eUtilities/inc/LsqSums2.hh"
#include "daqana/art_obj/TrkSegment.hh"
#include "daqana/alg/SegmentFitBase.hh"

class SegmentFit : public SegmentFitBase {
public:

  //  Par_t      fP0;

  LsqSums2    fSxy;
  LsqSums2    fSxs;
  LsqSums2    fSys;
  LsqSums2    fSts;

  SegmentFit(TrkSegment* Seg);
  ~SegmentFit();
//-----------------------------------------------------------------------------
// F = dChi2/dA (partial derivative)
// Df/Da = dF/dA, with the second derivatives over b and tau beging zeroes
//-----------------------------------------------------------------------------
  double F   (double A);
  double DfDa(double A);

  double B(double A) {
    double smn     = fSts.yMean();
    double vd      = SegmentHit::fgVDrift;
                                        // b = ybar - A*xbar + [-smn*(cov_ys - A*cov_xs) + vd*sqrt(1+A^2)*cov_ts]/(1-smn^2)
    double x       = fSys.xMean() - A*fSxs.xMean()
                   + (-smn*(fSys.sigXY() - A*fSxs.sigXY()) + vd*sqrt(1+A*A)*fSts.sigXY())/(1-smn*smn);

    return x;
  }

  double DbDa(double A) {
    double smn = fSts.yMean();
    double vd  = SegmentHit::fgVDrift;
                                        // db/dA = -xbar + smn*cov_xs/(1-smn^2) + A*vd*cov_ts/(sqrt(1+A^2)*(1-smn^2))
    double x = -fSxs.xMean() + smn*fSxs.sigXY()/(1-smn*smn)
             + A*vd*fSts.sigXY()/(sqrt(1+A*A)*(1-smn*smn));
    return x;
  }

  double Tau(double A) {
    double smn = fSts.yMean();
    double vd  = SegmentHit::fgVDrift;
    //    double tau = fSts.xMean()+1./(1-smn*smn)*((A*fSxs.sigXY() - fSys.sigXY())/(vd*sqrt(1+A*A))-smn*fSts.sigXY());
    double tau       = fSts.xMean()-1./(1-smn*smn)*((A*fSxs.sigXY() - fSys.sigXY())/(vd*sqrt(1+A*A)) + smn*fSts.sigXY());
    //2026-12-22 : ad-hoc ???
    return tau-0.25;
  }

  double DtauDa(double A) {
    double smn = fSts.yMean();
    double vd  = SegmentHit::fgVDrift;
    //    double x   = (fSxs.sigXY()+A*fSys.sigXY())/(vd*(1-smn*smn)*pow(1+A*A,3/2.));
    double x   = -(fSxs.sigXY() + A*fSys.sigXY())/(vd*(1-smn*smn)*pow(1+A*A,3/2.));
    return x;
  }
                                        // for debugging/validation

  double      DChi2Da  (double A, double B, double Tau);
  double      DChi2Db  (double A, double B, double Tau);
  double      DChi2Dtau(double A, double B, double Tau);

  //  int         Fit(int NIterations, int DoCleanup, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) override;

  //  int         UnbiasedResiduals();        // task 011: SegmentHit::fUbdr
  int         Init();
                                          // find the segment line parameters using two seed hits and two edge hits
  int         CalculateLsqSums();

  //  int         DefineDriftDirections(const TrkSegment::Par_t* Pin = nullptr) override;
  //  int         DisplaySegment       () override;
  // Newton iterations only
  int         FitIterate(int NIterations, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) override;
  int         ReassignSigns() override;   // nearest-side drift signs from the current line; returns number changed
  int         UnbiasedResiduals() override;
                                        // if nullptr, use fTangentLine
  int         DefineTangentLine(TrkSegment::Par_t* Par = nullptr);

};

#endif
