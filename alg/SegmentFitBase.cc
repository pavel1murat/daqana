///////////////////////////////////////////////////////////////////////////////
// SegmentFitBase: shared static debug flags (SegmentFit::fgDebugMode and SegmentFit2::fgDebugMode
// are the same variables)
///////////////////////////////////////////////////////////////////////////////
#include "daqana/alg/SegmentFitBase.hh"

#include <cmath>
#include <format>
#include <iostream>

#include "TEllipse.h"
#include "TLine.h"

#include "TRACE/trace.h"
#define TRACE_NAME "SegmentFitBase"

int SegmentFitBase::fgDebugMode{0};
int SegmentFitBase::fgDebugBits[100] = {};

//-----------------------------------------------------------------------------
// In-code check of the stationarity conditions at the final parameters fSegment->fPar.
// Residual of good hit (same convention as SegmentFit::F):
//   r_i = (a*x_i + b - y_i)/sqrt(1+a^2) - s_i*R_i,  R_i = V*u_i + U*u_i^2,  u_i = t_i - tau
// The fit enforces sum_i r_i = 0 (intercept) and sum_i s_i*R'_i*r_i = 0 (tau), with R' = V + 2*U*u.
// Also printed: the stored hit radius fR (what ReadTrkSegments prints), its difference to R_i,
// and the sums built from the stored doca (r_doca = doca - s_i*fR), which is what the log shows.
// Units of the sums: um.
//-----------------------------------------------------------------------------
void SegmentFitBase::CheckStationarity(const char* Where) const {
  const TrkSegment::Par_t& p = fSegment->fPar;
  double a   = p.a;
  double b   = p.b;
  double tau = p.tau;
  double vd  = SegmentHit::fgVDrift;
  double ud  = SegmentHit::fgUDrift;
  double sq  = sqrt(1.+a*a);

  int    n(0), nclamp(0);
  double sum_r(0), sum_sr(0), sum_rd(0), sum_srd(0), sum_rdiff(0), max_rdiff(0), max_cdiff(0);

  for (int i = 0; i < fSegment->NStraws(); i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() != 1) continue;
    double s   = pt->Drs();
    double u   = pt->t - tau;
    double R   = vd*u + ud*u*u;
    double d   = (a*pt->wx + b - pt->wy)/sq;
    double r   = d - s*R;
    double rd  = pt->Doca() - s*pt->R();
    double dR  = pt->R() - R;
    n++;
    sum_r    += r;
    sum_sr   += s*r;
    sum_rd   += rd;
    sum_srd  += s*rd;
    sum_rdiff += dR;
    if (fabs(dR) > fabs(max_rdiff)) max_rdiff = dR;
    double Rc = R < 0 ? 0 : (R > TrkSegment::fgRStraw ? TrkSegment::fgRStraw : R);  // clamp as in TrkSegment::Chi2()
    if (Rc != R) nclamp++;
    double cdR = pt->R() - Rc;
    if (fabs(cdR) > fabs(max_cdiff)) max_cdiff = cdR;
  }

  std::cout << std::format("[StationarityCheck] {} ngood:{:3d} a:{:10.6f} b:{:10.5f} tau:{:10.4f}  "
                           "sum_r:{:9.1f} sum_s*r:{:9.1f}  sum_doca:{:9.1f} sum_s*doca:{:9.1f}  "
                           "sum(fR-R):{:9.1f} max|fR-R|:{:8.1f} nclamp:{:2d} max|fR-clamp(R)|:{:6.1f}\n",
                           Where, n, a, b, tau,
                           1000*sum_r, 1000*sum_sr, 1000*sum_rd, 1000*sum_srd,
                           1000*sum_rdiff, 1000*max_rdiff, nclamp, 1000*max_cdiff);
}

//-----------------------------------------------------------------------------
void SegmentFitBase::ClearMinRadiusMask() {
  int ns =  fSegment->NStraws();
  for (int i = 0; i <ns; i++) {
    SegmentHit* hit = fSegment->Hit(i);
    hit->fMask &= ~TrkSegment::kSmallRadiusBit;
  }
}

//-----------------------------------------------------------------------------
int SegmentFitBase::DefineDriftDirections(const TrkSegment::Par_t* Pin) {
  ClearMinRadiusMask();               // trial fits below set it again
//-----------------------------------------------------------------------------
// use two hits with known drift directions and also the first ant the last hits
//-----------------------------------------------------------------------------
  int sgn[4][2] = {{-1,-1}, {-1,1}, {1,-1}, {1,1}};
  int ifirst(-1), ilast(-1);

  TLOG(TLVL_DEBUG+1) << std::format("-- START");

  int nhits = fSegment->NStraws();
  for (int i=0; i<nhits; ++i) {
    SegmentHit* pt  = fSegment->Hit(i);
    if (pt->IsGood() == 0) continue;
                                        // first good point
    ifirst = i;
    break;
  }

  for (int i=nhits-1; i>=0; --i) {
    SegmentHit* pt  = fSegment->Hit(i);
    if (pt->IsGood() == 0) continue;
                                        // last good point
    ilast = i;
    break;
  }
  
  SegmentHit* pt[2];
  pt[0] = fSegment->Hit(ifirst);
  pt[1] = fSegment->Hit(ilast );

  int    nit(1);
  int    ibest(-1);
  double chi2_best(1.e12);
                                        // initial parameters
  const TrkSegment::Par_t* pin = Pin;
  if (pin == nullptr) pin = &fSegment->fTangentLine;
  
                                        // parameters: a,b,T0
  TrkSegment::Par_t   fit_res[4];
//-----------------------------------------------------------------------------
// at this moment, only at most four points have their drift signs defined
//-----------------------------------------------------------------------------
  for (int i=0; i<4; i++) {
    pt[0]->drs = sgn[i][0];
    pt[1]->drs = sgn[i][1];

    TLOG(TLVL_DEBUG+1) << std::format(" ifirst:{} ilast:{} signs: {}:{}",ifirst,ilast,pt[0]->drs,pt[1]->drs);

    // make sure all fits start from the same parameter values
    FitIterate(nit,pin,&fit_res[i]);
//-----------------------------------------------------------------------------
// four drift signs defined, fit , do not exclude the hits
//-----------------------------------------------------------------------------
    if (fit_res[i].chi2dof < chi2_best) {
      ibest     = i;
      chi2_best = fit_res[i].chi2dof;
    }
  }

    TLOG(TLVL_DEBUG+1) << std::format("ibest:{} signs: {}:{} chi2_best:{:8.2f}",
                                      ibest,pt[0]->drs,pt[1]->drs,chi2_best);

  TrkSegment::Par_t* pbest = &fit_res[ibest];
//-----------------------------------------------------------------------------
// update segment line parameters
//-----------------------------------------------------------------------------
  fSegment->fPar4 = *pbest;
  fSegment->fPar  = *pbest;
//-----------------------------------------------------------------------------
// set drift directions of the first and the last hits
//-----------------------------------------------------------------------------
  pt[0]->drs = sgn[ibest][0];
  pt[1]->drs = sgn[ibest][1];

  if (fgDebugMode != 0) {
    fSegment->print("DefineDriftDirections, first pass - 4 hits");
  }
//-----------------------------------------------------------------------------
// define drift directions of the rest hits wrt the best parameters
//-----------------------------------------------------------------------------
  for (int i=0; i<nhits; ++i) {
    SegmentHit* hit  = fSegment->Hit(i);

    // during this pass, skip hits with R < 0.8 mm
    double rdrift = fSegment->R(hit,pbest->T0());
    if (rdrift < 0.8) continue;

    if ((hit->fMask & ~TrkSegment::kSmallRadiusBit) != 0) continue;   // radius cut from the trial fits is not a reason to skip

    // skip four points with [supposedly] defined drift directions
    if (hit->drs != 0) continue;

    double dist   = (pbest->X0()-hit->wx)*pbest->Nux()+(pbest->Y0()-hit->wy)*pbest->Nuy();
    double dr1    = dist-rdrift;
    double dr2    = dist+rdrift;
    double min_dist(1.e6);
    if (fabs(dr1) < fabs(dr2)) {
      hit->drs   =  1;
      min_dist = fabs(dr1);
    }
    else {
      hit->drs   = -1;
      min_dist = fabs(dr2);
    }
    if (min_dist > 1.) hit->fMask |= TrkSegment::kLargeDrhoBit;
  }
//-----------------------------------------------------------------------------
// fit one more time, start from pbest
//-----------------------------------------------------------------------------
  TrkSegment::Par_t   fit08;
  int 
  FitIterate(nit,pbest,&fit08);
  if (fgDebugMode != 0) {
    fSegment->print("DefineDriftDirections, second pass");
  }
//-----------------------------------------------------------------------------
// and only after that assign drift directions of the remaining hits
//-----------------------------------------------------------------------------
  for (int i=0; i<nhits; ++i) {
    SegmentHit* hit  = fSegment->Hit(i);
    // skip hits with already defined drift directions
    if (hit->drs != 0) continue;

    double rdrift = fSegment->R(hit,pbest->T0());

    if ((hit->fMask & ~TrkSegment::kSmallRadiusBit) != 0) continue;   // radius cut from the trial fits is not a reason to skip

    double dist   = (pbest->X0()-hit->wx)*pbest->Nux()+(pbest->Y0()-hit->wy)*pbest->Nuy();
    double dr1    = dist-rdrift;
    double dr2    = dist+rdrift;
    double min_dist(1.e6);
    if (fabs(dr1) < fabs(dr2)) {
      hit->drs   =  1;
      min_dist = fabs(dr1);
    }
    else {
      hit->drs   = -1;
      min_dist = fabs(dr2);
    }
    if (min_dist > 1.) hit->fMask |= TrkSegment::kLargeDrhoBit;
  }

  if (fgDebugMode != 0) {
    fSegment->print("DefineDriftDirections, end");
    TLOG(TLVL_INFO) << std::format("-- END");
  }

  return 0;
}



//-----------------------------------------------------------------------------
// which parameters to use ?
//-----------------------------------------------------------------------------
int SegmentFitBase::DisplaySegment() {
//-----------------------------------------------------------------------------
// plot the results after the last iteration, but before updating the points
//-----------------------------------------------------------------------------
  if (fgDebugMode) std::cout << std::format("-- SegmentFit::{}:{} START\n",__func__,__LINE__);
      
  int nhits = fSegment->NStraws();

  double xm = (fSegment->Hit(nhits-1)->wx+fSegment->Hit(0)->wx)/2;
  double dx = (fSegment->Hit(nhits-1)->wx-fSegment->Hit(0)->wx);
  if (dx < 10) dx = 10;

  // draw the line
  double xmin = xm-dx/2-10.;  // mm
  double xmax = xm+dx/2+10.;
  double ymin = fSegment->DyDx()*xmin+fSegment->Y0();
  double ymax = fSegment->DyDx()*xmax+fSegment->Y0();
  TLine* l = new TLine(xmin,ymin,xmax,ymax);
  l->SetLineColor(kRed+2);
  l->Draw();

  // draw hits

  double t0 = fSegment->T0();
  for (int i=0; i<nhits; i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if (fgDebugMode and fgDebugBits[0] and (pt->fComboHit != nullptr)) {
      pt->print(pt->ComboHit());
    }
    // straw
    TEllipse* e = new TEllipse(pt->wx,pt->wy,2.5,0,0,360);
    e->SetLineColor(kRed);
    e->SetFillStyle(0);
    e->Draw();
    // hit
    double r = fSegment->R(pt,t0);
      TEllipse* e2 = new TEllipse(pt->wx,pt->wy,r,0,0,360);
    if (pt->fMask == 0) {
      e2->SetFillColor(kBlue-10);
      e2->SetFillStyle(3003);
    }
    else {
      e2->SetFillColor(kRed-10);
      e2->SetFillStyle(3001);
    }
    e2->Draw();
  }
  if (fgDebugMode) std::cout << std::format("-- SegmentFit::{}:{} END\n",__func__,__LINE__);
  return 0;
}

//-----------------------------------------------------------------------------
int SegmentFitBase::Fit(int NItMax, int DoCleanup, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) {
  int rc = FitIterate(NItMax, Pin, Par);
//-----------------------------------------------------------------------------
// sign reassignment after the final fit, see SegmentFit::Fit
//-----------------------------------------------------------------------------
  if (fMaxSignPasses > 0 and SignsDefined()) {
    for (int pass = 0; pass < fMaxSignPasses; pass++) {
      if (ReassignSigns() == 0) break;
      TrkSegment::Par_t seed = fSegment->fPar;
      rc = FitIterate(NItMax, &seed, Par);
    }
  }
  if (fUnbiasedResiduals) UnbiasedResiduals();
  return rc;
}

//-----------------------------------------------------------------------------
bool SegmentFitBase::SignsDefined() const {
  int ns = fSegment->NStraws();
  for (int i = 0; i < ns; i++) {
    SegmentHit* pt = fSegment->Hit(i);
    if (pt->IsGood() == 1 and pt->drs == 0) return false;
  }
  return true;
}

//-----------------------------------------------------------------------------
// hits with a drift radius below fMinRadius are excluded from the fit. The radius is recomputed at
// every fit iteration from the tau of the previous iteration, so a hit can enter or leave the fit.
// Same radius model as the fit residual: R = V*u + U*u^2, u = t - tau.
//-----------------------------------------------------------------------------
int SegmentFitBase::UpdateMinRadiusMask(double Tau) {
  int    nchg(0);
  double vd = SegmentHit::fgVDrift;
  double ud = SegmentHit::fgUDrift;
  for (int i = 0; i < fSegment->NStraws(); i++) {
    SegmentHit* pt  = fSegment->Hit(i);
    bool        was = (pt->fMask & TrkSegment::kSmallRadiusBit) != 0;
    double      u   = pt->t - Tau;
    double      r   = vd*u + ud*u*u;
    bool        out = (r < fMinHitRadius);
    if (out != was) nchg++;
    if (out) pt->fMask |=  TrkSegment::kSmallRadiusBit;
    else     pt->fMask &= ~TrkSegment::kSmallRadiusBit;
  }
  return nchg;
}


