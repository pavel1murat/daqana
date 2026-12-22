#ifndef __SegmentFitBase_hh__
#define __SegmentFitBase_hh__
///////////////////////////////////////////////////////////////////////////////
// SegmentFitBase: common interface of the segment fitters SegmentFit (linear drift
// relation R = V*t) and SegmentFit2 (R = V*t + U*t^2). PSegFinder uses only this interface:
//   construction from a TrkSegment, DefineDriftDirections(), Fit(), DisplaySegment().
///////////////////////////////////////////////////////////////////////////////
#include "daqana/art_obj/TrkSegment.hh"

class SegmentFitBase {
public:

  static int  fgDebugMode;
  static int  fgDebugBits[100];

  TrkSegment* fSegment;                 // cached segment

  bool        fUnbiasedResiduals{false}; // compute SegmentHit::fUbdr at the end of Fit (task 011)
  int         fMaxSignPasses{0};         // sign reassignment passes after the final fit (0: off)
  double      fMinHitRadius{0.2};        // hits with drift radius below this (mm) are excluded from the fit
  double      fTolA{1.e-6};              // convergence: |a1-a0| below this (dimensionless slope)
  double      fTolTau{1.e-3};            // convergence: |tau1-tau0| below this (ns)
//-----------------------------------------------------------------------------
// functions
//-----------------------------------------------------------------------------
  explicit     SegmentFitBase(TrkSegment* Seg) : fSegment(Seg) {}
  virtual     ~SegmentFitBase() = default;


  void         SetUnbiasedResiduals(bool Flag) { fUnbiasedResiduals = Flag; }
  void         SetMaxSignPasses(int N)         { fMaxSignPasses = N; }
  void         SetMinHitRadius(double R)       { fMinHitRadius  = R; }

  // set kSmallRadiusBit for hits with R(t-Tau) < fMinRadius; returns number of changed bits
  int          UpdateMinRadiusMask(double Tau);

  void         ClearMinRadiusMask();           // clear kSmallRadiusBit on all hits
  bool         SignsDefined() const;           // all good hits have a drift sign
  void         SetTolerances(double TolA, double TolTau) { fTolA = TolA; fTolTau = TolTau; }
  bool         UnbiasedResidualsOn() const     { return fUnbiasedResiduals; }

  virtual int  DefineDriftDirections(const TrkSegment::Par_t* Pin = nullptr);
  int          Fit(int NItMax, int DoCleanup, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par);
  
  virtual int  DisplaySegment   ();
  
  virtual int  FitIterate       (int NItMax, const TrkSegment::Par_t* Pin, TrkSegment::Par_t* Par) = 0;
  virtual int  ReassignSigns    () = 0;
  virtual int  UnbiasedResiduals() = 0;

  void         CheckStationarity(const char* Where) const;   // debug printout: residual sums at fSegment->fPar

  static int   DebugMode()      { return fgDebugMode;    }
  static int   DebugBit (int I) { return fgDebugBits[I]; }

  static void  SetDebugMode(int Mode) { fgDebugMode = Mode; }
  static void  DebugBit(int I, int Val) { fgDebugBits[I] = Val; }
};

#endif
