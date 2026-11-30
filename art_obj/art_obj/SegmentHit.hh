//-----------------------------------------------------------------------------
// SegmentHit: a 2D hit of a track segment reconstructed in a single panel
//-----------------------------------------------------------------------------
#ifndef __daqana_art_obj_SegmentHit_hh_
#define __daqana_art_obj_SegmentHit_hh_
#include <format>
#include "Offline/DataProducts/inc/StrawId.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/TrackerGeom/inc/Panel.hh"
//-----------------------------------------------------------------------------
// representation of a 2D hit used in the segment fit
//-----------------------------------------------------------------------------
struct SegmentHit {
  int                     fIndex;                        // index of the ComboHit in the ComboHitCollection of the segment, -1: no ComboHit
  int                     fStraw;                        // straw number in the panel
  uint16_t                fSid;                          // integer part of Sid
  const mu2e::ComboHit*   fComboHit;                     // the ComboHit, set from fIndex by TrkSegment::setComboHits, transient, null if fIndex<0
  double                  fDoca;                         // distance between the segment and the wire, after the final fit
  double                  fUbdr;                         // "unbiased" doca, comes from the fit with the hit excluded
  int                     fMask;                         // 0: ok , 0x1: bad
  double                  wx;                            // wire position x, panel frame
  double                  wy;                            // wire position y, panel frame
  double                  t;                             // not the drift time, but t=time-tprop (-fTMean)
  int                     drs;                           // drift sign (direction)
  int                     sign_fixed;                    // if 1, the drift sign is not updated any more

  double                  fR;                            // updated
  double                  fSigmaR;                       // hit coordinate resolution
  double                  fChi2;                         // hit contribution to the segment chi^2

                                                         // drift velocity parameterization : R = A*(T-T0)
  static double           fgVDrift;                      // mm/ns, defined in SegmentHit.cc
  static double           fgUDrift;                      // mm/ns^2: quadratic coefficient U, 0 = linear
  static double           fgTOffset;
  static double           fgSigmaR;                      // microns

  SegmentHit(); // default constructor needed by the I/O

  explicit SegmentHit(int Index, mu2e::StrawId Sid);

  const mu2e::ComboHit* ComboHit() const { return fComboHit;    }
  double                Doca    () const { return fDoca;        }
  double                Ubdr  () const { return fUbdr;      }
  double                Drs     () const { return drs;          }
  int                   IsGood  () const { return (fMask == 0); }
  double                R       () const { return fR;           }
  int                   Straw   () const { return fStraw;       }
  int                   Layer   () const { return fStraw % 2 ;  }
  mu2e::StrawId         Sid     () const { return mu2e::StrawId(fSid); }

  void print(const mu2e::ComboHit* Ch, std::ostream& Stream = std::cout);

  static void SetTOffset(double T) { fgTOffset = T; }
  static void SetVDrift (double V) { fgVDrift  = V; }
  static void SetUDrift (double U) { fgUDrift  = U; }
  static void SetSigmaR (double S) { fgSigmaR  = S; }
//-----------------------------------------------------------------------------
// drift radius R in mm for drift time T in ns: R = V*t + U*t^2, t = T + fgTOffset
// U = 0 gives the linear relation
//-----------------------------------------------------------------------------
  static double T2D(double T) {
    double t = T+fgTOffset;
    double r = fgVDrift*t + fgUDrift*t*t;
    return r;
  }

};
using SegmentHitCollection = std::vector<SegmentHit>;

#endif
