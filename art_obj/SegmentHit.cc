//

#include "daqana/art_obj/SegmentHit.hh"

#include <limits>

//
double       SegmentHit::fgTOffset =  0.0;      // 1.6;       // ns
double       SegmentHit::fgVDrift  = 61.3e-3;   // mm/ns
double       SegmentHit::fgUDrift  = 0.0;       // mm/ns^2
double       SegmentHit::fgSigmaR  = 0.200;     // default: 200 um

//-----------------------------------------------------------------------------
SegmentHit::SegmentHit() {                        // default constructor needed by the I/O
  fIndex     = -1;
  fUbdr      = std::numeric_limits<double>::quiet_NaN();
  fStraw     = -1;
  fComboHit  = nullptr;
  fDoca      = 0;
  fMask      = 0;
  wx         = 0;
  wy         = 0;
  t          = 0;
  fSigmaR    = SegmentHit::fgSigmaR;                   // 200 um, for simplicity
  drs        = -999;
  sign_fixed = 0;
}

//-----------------------------------------------------------------------------
SegmentHit::SegmentHit(int Index, mu2e::StrawId Sid) : SegmentHit() {
  fIndex     = Index;
  fSid       = Sid.asUint16();
  fStraw     = Sid.straw();
}

//-----------------------------------------------------------------------------
void SegmentHit::print(const mu2e::ComboHit* Ch, std::ostream& Stream) {
  Stream << std::format("Point2D: sid:0x{:04x} mask:0x{:04x}",Ch->strawId().asUint16(),fMask)
         << std::format(" x,y,time,tprop,tcorr, drs,fixed: {:10.3f} {:10.3f} {:10.3f} {:10.3f} {:10.3f} {:2d} {}",
                        wx,wy,Ch->time(),Ch->propTime(),Ch->correctedTime(),drs,sign_fixed)
         << std::endl;
}
