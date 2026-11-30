///////////////////////////////////////////////////////////////////////////////
#include "daqana/alg/SimPanel.hh"

namespace mu2e {

//-----------------------------------------------------------------------------
// initialize the geometry of the panel with the given Minnesota ID:
//  - TrackerPanelMap translates MnID into the offline indices (unique plane, panel)
//  - the straws are taken from the Tracker geometry and converted into the panel
//    frame UVW: U along the straw, V across the straws (radially outward), W normal
//    to the panel. The 2D simulation uses fX = V, fY = W.
// returns 0 on success, throws if the MnID is not in the panel map
//-----------------------------------------------------------------------------
  int SimPanel::Init(int MnID, Tracker const& Trk, TrackerPanelMap const& Tpm, int DebugMode) {

    fDebugMode = DebugMode;
    
    TrkPanelMap::Row const* r = Tpm.panel_map_by_mnid(MnID);
    if (r == nullptr) {
      throw cet::exception("CONFIG") << "SimPanel::Init: no entry in TrackerPanelMap for MnID=" << MnID << "\n";
    }

    fMnID  = MnID;
    fPlane = r->uniquePlane();
    fPanel = r->panel();

    Panel const& panel = Trk.getPanel(StrawId(fPlane,fPanel,0));

    auto dsToPanel = panel.dsToPanel();

    fStraws.clear();
    fHitStraws.clear();

    for (int is=0; is<StrawId::_nstraws; ++is) {
      Straw const& straw = panel.getStraw(is);
                                        // wire midpoint in the panel frame
      CLHEP::Hep3Vector p = dsToPanel*straw.getMidPoint();
      Straw_t s{straw.id(), p.y(), p.z(), 0., 0, 0, straw.getMidPoint()};
      fStraws.push_back(s);
      if (fDebugMode & 0x4) {
        std::cout << std::format("[SimPanel::Init] is:{:2d} layer:{} num:{:2d} x:{:10.3f} y:{:10.3f}\n",
                                 is,straw.id().layer(),straw.id().straw()/2,s.fX,s.fY);
      }
    }
    return 0;
  }

//-----------------------------------------------------------------------------
// the simulated line: a fixed line for each event, BeamMode=1 gives the parameters of the odd-reco study
//-----------------------------------------------------------------------------
  SimPanel::Line_t SimPanel::line(int BeamMode) {
    Line_t l{};
    l.fT0   = 1000.;
    
    if (fMaxDyDx <= 0) {
      l.fDyDx = fDyDx0;
    }
    else {
                                        // dy/dx = fDyDx0 + U(-fMaxDyDx,fMaxDyDx), redrawn until |dy/dx| > fMinDyDx
      int ntry = 0;
      do {
        l.fDyDx = fDyDx0 + fMaxDyDx*(2*fRn3.Rndm()-1);
        if (++ntry > 1000) {
          throw cet::exception("CONFIG") << "SimPanel::line: no slope with |dy/dx| > " << fMinDyDx
                                         << " in [" << fDyDx0-fMaxDyDx << "," << fDyDx0+fMaxDyDx << "]\n";
        }
      } while (fabs(l.fDyDx) <= fMinDyDx);
    }
    l.fX0   = fX0Mean;                    // the line passes through (X0,Y0=0)
    if (fSigX0 > 0) l.fX0 += fSigX0*(2*fRn3.Rndm()-1);
    l.fY0   = 0.;
    
    if (BeamMode == 1) {
      // these parameters lead to odd reco
      l.fY0   = -22.94303316;
      l.fDyDx = 0.4;
      l.fT0   = 0.;
      l.fX0   = 0.;                       // here fY0 is y(x=0)
    }
    
    l.fNx  = 1./sqrt(1+l.fDyDx*l.fDyDx);
    l.fNy  = l.fDyDx*l.fNx;
    l.fNux = -l.fNy;
    l.fNuy = l.fNx;
    
    if (fDebugMode & 0x1) {
      std::cout << std::format("SimPanel::line: fX0:{:12.6f} fY0:{:14.8f} fDyDx:{:14.8f} fT0:{:14.8f} nx:{:10.6f} ny:{:10.6f}\n",
                               l.fX0,l.fY0,l.fDyDx,l.fT0,l.fNx,l.fNy);
    }
    return l;
  }

//-----------------------------------------------------------------------------
double SimPanel::SmearRadius(double R) {
  if (fHitSigmaR <= 0) return R;
  double r = R+fRn3.Gaus(0.,fHitSigmaR);
  return (r > 0) ? r : 0.;
}

//-----------------------------------------------------------------------------
// the straws within StrawRadius of the line, in the straw order, with the track-to-wire distance
// for simplicity, I define parameters of the line in the local panel coordinate system
// however, the wire positions are defined in the 
//-----------------------------------------------------------------------------
  int SimPanel::SimulateHits(Line_t const& Line) {
    
    fHitStraws.clear();
    
    for (auto& s : fStraws) {
      s.fHit = 0;
      // signed distance from the track to the wire, Nu is rotated by +90 deg wrt Line
      double dr = (Line.fY0-s.fY)*Line.fNuy+(Line.fX0-s.fX)*Line.fNux;
      if (fabs(dr) < fStrawRadius) {
        s.fHit = 1;
        s.fDoca = fabs(dr);
        s.fDrs  = (dr > 0) ? 1 : -1;
        
        fHitStraws.push_back(&s);
        if (fDebugMode & 0x2) {
          std::cout << std::format("-- SimPanel::SimulateHits: hit straw:{:2d} x0:{:10.3f}  y0:{:10.3f} doca:{:10.3f}\n",
                                   s.id.straw(),s.fX,s.fY,s.fDoca);
        }
      }
    }
    return 0;
  }

}
