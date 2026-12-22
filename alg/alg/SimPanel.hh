///////////////////////////////////////////////////////////////////////////////
// simulation helpers shared by the SimHits and SimRes modules: the geometry of a
// single tracker panel, a simulated straight track, and the straws hit by the track
//
// DebugMode:
//   bit0: printouts of the line parameters and of the hit straws
//   bit1: hits
//   bit2: geometry
///////////////////////////////////////////////////////////////////////////////
#ifndef __daqana_alg_SimPanel_hh__
#define __daqana_alg_SimPanel_hh__

#include <cmath>
#include <cstdint>
#include <format>
#include <iostream>
#include <memory>
#include <vector>

#include "CLHEP/Random/RandomEngine.h"
#include "CLHEP/Random/RandFlat.h"
#include "CLHEP/Random/RandGauss.h"

#include "CLHEP/Vector/ThreeVector.h"
#include "cetlib_except/exception.h"
#include "Offline/DataProducts/inc/StrawId.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/TrackerConditions/inc/TrackerPanelMap.hh"

namespace mu2e {
  
  class SimPanel {
  public: 
    struct Straw_t {
      StrawId id;
      double  fX;
      double  fY;
      double  fDoca;                        // track to wire distance, for the hit straws
      int     fDrs;                         // drift sign
      int     fHit;                         // 0: if no hit; 1: if there is a hit
      CLHEP::Hep3Vector fMid;               // wire midpoint in the tracker (DS) frame, as in a real ComboHit
    };
    
    struct Line_t {
      double fX0;
      double fY0;
      double fDyDx;
      double fT0;                           // T0 of the simulated track
      double fNx;
      double fNy;
      double fNux;
      double fNuy;
    };
    
    std::vector<Straw_t>  fStraws;

    std::vector<Straw_t*> fHitStraws;

    double fStrawRadius = 2.5;              // mm, set from the module configuration

    int fMnID;                              // Minnesota ID of the panel
    int fPlane;                             // offline unique plane
    int fPanel;                             // offline panel number within the plane
    int fDebugMode = 0;

                                            // random number generators, use the engine owned and seeded by the module
    CLHEP::HepRandomEngine*           fEngine = nullptr;
    std::unique_ptr<CLHEP::RandFlat>  fFlat;
    std::unique_ptr<CLHEP::RandGauss> fGauss;

    double fDyDx0      = 0.4;               // mean slope of the simulated segment, dy/dx
    double fMaxDyDx    = 0.;                // half-range of the uniform slope variation around fDyDx0, event to event; 0: fixed slope
    double fMinDyDx    = 0.;                // slopes with |dy/dx| <= fMinDyDx are excluded (rejection sampling)
    double fX0Mean     = 0.;                // mean X0 of the simulated segment (the line passes through (X0,Y0)), mm
    double fSigX0      = 0.;                // half-range of the uniform X0 variation, event to event, mm; 0: fixed X0
    double fHitSigmaR  = 0.;                // drift radius hitSigmaR (Gaussian), mm; 0: no smearing

//-----------------------------------------------------------------------------
                                            // set the random number engine, owned (and seeded) by the caller, which has to
                                            // outlive SimPanel
    void     SetEngine(CLHEP::HepRandomEngine* Engine) {
      fEngine = Engine;
      fFlat   = std::make_unique<CLHEP::RandFlat >(*Engine);
      fGauss  = std::make_unique<CLHEP::RandGauss>(*Engine);
    }
                                            // smeared drift radius, truncated at 0
    double   SmearRadius(double R);
                                            // initialize the panel geometry (straw coordinates in the panel frame:
                                            // fX=V across the straws, fY=W normal to the panel), call from beginRun
    int      Init(int MnID, Tracker const& Trk, TrackerPanelMap const& Tpm, int DebugMode = 0);
    
    Line_t   line(int BeamMode);
    
    int      SimulateHits(Line_t const& Line);

    int      NHitStraws() { return fHitStraws.size(); }

    Straw_t* HitStraw(int I) { return fHitStraws[I]; }
    
  };
}

#endif
