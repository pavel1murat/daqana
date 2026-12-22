#ifndef __daqana_mod_PSegFinder_module_hh__
#define __daqana_mod_PSegFinder_module_hh__

// Reconstruct per-panel tracker segments from ComboHits assigned to time clusters.
// The segments are event-local in this first version and are not persisted.

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"

#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/DelegatedParameter.h"
#include "canvas/Utilities/InputTag.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/TrackerConditions/inc/TrackerStatus.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/TimeCluster.hh"
#include "Offline/TrackerGeom/inc/Panel.hh"
#include "Offline/TrackerGeom/inc/Plane.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"

#include "daqana/alg/SegmentFit.hh"
#include "daqana/art_obj/TrkSegment.hh"

#include <algorithm>
#include <cstdio>
#include <iomanip>
#include <memory>
#include <string>
#include <vector>

#include "TFolder.h"

#include "daqana/mod/PSegFinderHolder.hh"

#include "Stntuple/mod/TAnaRint.hh"
#include "Stntuple/print/TAnaDump.hh"

namespace mu2e {

  class PSegFinder : public art::EDProducer {
  public:
    struct Config {
      using Name    = fhicl::Name;
      using Comment = fhicl::Comment;
      
      fhicl::Atom<art::InputTag>   chCollTag      {Name("chCollTag"      ), Comment("ComboHit (CH) collection tag")};
      fhicl::Atom<art::InputTag>   tcCollTag      {Name("tcCollTag"      ), Comment("TimeCluster (TC) collection tag")};
      fhicl::Atom<double>          t2d_vDrift     {Name("t2d_vDrift"     ), Comment("Straw drift velocity in mm/ns")};
      fhicl::Atom<double>          t2d_timeOffset {Name("t2d_timeOffset" ), Comment("Drift-time offset in ns")};
      fhicl::Atom<double>          t2d_uDrift     {Name("t2d_uDrift"     ), Comment("Quadratic drift coefficient U in mm/ns^2, R = V*t + U*t^2 (used by fitType 2)"), 0.};
      fhicl::Atom<double>          hitSigmaR      {Name("hitSigmaR"      ), Comment("hit sigma(R), um")};
      fhicl::Atom<int>             minimumHits    {Name("minimumHits"    ), Comment("Minimum hits required to fit a segment")};
      fhicl::Atom<int>             maximumStrawGap{Name("maximumStrawGap"), Comment("Largest gap between hits in one subsegment")};
      fhicl::Atom<int>             interactiveMode{Name("interactiveMode"), Comment("0: none, 1: stop after each event; 2: stop at endJob")};
      fhicl::Atom<std::string>     debugEvent    {Name("debugEvent"), Comment("run:subrun:event; when this event is reached, interactiveMode is set to 1. Empty: off")};
      fhicl::Atom<int>             fitIterations {Name("fitIterations"   ), Comment("max Newton iterations of the final segment fit"), 4};
      fhicl::Atom<double>          fitTolA       {Name("fitTolA"         ), Comment("fit convergence: iteration stops when |da| is below this"), 1.e-6};
      fhicl::Atom<double>          fitTolTau     {Name("fitTolTau"       ), Comment("fit convergence: iteration stops when |dtau| is below this (ns)"), 1.e-3};
      fhicl::Atom<double>          minHitRadius  {Name("minHitRadius"    ), Comment("hits with R<minRadius are excluded from the fit, recomputed at each fit iteration")};
      fhicl::Atom<int>             maxSignPasses {Name("maxSignPasses"), Comment("drift-sign reassignment passes after the final fit (0: off)")};
      fhicl::Atom<bool>            unbiasedResiduals{Name("unbiasedResiduals"), Comment("compute the unbiased residuals SegmentHit::fUbdr (refit without each hit); costs N extra fits per segment"), false};
      fhicl::Atom<int>             fitType        {Name("fitType"        ), Comment("1: SegmentFit (linear drift relation); 2: SegmentFit2 (R = V*t + U*t^2)"), 1};
      fhicl::Atom<bool>            debugMode      {Name("debugMode"      ), Comment("ON/OFF switch for all debug printouts")};
      fhicl::Sequence<std::string> debugBits      {Name("debugBits"      ), Comment("Debug switches in bitN:value form")};
      fhicl::DelegatedParameter    anaDump        {Name("TAnaDump"       ), Comment("TAnaDump parameters"  ) };
    };
    using Parameters = art::EDProducer::Table<Config>;

  private:
//-----------------------------------------------------------------------------
// FCL parameters
//-----------------------------------------------------------------------------
  art::InputTag             chCollTag_;
  art::InputTag             tcCollTag_;
  float                     t2d_vDrift_;          // parameters of T2D : R(T) = V0(T-T0), keep it linear
  float                     t2d_timeOffset_;
  float                     fHitSigmaR;  
  int                       minimumHits_;
  int                       maximumStrawGap_;
  int                       interactiveMode_;
  bool                      debugEventOn_{false};  // debugEvent switch
  unsigned int              debugRun_{0}, debugSubrun_{0}, debugEvent_{0};
  int                       fitType_;             // 1: SegmentFit, 2: SegmentFit2
  bool                      unbiasedResiduals_;
  int                       maxSignPasses_;
  double                    minHitRadius_;
  int                       fitIterations_;
  double                    fitTolA_;             // fit convergence: |da| tolerance
  double                    fitTolTau_;           // fit convergence: |dtau| tolerance (ns)
  bool                      debugMode_;
  bool                      verbose_;
//-----------------------------------------------------------------------------
// other parameters
//-----------------------------------------------------------------------------
  ProditionsHandle<Tracker>            alignedTracker_;
  ProditionsHandle<TrackerStatus>      trackerStatus_h_;
  std::shared_ptr<const TrackerStatus> trackerStatus_;
  int                                  debugBit_[100]{};
//-----------------------------------------------------------------------1------
// the rest
//-----------------------------------------------------------------------------
  int                       runNumber_{-1};
  TAnaRint*                 fAnaRint;
  TAnaDump*                 anaDump_;

  TFolder*                  folder_;

    std::vector<TCanvas*>     canvases_;          // canvases of the segment plots, closed at the end of the event

    std::vector<TrkSegment>   panelSegments_;     // static allocation, to be done once
    std::vector<TrkSegment*>  segments_;          // segments with hits
    std::vector<TrkSegment*>  fFittedSegments;    // segments with converged fits
    const Tracker*            tracker_;

    PSegFinderHolder*            moduleHolder_;   // for interactive use

    const TimeClusterCollection* tcColl_;
    const ComboHitCollection*    chColl_;

  public:
    explicit       PSegFinder(Parameters const& config);
    
    virtual void   beginRun(art::Run&   ArtRun  ) override;
    virtual void   produce (art::Event& ArtEvent) override;
    
    TAnaDump*      anaDump ()      { return anaDump_ ;} 
    int            debugBit(int I) { return debugBit_[I]; }
    void           print  (int DebugBit);

    TrkSegment*    segment(int I) { return segments_[I]; }

    std::vector<TrkSegment*>* segments() { return &segments_; }

    int            nsegments() { return segments_.size(); }
    
    void           plot_segment(int I);
    
    void           print_segment(int I = -1);
    void           closeCanvases();
    
    const Tracker* tracker() { return tracker_; }
    
  };

} // namespace mu2e
#endif
