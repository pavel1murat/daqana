///////////////////////////////////////////////////////////////////////////////
// SimHits: simulate one straight track per event through a single tracker panel and
//          put the straw hits of the track into the event as a ComboHitCollection.
//          the reconstruction of the segment is done by the SimRes module
///////////////////////////////////////////////////////////////////////////////
#include <cmath>
#include <format>
#include <memory>
#include <vector>

#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Comment.h"
#include "fhiclcpp/types/Name.h"
#include "fhiclcpp/types/Sequence.h"

#include "art/Framework/Principal/Run.h"
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/TrackerConditions/inc/TrackerPanelMap.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "daqana/alg/SimPanel.hh"
#include "daqana/art_obj/TrkSegment.hh"

namespace mu2e {

class SimHits : public art::EDProducer {
public:
  struct Config {
    using Name    = fhicl::Name;
    using Comment = fhicl::Comment;

    fhicl::Atom<int>    debugMode  {Name("debugMode"  ), Comment("debug bits, see SimPanel.hh")};
    fhicl::Atom<double> vDrift     {Name("vDrift"     ), Comment("drift velocity, mm/ns")};
    fhicl::Atom<double> uDrift     {Name("uDrift"     ), Comment("quadratic drift coefficient U in mm/ns^2: R = V*u + U*u^2, u = drift time; 0: linear"), 0.};
    fhicl::Atom<int>    panelMnID  {Name("panelMnID"  ), Comment("Minnesota ID of the simulated panel")};
    fhicl::Atom<int>    beamMode   {Name("beamMode"   ), Comment("1: line parameters of the odd-reco study")};
    fhicl::Atom<double> dyDx0      {Name("dyDx0"      ), Comment("mean slope dy/dx of the simulated segment"), 0.4};
    fhicl::Atom<double> maxDyDx    {Name("maxDyDx"    ), Comment("half-range of the uniform slope variation around dyDx0, event to event; 0: fixed slope"), 0.};
    fhicl::Atom<double> minDyDx    {Name("minDyDx"    ), Comment("slopes with |dy/dx| <= minDyDx are excluded; must be >= 0"), 0.};
    fhicl::Atom<double> x0         {Name("x0"         ), Comment("mean X0 of the simulated segment (line passes through (X0,0)), mm"), 0.};
    fhicl::Atom<double> sigX0      {Name("sigX0"      ), Comment("half-range of the uniform X0 variation, event to event, mm; 0: fixed X0"), 0.};
    fhicl::Atom<double> hitSigmaR {Name("hitSigmaR" ), Comment("drift radius resolution, mm; 0: no smearing"), 0.};
    fhicl::Atom<int>    seed       {Name("seed"       ), Comment("seed of the random number engine"), 12345};
  };
  using Parameters = art::EDProducer::Table<Config>;

  explicit SimHits(Parameters const& config);

  void beginRun(art::Run& run) override;
  void produce(art::Event& event) override;

private:
  int                 fDebugMode;
  double              fVDrift;
  double              fUDrift;                 // quadratic drift coefficient U, mm/ns^2: R = V*t + U*t^2
  int                 fBeamMode;
  int                 fPanelMnID;

  // inverse of R(u) = V*u + U*u^2: u = 2R/(V + sqrt(V^2 + 4*U*R)); reduces to R/V for U = 0
  double DriftTime(double R) const {
    double d = fVDrift*fVDrift + 4.*fUDrift*R;
    if (d < 0) {
      throw cet::exception("CONFIG") << "SimHits: no drift time for R = " << R << " mm with V = " << fVDrift
                                     << " and U = " << fUDrift << "; need V^2 + 4*U*R >= 0\n";
    }
    return 2.*R/(fVDrift + std::sqrt(d));
  }

  ProditionsHandle<TrackerPanelMap> fTpmHandle;
  ProditionsHandle<Tracker>         fAlignedTracker;   // same (aligned) geometry as used by PSegFinder
  SimPanel                          fSim;
  
};

//-----------------------------------------------------------------------------
SimHits::SimHits(Parameters const& config) : art::EDProducer(config) {
  fDebugMode    = config().debugMode();
  fVDrift       = config().vDrift();
  fUDrift       = config().uDrift();
  fBeamMode     = config().beamMode();
  fPanelMnID    = config().panelMnID();
  fSim.fDyDx0      = config().dyDx0();
  fSim.fMaxDyDx    = config().maxDyDx();
  fSim.fMinDyDx    = config().minDyDx();
  if (fSim.fMinDyDx < 0 or fSim.fMaxDyDx < 0) {
    throw cet::exception("CONFIG") << "SimHits: minDyDx and maxDyDx must be >= 0\n";
  }
  if (fSim.fMaxDyDx > 0 and fSim.fMinDyDx >= std::fabs(fSim.fDyDx0)+fSim.fMaxDyDx) {
    throw cet::exception("CONFIG") << "SimHits: no allowed slope, minDyDx >= |dyDx0|+maxDyDx\n";
  }
  fSim.fX0Mean     = config().x0();
  fSim.fSigX0      = config().sigX0();
  fSim.fHitSigmaR = config().hitSigmaR();
  fSim.Seed(config().seed());

  produces<mu2e::ComboHitCollection>();
  produces<TrkSegmentCollection>();
  produces<SegmentHitCollection>();
}

//-----------------------------------------------------------------------------
// init the panel geometry - once per run, the panel map is a conditions object
//-----------------------------------------------------------------------------
void SimHits::beginRun(art::Run& run) {
  auto const& tpm = fTpmHandle.get(art::EventID(run.run(),0,0));
  // the reconstruction (PSegFinder) uses the aligned tracker, so must the simulation,
  // otherwise the truth and the reconstructed hit coordinates differ by the alignment constants
  auto const& trk = fAlignedTracker.get(art::EventID(run.run(),1,1));
  fSim.Init(fPanelMnID,trk,tpm,fDebugMode);
}

//-----------------------------------------------------------------------------
void SimHits::produce(art::Event& event) {

  SimPanel::Line_t line = fSim.line(fBeamMode);
  
  fSim.SimulateHits(line);

  auto chc  = std::make_unique<mu2e::ComboHitCollection>();
  auto sghc = std::make_unique<SegmentHitCollection>();

  int nhits = fSim.NHitStraws();
  
  for (int i=0; i<nhits; ++i) {
    SimPanel::Straw_t const* s = fSim.HitStraw(i);
    
                                        // drift time from the (smeared) radius: R = V*u + U*u^2, u = t - T0
    double tmeas  = line.fT0+DriftTime(fSim.SmearRadius(s->fDoca));

    mu2e::ComboHit ch;
    ch._sid                        = s->id;
    ch._eend                       = mu2e::StrawEnd::cal;
    ch._etime[mu2e::StrawEnd::cal] = tmeas;
    ch._time                       = tmeas;
    ch._ptime                      = 0;
                                        // ComboHit positions are in the tracker (DS) frame, the segment reconstruction
                                        // transforms them to the panel frame (TrkSegment::InitHits) - don't pre-transform
    ch._pos                        = s->fMid;
    ch._nsh                        = 1;
    ch._flag.merge(StrawHitFlag::energysel);
    ch._edep                       = 0.001;

    if (fDebugMode != 0) {
      std::cout << std::format("simulated ComboHit: sid:{} ch.etime:{} ch.ptime:{} ch.pos:{:10.3f} {:10.3f} {:10.3f}\n",
                               ch._sid.asUint16(),ch._etime[mu2e::StrawEnd::cal],ch._ptime,
                               ch.pos().x(),ch.pos().y(),ch.pos().z());
    }
    chc->push_back(ch);

    // now add a segment hit - save MC truth
    SegmentHit hit;

    hit.drs = s->fDrs;

    sghc->push_back(hit);
    
  }

  event.put(std::move(chc ));
  event.put(std::move(sghc));

//-----------------------------------------------------------------------------
// the simulated line (truth) as a single TrkSegment: tan=dy/dx, b=y(x=0)=Y0-dydx*X0;
// fXMean=fYMean=fTMean=0 (set below, Clear() does not), so t0_rec()=T0 and y0_rec()=y(x=0)
//-----------------------------------------------------------------------------
  auto segs = std::make_unique<TrkSegmentCollection>();
  TrkSegment seg(fSim.fPlane,fSim.fPanel);
  seg.fXMean       = 0;
  seg.fYMean       = 0;
  seg.fTMean       = 0;
  seg.fNTransitions= 0;
  seg.fPar         = {};
  seg.fPar.a       = line.fDyDx;
  seg.fPar.b       = line.fY0-line.fDyDx*line.fX0;   // y(x=0)
  seg.fPar.tau     = line.fT0;
  seg.fPar.nx      = line.fNx;
  seg.fPar.ny      = line.fNy;
  seg.fPar.chi2dof = 0;
  seg.fTangentLine = seg.fPar;
  seg.fPar4        = seg.fPar;
  seg.fNGoodHits   = nhits;
  segs->push_back(seg);
  event.put(std::move(segs));
}

}  // namespace mu2e

DEFINE_ART_MODULE(mu2e::SimHits)
