//
// Initialize the KinKal (Kalman) line fit from track segments found by PSegFinder.
//
// Segments (panel-level straight segments from PSegFinder) are grouped by their time: a group takes all segments
// within segTimeWindow (set in the prolog, 50 ns) of its first segment. For each group, one track is fit from the union of
// the ComboHits of its segments:
//   - the seed line is defined by the segment's ComboHits (3D positions in the DS frame) and times,
//     as in LineFinder: position = centroid of the hits, direction = from the earliest to the latest hit;
//   - the seed trajectory is a KinematicLine, the straw hits and material crossings are built with KKFit::makeStrawHits;
//   - the drift sign (left/right) of each straw hit is taken from the segment (SegmentHit::Drs) and FROZEN:
//     the hit state is set before the fit and the fit algorithms may not change it (see WireHitState::updateable);
//   - the fit is run and the result is saved as a KalSeed, as in KinematicLineFit.
//
// The mapping drift sign -> KinKal state is set by the DrsToLR parameter (lr state = DrsToLR * drs), and must be
// verified against a known event before use: KinKal's DOCA sign follows the particle's angular momentum.
//
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Sequence.h"
#include "fhiclcpp/types/Table.h"
#include "fhiclcpp/types/Name.h"
#include "fhiclcpp/types/Comment.h"
#include "art/Framework/Core/EDProducer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Run.h"
#include "art/Framework/Principal/Handle.h"
#include "cetlib_except/exception.h"

// conditions
#include "Offline/GlobalConstantsService/inc/GlobalConstantsHandle.hh"
#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/TrackerConditions/inc/StrawResponse.hh"
#include "Offline/TrackerConditions/inc/TrackerStatus.hh"
#include "Offline/BFieldGeom/inc/BFieldManager.hh"
#include "Offline/GlobalConstantsService/inc/ParticleDataList.hh"
// geometry
#include "Offline/GeometryService/inc/GeomHandle.hh"
#include "Offline/GeometryService/inc/DetectorSystem.hh"
#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/CalorimeterGeom/inc/Calorimeter.hh"
// data
#include "Offline/DataProducts/inc/PDGCode.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "Offline/RecoDataProducts/inc/KalSeed.hh"
#include "Offline/RecoDataProducts/inc/TrkFitFlag.hh"
#include "daqana/art_obj/TrkSegment.hh"
// KinKal
#include "KinKal/Fit/Track.hh"
#include "KinKal/Fit/Config.hh"
#include "KinKal/Trajectory/KinematicLine.hh"
#include "KinKal/Trajectory/ParticleTrajectory.hh"
#include "KinKal/General/Parameters.hh"
// Mu2eKinKal
#include "Offline/Mu2eKinKal/inc/KKFit.hh"
#include "Offline/Mu2eKinKal/inc/KKFitSettings.hh"
#include "Offline/Mu2eKinKal/inc/KKStrawHit.hh"
#include "Offline/Mu2eKinKal/inc/KKBField.hh"
#include "Offline/Mu2eKinKal/inc/KKFitUtilities.hh"
#include "Offline/Mu2eKinKal/inc/WireHitState.hh"
#include "Offline/Mu2eKinKal/inc/StrawHitUpdaters.hh"

#include <iostream>
#include <map>
#include <memory>
#include <vector>

namespace mu2e {

  using KTRAJ = KinKal::KinematicLine;
  using PTRAJ = KinKal::ParticleTrajectory<KTRAJ>;
  using KKTRK = KKTrack<KTRAJ>;
  using KKSTRAWHIT = KKStrawHit<KTRAJ>;
  using KKSTRAWHITCOL = std::vector<std::shared_ptr<KKSTRAWHIT>>;
  using KKSTRAWXING = KKStrawXing<KTRAJ>;
  using KKSTRAWXINGCOL = std::vector<std::shared_ptr<KKSTRAWXING>>;
  using KKCALOHITCOL = std::vector<std::shared_ptr<KKCaloHit<KTRAJ>>>;
  using PARAMHIT = KinKal::ParameterHit<KTRAJ>;
  using PARAMHITCOL = std::vector<std::shared_ptr<PARAMHIT>>;
  using KKFIT = mu2e::KKFit<KTRAJ>;
  using KKConfig = Mu2eKinKal::KinKalConfig;
  using KKFitConfig = Mu2eKinKal::KKFitConfig;
  using StrawHitIndexCollection = std::vector<StrawHitIndex>;
  using KinKal::DMAT;
  using KinKal::VEC3;
  using KinKal::TimeRange;
  using KinKal::Config;

  class InitKalmanFitter : public art::EDProducer {
    using Name    = fhicl::Name;
    using Comment = fhicl::Comment;

    struct ModuleConfig {
      fhicl::Atom<art::InputTag> comboHitCollection { Name("chCollTag"   ), Comment("ComboHit collection the segments refer to") };
      fhicl::Atom<art::InputTag> segmentCollection  { Name("tsCollTag"   ), Comment("TrkSegment collection from PSegFinder") };
      fhicl::Atom<int>           fitParticle        { Name("fitParticle" ), Comment("PDG code of the particle to fit") };
      fhicl::Atom<float>         seedmom            { Name("seedMomentum"), Comment("Initial momentum value (MeV/c)") };
      fhicl::Sequence<double>    seederrors         { Name("seedErrors"  ), Comment("Initial parameter errors, one per KinKal line parameter") };
      fhicl::Atom<int>           minNHits           { Name("minNHits"    ), Comment("Minimum number of ComboHits in a segment to make a seed") };
      fhicl::Atom<float>         maxChi2Dof         { Name("maxChi2Dof"  ), Comment("Maximum chi2/dof of a segment to make a seed") };
      fhicl::Atom<float>         segTimeWindow      { Name("segTimeWindow"), Comment("Segments whose times (ns) lie within this window of the first segment of a group are fit together as one track") };
      fhicl::Atom<int>           maxGroupSegments   { Name("maxGroupSegments"), Comment("Maximum number of segments in one track group; the rest of the time window starts the next group") };
      fhicl::Atom<int>           drsToLR            { Name("drsToLR"     ), Comment("KinKal left/right state of a hit = DrsToLR * SegmentHit::Drs(). Must be set after verification, see header") };
      fhicl::Atom<int>           printLevel         { Name("printLevel"  ), Comment("print level") };
    };

    struct GlobalConfig {
      fhicl::Table<ModuleConfig> modSettings  { Name("ModuleSettings") };
      fhicl::Table<KKFitConfig>  mu2eSettings { Name("KKFitSettings") };
      fhicl::Table<KKConfig>     fitSettings  { Name("FitSettings") };
    };

    public:
    using Parameters = art::EDProducer::Table<GlobalConfig>;
    explicit InitKalmanFitter(const Parameters& settings);
    virtual ~InitKalmanFitter() {}
    void beginRun(art::Run& run) override;
    void produce(art::Event& event) override;

    private:
    KTRAJ makeSeedTraj(CLHEP::Hep3Vector const& pos, double t0, CLHEP::Hep3Vector const& dir, TimeRange const& range) const;
    bool goodFit(KKTRK const& ktrk) const;

    art::ProductToken<ComboHitCollection>   chcol_T_;
    art::ProductToken<TrkSegmentCollection> segcol_T_;
    ProditionsHandle<StrawResponse>         strawResponse_h_;
    ProditionsHandle<TrackerStatus>         trackerStatus_h_;
    ProditionsHandle<Tracker>               alignedTracker_h_;
    PDGCode::type fpart_;
    float seedmom_;
    int minNHits_;
    float maxChi2Dof_;
    float segTimeWindow_;
    int maxGroupSegments_;
    int drsToLR_;
    int print_;
    DMAT seedcov_;
    double mass_;
    int charge_;
    std::unique_ptr<KKBField> kkbf_;
    KKFIT kkfit_;
    Config config_;
  };

//-----------------------------------------------------------------------------
  InitKalmanFitter::InitKalmanFitter(const Parameters& settings) : art::EDProducer{settings},
    chcol_T_(consumes<ComboHitCollection>(settings().modSettings().comboHitCollection())),
    segcol_T_(consumes<TrkSegmentCollection>(settings().modSettings().segmentCollection())),
    fpart_(static_cast<PDGCode::type>(settings().modSettings().fitParticle())),
    seedmom_(settings().modSettings().seedmom()),
    minNHits_(settings().modSettings().minNHits()),
    maxChi2Dof_(settings().modSettings().maxChi2Dof()),
    segTimeWindow_(settings().modSettings().segTimeWindow()),
    maxGroupSegments_(settings().modSettings().maxGroupSegments()),
    drsToLR_(settings().modSettings().drsToLR()),
    print_(settings().modSettings().printLevel()),
    kkfit_(settings().mu2eSettings()),
    config_(Mu2eKinKal::makeConfig(settings().fitSettings()))
  {
    if (drsToLR_ != 1 && drsToLR_ != -1)
      throw cet::exception("CONFIG") << "mu2e::InitKalmanFitter: DrsToLR must be +1 or -1\n";
    auto const& seederrors = settings().modSettings().seederrors();
    if (seederrors.size() != KinKal::NParams())
      throw cet::exception("CONFIG") << "mu2e::InitKalmanFitter: SeedErrors must have " << KinKal::NParams() << " entries\n";
    for (size_t ipar=0; ipar < seederrors.size(); ++ipar)
      seedcov_[ipar][ipar] = seederrors[ipar]*seederrors[ipar];
    produces<KalSeedCollection>();
    if (print_ > 0) std::cout << config_;
  }

  void InitKalmanFitter::beginRun(art::Run& run) {
    auto const& ptable = GlobalConstantsHandle<ParticleDataList>();
    mass_   = ptable->particle(fpart_).mass();
    charge_ = static_cast<int>(ptable->particle(fpart_).charge());
    GeomHandle<BFieldManager> bfmgr;
    GeomHandle<DetectorSystem> det;
    kkbf_ = std::make_unique<KKBField>(*bfmgr, *det);
  }


  //-----------------------------------------------------------------------------
  void InitKalmanFitter::produce(art::Event& event) {
    GeomHandle<mu2e::Calorimeter> calo_h;
    GeomHandle<mu2e::Tracker> nominalTracker_h;
    auto const& strawresponse = strawResponse_h_.getPtr(event.id());
    auto const& trackerstatus = trackerStatus_h_.getPtr(event.id()).get();
    auto const& tracker       = alignedTracker_h_.getPtr(event.id()).get();

    auto const& chH  = event.getValidHandle<ComboHitCollection>(chcol_T_);
    auto const& chcol = *chH;
    auto const& segH = event.getValidHandle<TrkSegmentCollection>(segcol_T_);
    auto const& segs = *segH;

    auto kkseedcol = std::make_unique<KalSeedCollection>();

    
    // eligible segments, sorted by their absolute time
    std::vector<std::pair<double,size_t>> tsegs;
    for (size_t is = 0; is < segs.size(); ++is) {
      auto const& seg = segs[is];
      if (seg.Chi2Dof() > maxChi2Dof_) continue;
      if (fabs(seg.Ny()) < 0.01) continue;  // skip vertical segments, as in ReadTrkSegments
      tsegs.emplace_back(seg.t0_rec(), is);
    }
    std::sort(tsegs.begin(), tsegs.end());

    // group the segments: a group takes all segments within segTimeWindow_ of its first segment.
    // Each group is fit as one track, from the union of the hits of its segments
    size_t istart = 0;
    while (istart < tsegs.size()) {
      double tgroup = tsegs[istart].first;
      size_t iend = istart;
      while (iend < tsegs.size() && static_cast<int>(iend - istart) < maxGroupSegments_ && tsegs[iend].first - tgroup <= segTimeWindow_) ++iend;

      // hits of all segments of the group: index into the ComboHitCollection and the drift sign.
      // A ComboHit used by more than one segment is kept once, with the drift sign of the first segment
      StrawHitIndexCollection strawHitIdxs;
      std::map<StrawHitIndex,int> drsMap;
      for (size_t ig = istart; ig < iend; ++ig) {
        auto const& seg = segs[tsegs[ig].second];
        for (int ih = 0; ih < seg.NStraws(); ++ih) {
          SegmentHit* sh = seg.Hit(ih);
          if (!sh->IsGood() || sh->fIndex < 0) continue;
          if (sh->Drs() == 0.) continue;
          StrawHitIndex idx = static_cast<StrawHitIndex>(sh->fIndex);
          if (drsMap.find(idx) != drsMap.end()) continue;
          strawHitIdxs.push_back(idx);
          drsMap[idx] = sh->Drs() > 0. ? 1 : -1;
        }
      }
      size_t nsegs = iend - istart;
      istart = iend;
      if (print_ > 0)
        std::cout << "InitKalmanFitter: group of " << nsegs << " segments, " << strawHitIdxs.size() << " hits" << std::endl;
      if (static_cast<int>(strawHitIdxs.size()) < minNHits_) continue;

      // seed: centroid of the hits at their mean time, direction from the earliest to the latest hit
      CLHEP::Hep3Vector pcen(0.,0.,0.);
      double tcen(0.), tmin(1.e10), tmax(-1.e10);
      CLHEP::Hep3Vector pfirst, plast;
      double tfirst(1.e10), tlast(-1.e10);
      for (auto idx : strawHitIdxs) {
        auto const& ch = chcol.at(idx);
        CLHEP::Hep3Vector pos = ch.posCLHEP();
        double t = ch.correctedTime();
        pcen += pos;
        tcen += t;
        if (t < tfirst) { tfirst = t; pfirst = pos; }
        if (t > tlast)  { tlast  = t; plast  = pos; }
        tmin = std::min(tmin,t);
        tmax = std::max(tmax,t);
      }
      pcen /= double(strawHitIdxs.size());
      tcen /= double(strawHitIdxs.size());
      CLHEP::Hep3Vector dir = plast - pfirst;
      if (dir.mag() < 1.e-6) continue;
      dir = dir.unit();

      // time range of the hits, with a small buffer
      constexpr double timeBuffer = 10.0; // ns
      TimeRange range(tmin-timeBuffer, tmax+timeBuffer);
      KTRAJ seedtraj = makeSeedTraj(pcen, tcen, dir, range);
      PTRAJ pseedtraj(seedtraj);

      // straw hits and material crossings from the segment's ComboHits
      KKSTRAWHITCOL strawhits;
      KKSTRAWXINGCOL strawxings;
      if (!kkfit_.makeStrawHits(*tracker, *strawresponse, *kkbf_, pseedtraj, chcol, strawHitIdxs, strawhits, strawxings))
        continue;

      // fix the drift signs of the segment: set the state and freeze it, so that the fit does not change it
      for (auto const& sh : strawhits) {
        if (!sh->hitState().usable()) continue;
        auto ifind = drsMap.find(sh->strawHitIndex());
        if (ifind == drsMap.end()) continue;
        WireHitState whs(ifind->second*drsToLR_ > 0 ? WireHitState::right : WireHitState::left, StrawHitUpdaters::unknown);
        whs.frozen_ = true;
        sh->setState(whs);
      }

      // seed range from the hits, as in KinematicLineFit
      seedtraj.range() = kkfit_.range(strawhits, KKCALOHITCOL(), strawxings);

      // fit
      PARAMHITCOL paramhits;
      KKCALOHITCOL calohits;
      auto kktrk = std::make_unique<KKTRK>(config_, *kkbf_, seedtraj, fpart_, kkfit_.strawHitClusterer(), strawhits, strawxings, calohits, paramhits);
      if (!goodFit(*kktrk)) continue;

      TrkFitFlag fitflag;
      fitflag.merge(TrkFitFlag::hitsOK);
      fitflag.merge(TrkFitFlag::KKLine);
      kkseedcol->push_back(kkfit_.createSeed(*kktrk, fitflag, *calo_h, *nominalTracker_h, *trackerstatus));
      if (print_ > 0)
        std::cout << "InitKalmanFitter: track from " << nsegs << " segments, " << strawHitIdxs.size() << " hits, chi2/dof " << kkseedcol->back().chisquared() << std::endl;
    }

    event.put(std::move(kkseedcol));
  }

  KTRAJ InitKalmanFitter::makeSeedTraj(CLHEP::Hep3Vector const& pos, double t0, CLHEP::Hep3Vector const& dir, TimeRange const& range) const {
    VEC3 bnom(0.0,0.0,0.001); // non-zero value does not affect the fit, but keeps the interface consistent
    KinKal::VEC4 pos4(pos.x(), pos.y(), pos.z(), t0);
    KinKal::MOM4 mom4(seedmom_*dir.x(), seedmom_*dir.y(), seedmom_*dir.z(), mass_);
    KTRAJ seedtraj(pos4, mom4, charge_, bnom, range);
    seedtraj.params().covariance() = seedcov_;
    return seedtraj;
  }

  bool InitKalmanFitter::goodFit(KKTRK const& ktrk) const {
    bool retval = ktrk.fitStatus().usable();
    if (retval) {
      for (auto const& shptr : ktrk.strawHits()) {
        if (shptr->active() && !Mu2eKinKal::inDetector(ktrk.fitTraj().position3(shptr->time()))) {
          retval = false;
          break;
        }
      }
    }
    return retval;
  }

}

DEFINE_ART_MODULE(mu2e::InitKalmanFitter)
