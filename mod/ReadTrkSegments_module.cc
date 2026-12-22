///////////////////////////////////////////////////////////////////////////////
// ReadTrkSegments: test module, reads a collection of TrkSegments from the input file
//                  and prints the segments with their hits; the hits are resolved
//                  through their index in the ComboHitCollection of the file.
//
// histograms: booked in beginRun, one directory per run, run_<N>, with a set of
//             histograms per event (evt_<i>) and per segment (seg_<i>) for each set i.
//             The sets are switched on with the booking flags in book_histograms;
//             they are filled in analyze.
// debugBit_[3] : print segments
// debugBit_[4] : debug, per fill_pnl_histograms entry
// debugBit_[5] : debug, print outliers indr vs doca
///////////////////////////////////////////////////////////////////////////////
#include <format>
#include <iostream>

#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "art/Framework/Principal/Run.h"
#include "art_root_io/TFileDirectory.h"
#include "art_root_io/TFileService.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Comment.h"
#include "fhiclcpp/types/Name.h"
#include "cetlib_except/exception.h"
#include "TH1.h"
#include "TH2.h"

#include "Offline/ProditionsService/inc/ProditionsHandle.hh"
#include "Offline/TrackerConditions/inc/TrackerStatus.hh"

#include "Offline/TrackerGeom/inc/Tracker.hh"
#include "Offline/RecoDataProducts/inc/ComboHit.hh"
#include "daqana/art_obj/TrkSegment.hh"

#include "TRACE/tracemf.h"
#define  TRACE_NAME "ReadTrkSegments"

namespace mu2e {

class ReadTrkSegments : public art::EDAnalyzer {
public:
  enum {
    kNEffHistSets  = 100,
    kNEvtHistSets  = 100,
    kNPnlHistSets  = 216,
    kNSegHistSets  = 100,
    kNSlotHistSets =  18,               // one per slot
  };

//-----------------------------------------------------------------------------
// FCL parameters
//-----------------------------------------------------------------------------
  struct Config {
    using Name    = fhicl::Name;
    using Comment = fhicl::Comment;

    fhicl::Atom<art::InputTag>   tsCollTag   {Name("tsCollTag"   ), Comment("the collection of TrkSegments to read")};
    fhicl::Atom<art::InputTag>   simTsCollTag{Name("simTsCollTag"), Comment("Sim collection of TrkSegments to read")};
    fhicl::Atom<int>             minPanel    {Name("minPanel"    ), Comment("min panel number (0-215)")};
    fhicl::Atom<int>             maxPanel    {Name("maxPanel"   ), Comment("max panel number (0-215)")};
    fhicl::Atom<int>             minSegNHits {Name("minSegNHits"), Comment("min NHits on a good segment")};
    fhicl::Atom<bool>            debugMode   {Name("debugMode"  ), Comment("ON/OFF switch for all debug printouts")};
    fhicl::Sequence<std::string> debugBits  { Name("debugBits"  ), Comment("Debug switches in bitN:value form")};
  };
  using Parameters = art::EDAnalyzer::Table<Config>;

  art::InputTag fTsCollTag;
  art::InputTag fSimTsCollTag;
  int           fMinPanel;
  int           fMaxPanel;
  int           fMinSegNHits;
  bool          fDebugMode;
  int           debugBit_[100]{};
//-----------------------------------------------------------------------------
// parameters of an event and of a segment, to be used by the histograms
//-----------------------------------------------------------------------------
  struct EffPar_t {
    int  ip216;                         // offline panel number in the range [0,215]
  };

  struct EvtPar_t {
    int  nseg;
  };

  struct HitPar_t {
    int   hitp;
    float seg_dydx;                       // segment dydx, need for alignment
  };

  struct SegPar_t {
    float ddydx;
    float dt0;
  };

  struct SlotPar_t {
    float x;
  };

//-----------------------------------------------------------------------------
// histogram records
//-----------------------------------------------------------------------------
  struct EffHist_t {
    TH1F* h_num  [216];                // number of segments per event
    TH1F* h_den  [216];                // number of segments per event
    TH1F* h_r_num[216];
    TH1F* h_r_den[216];
  };

  struct EvtHist_t {
    TH1F* h_nseg;                    // number of segments per event
    TH1F* h_nseg_close;              // number of close segments
    TH1F* h_nts6;                     // number of segments per event
    TH1F* h_nts6_close;               // number of segments per event
  };

  struct PnlHist_t {
    TH1F* h_dr [96][2];                   // left and right residuals
    TH1F* h_udr[96][2];                   // left and right "unbiased" residuals
    TH1F* h_dr2[96][2];                   // up and down residuals
    TH2F* h_dr_vs_doca;                   // drift vel
    TH2F* h_udr_vs_doca;                  // drift vel
    TH1F* h_occup;
    TH1F* h_seg_nhits;
    TH1F* h_seg_chi2d;
    TH1F* h_seg_dydx;
  };

  struct SegHist_t {
    TH1F* h_nhits_all;                     // number of hits with a ComboHit per segment
    TH1F* h_chi2d_all;                     // chi2/dof per segment
    TH1F* h_dydx_all;
    TH1F* h_ddydx_all;
    TH1F* h_dt0_all;
  };

  struct SlotHist_t {
    TH1F* h_dt_seg[12][12];
    TH1F* h_dydx_res[12][12];          // [p12_hi][p12_lo], lo<hi: dY/dX(hi in lo frame) - dY/dX(lo)
    TH1F* h_dy_res  [12][12];          // [p12_hi][p12_lo], lo<hi: Y(hi at local X=0 of lo) - Y(lo at X=0)
  };

  struct Hist_t {
    EffHist_t*  eff [kNEffHistSets];
    EvtHist_t*  evt [kNEvtHistSets];
    PnlHist_t*  pnl [216];
    SegHist_t*  seg [kNSegHistSets];
    SlotHist_t* slot[kNSlotHistSets];
  };
//-----------------------------------------------------------------------------
// other parameters
//-----------------------------------------------------------------------------
  int                         fRunNumber;
  Hist_t*                     fHist;
  bool                        fHistogramsBooked;

  int                         fNTs;     // number of track segments
  int                         fNTsClose;
  int                         fNTs6;
  int                         fNTs6Close;

  const ComboHitCollection*   fChColl;  // the ComboHits of the current event
  const TrkSegmentCollection* fSimTsColl; // simulated segment collection, if any

  std::vector<EvtPar_t>       fEvtPar;  // event parameters, for the event histograms
  std::vector<SegPar_t>       fSegPar;  // segment parameters, one per segment of the current event

  std::vector<TrkSegment>     fListOfSegments;
  std::vector<TrkSegment*>    fListOfTs6; // segments with Nhits>=6, not owned
  
  const art::Event*           fEvent;
  const TrkSegment*           fSimTs;
//-----------------------------------------------------------------------------
// other parameters
//-----------------------------------------------------------------------------
  ProditionsHandle<Tracker>            fAlignedTracker;
  ProditionsHandle<TrackerStatus>      fTrackerStatusH;
  std::shared_ptr<const TrackerStatus> fTrackerStatus;
  const Tracker*                       fTracker;


  //  int                                  debugBit_[100]{};

  explicit ReadTrkSegments(Parameters const& config);

  void beginRun(art::Run const& ArtRun) override;
  void analyze(art::Event const& event) override;

  art::InputTag comboHitTagOf(art::ValidHandle<TrkSegmentCollection> const& SegH, art::Event const& Event) const;

  void book_eff_histograms (EffHist_t*  Hist, int RunNumber, art::TFileDirectory* Dir);
  void book_evt_histograms (EvtHist_t*  Hist, int RunNumber, art::TFileDirectory* Dir);
  void book_pnl_histograms (PnlHist_t*  Hist, int RunNumber, art::TFileDirectory* Dir);
  void book_seg_histograms (SegHist_t*  Hist, int RunNumber, art::TFileDirectory* Dir);
  void book_slot_histograms(SlotHist_t* Hist, int RunNumber, art::TFileDirectory* Dir);
  void book_histograms     (int RunNumber);

  void fill_eff_histograms (EffHist_t*  Hist, SegmentHit* Hit, EffPar_t* EffP);
  void fill_evt_histograms (EvtHist_t*  Hist, EvtPar_t* EvtP);
  void fill_pnl_histograms (PnlHist_t*  Hist, const SegmentHit* Hit, HitPar_t*  HitP);
  void fill_seg_histograms (SegHist_t*  Hist, const TrkSegment* Seg, SegPar_t*  SegP);
  void fill_slot_histograms(SlotHist_t* Hist, const TrkSegment* Seg, SlotPar_t* SlotP);
  void fill_histograms();

  void Debug(int DebugBit);
};


//-----------------------------------------------------------------------------
ReadTrkSegments::ReadTrkSegments(Parameters const& config) :
  art::EDAnalyzer(config),
  fRunNumber(-1),
  fHist(nullptr),
  fNTs(0),
  fChColl(nullptr) {

  fSimTs        = nullptr;
  fTsCollTag    = config().tsCollTag();
  fSimTsCollTag = config().simTsCollTag();
  fMinPanel     = config().minPanel();
  fMaxPanel     = config().maxPanel();
  fMinSegNHits  = config().minSegNHits();
  fDebugMode    = config().debugMode();

  fHistogramsBooked = false;
  
  for (auto const& setting : config().debugBits()) {
    int index = -1;
    int value = 0;
    int consumed = 0;
    if (std::sscanf(setting.c_str(), "bit_%02d:%d%n", &index, &value, &consumed) != 2 ||
        setting[consumed] != '\0' || index < 0 || index >= 100) {
      std::cout << "ReadTrkFragments" << "Ignoring invalid debug bit setting '" << setting
                                       << "' (expected bitN:value with 0 <= N < 100)";
      continue;
    }
    debugBit_[index] = value;
  }
  
  consumes<TrkSegmentCollection>(fTsCollTag);
                                        // the ComboHit collection is found from the provenance, see comboHitTagOf
  consumesMany<mu2e::ComboHitCollection>();
}

//-----------------------------------------------------------------------------
// the ComboHit collection the segments were made from: the parents of the segment collection
// are the products read by its producer, the ComboHit collection is one of them
//-----------------------------------------------------------------------------
art::InputTag ReadTrkSegments::comboHitTagOf(art::ValidHandle<TrkSegmentCollection> const& SegH, art::Event const& Event) const {
  art::TypeID const chType(typeid(mu2e::ComboHitCollection));
  for (art::ProductID const& pid : SegH.provenance()->parentage().parents()) {
    auto const desc = Event.getProductDescription(pid);
    if (desc and (desc->friendlyClassName() == chType.friendlyClassName())) {
      return art::InputTag(desc->moduleLabel(),desc->productInstanceName(),desc->processName());
    }
  }
  throw cet::exception("ReadTrkSegments") << "no ComboHitCollection among the parents of " << fTsCollTag << "\n";
}

//-----------------------------------------------------------------------------
void ReadTrkSegments::book_eff_histograms(EffHist_t* Hist, int RunNumber, art::TFileDirectory* Dir) {

  std::string prefix = std::format("run number %6d",RunNumber);

  for (int i=0; i<216; i++) {
    Hist->h_num[i] = Dir->make<TH1F>(Form("num_%03d",i),Form("%s: panel %03d (num)",prefix.data(),i),100,0,100);
    Hist->h_den[i] = Dir->make<TH1F>(Form("den_%03d",i),Form("%s: panel %03d (den)",prefix.data(),i),100,0,100);

    Hist->h_r_num[i] = Dir->make<TH1F>(Form("r_num_%03d",i),Form("%s: panel %03d (num)",prefix.data(),i),50,0,2.5);
    Hist->h_r_den[i] = Dir->make<TH1F>(Form("r_den_%03d",i),Form("%s: panel %03d (den)",prefix.data(),i),50,0,2.5);
  }
}

//-----------------------------------------------------------------------------
void ReadTrkSegments::book_evt_histograms(EvtHist_t* Hist, int RunNumber, art::TFileDirectory* Dir) {
  Hist->h_nseg       = Dir->make<TH1F>("nseg","N segments per event",20,0,20);
  Hist->h_nseg_close = Dir->make<TH1F>("nseg_close","N segments close in time",20,0,20);
  Hist->h_nts6       = Dir->make<TH1F>("nts6","N segments Nh>=6"    ,20,0,20);
  Hist->h_nts6_close = Dir->make<TH1F>("nts6_close","N segments Nh>=6 close in time",20,0,20);
}

//-----------------------------------------------------------------------------
void ReadTrkSegments::book_pnl_histograms(PnlHist_t* Hist, int RunNumber, art::TFileDirectory* Dir) {
  std::string name;
  std::string title;
  for (int is=0; is<96; is++) {
    for (int i=0; i<2; i++) {
      name  = std::format("dr_{:02d}_{}",is,i);
      title = std::format("dr straw:{:02d} dright_sign:{}",is,i);
      Hist->h_dr[is][i] = Dir->make<TH1F>(name.data(),title.data(),500,-2.5,2.5);
      
      name  = std::format("dr2_{:02d}_{}",is,i);
      if   (i == 0) title = std::format("dr2 straw:{:02d} seg_dydx > 0",is);
      else          title = std::format("dr2 straw:{:02d} seg_dydx < 0",is);
      Hist->h_dr2[is][i] = Dir->make<TH1F>(name.data(),title.data(),500,-2.5,2.5);

      name  = std::format("udr_{:02d}_{}",is,i);
      title = std::format("udr straw:{:02d} dright_sign:{}",is,i);
      Hist->h_udr[is][i] = Dir->make<TH1F>(name.data(),title.data(),500,-2.5,2.5);
      
    }
  }
  
  name   = std::format("dr_vs_doca");
  title  = std::format("dr vs doca");
  Hist->h_dr_vs_doca = Dir->make<TH2F>(name.data(),title.data(),300,0,3,500,-2.5,2.5);

  name   = std::format("udr_vs_doca");
  title  = std::format("udr vs doca");
  Hist->h_udr_vs_doca = Dir->make<TH2F>(name.data(),title.data(),300,0,3,500,-2.5,2.5);

  name   = std::format("occup");
  title  = std::format("panel occupancy");
  Hist->h_occup = Dir->make<TH1F>(name.data(),title.data(),96,0,96);
  
  name  = std::format("seg_nhits");
  title = std::format("segment nhits");
  Hist->h_seg_nhits = Dir->make<TH1F>(name.data(),title.data(),60,0,60);

  name  = std::format("seg_chi2d");
  title = std::format("segment chi2d panel");
  Hist->h_seg_chi2d = Dir->make<TH1F>(name.data(),title.data(),100,0,50);

  name  = std::format("seg_dydx");
  title = std::format("segment dydx panel");
  Hist->h_seg_dydx = Dir->make<TH1F>(name.data(),title.data(),100,-0.5,0.5);
}

//-----------------------------------------------------------------------------
void ReadTrkSegments::book_seg_histograms(SegHist_t* Hist, int RunNumber, art::TFileDirectory* Dir) {
  std::string name, title;
  
  Hist->h_nhits_all = Dir->make<TH1F>("nhits_all","number of hits with a ComboHit, all panels"    ,60,0,60);
  Hist->h_chi2d_all = Dir->make<TH1F>("chi2d_all","chi2/dof per segment, all panels"              ,100,0,20);
  Hist->h_dydx_all  = Dir->make<TH1F>("dydx_all" ,"dy/dx in the fit system, all panels"           ,500,-0.25,0.25);
  Hist->h_ddydx_all = Dir->make<TH1F>("ddydx_all","dy/dx-dy/dx(sim) in the fit system, all panels",500,-0.1,0.1);
  Hist->h_dt0_all   = Dir->make<TH1F>("dt0_all"  ,"T0-T0(sim) in the fit system, all panels"      ,200,-10,10);
}

//-----------------------------------------------------------------------------
void ReadTrkSegments::book_slot_histograms(SlotHist_t* Hist, int RunNumber, art::TFileDirectory* Dir) {
  std::string name, title;

  for (int i1=0; i1<11; i1++) {
    for (int i2=i1+1; i2<12; i2++) {
      // dt_seg_i2i1 = t(i2)-t(i1)
      name  = std::format("dt_seg_{:02d}{:02d}",i2,i1);
      title = std::format("dt = T({:02d})-T({:02d})",i2,i1);
      TH1F* h = Dir->make<TH1F>(name.data(),title.data(),250,-25,25);
      Hist->h_dt_seg[i2][i1] = h;
    }
  }

  // one set per unordered pair of distinct panels (i1<i2): 66 pairs;
  // (j,i) is the same residual up to the sign, and (i,i) is zero
  for (int i1=0; i1<11; i1++) {
    for (int i2=i1+1; i2<12; i2++) {
      name  = std::format("dydx_res_{:02d}{:02d}",i2,i1);
      title = std::format("dY/dX: S({:02d}) - S({:02d}) in S({:02d}) frame",i2,i1,i1);
      Hist->h_dydx_res[i2][i1] = Dir->make<TH1F>(name.data(),title.data(),400,-0.02,0.02);

      name  = std::format("dy_res_{:02d}{:02d}",i2,i1);
      title = std::format("dY at local X=0: S({:02d}) - S({:02d}) [mm]",i2,i1);
      Hist->h_dy_res[i2][i1] = Dir->make<TH1F>(name.data(),title.data(),200,-100,100);
    }
  }
}

//-----------------------------------------------------------------------------
// the sets switched on: event set 0 and segment set 0; the other sets are booked by
// setting their flag to 1, and then filled in fill_histograms
//-----------------------------------------------------------------------------
void ReadTrkSegments::book_histograms(int RunNumber) {

  art::ServiceHandle<art::TFileService> tfs;
  TH1::AddDirectory(kFALSE);

  //  art::TFileDirectory run_dir = tfs->mkdir(std::format("run_{}",RunNumber));

  fHist = new Hist_t();
  for (int i=0; i<kNEvtHistSets; i++) fHist->evt[i] = nullptr;
  for (int i=0; i<kNSegHistSets; i++) fHist->seg[i] = nullptr;
  
//-----------------------------------------------------------------------------
// book efficiency histograms
//-----------------------------------------------------------------------------
  int book_eff_histset[kNEffHistSets];
  for (int i=0; i<kNEffHistSets; i++) book_eff_histset[i] = 0;

  book_eff_histset[0] = 1;              // all events
  book_eff_histset[1] = 0;              // reserved

  for (int i=0; i<kNEffHistSets; i++) {
    if (book_eff_histset[i] != 0) {
      //      art::TFileDirectory dir = run_dir.mkdir(std::format("eff_{}",i));
      art::TFileDirectory dir = tfs->mkdir(std::format("eff_{}",i));
      fHist->eff[i] = new EffHist_t;
      book_eff_histograms(fHist->eff[i],RunNumber,&dir);
    }
  }

//-----------------------------------------------------------------------------
// book event histograms
//-----------------------------------------------------------------------------
  int book_evt_histset[kNEvtHistSets];
  for (int i=0; i<kNEvtHistSets; i++) book_evt_histset[i] = 0;

  book_evt_histset[0] = 1;              // all events
  book_evt_histset[1] = 0;              // reserved

  for (int i=0; i<kNEvtHistSets; i++) {
    if (book_evt_histset[i] != 0) {
      art::TFileDirectory dir = tfs->mkdir(std::format("evt_{}",i));
      fHist->evt[i] = new EvtHist_t;
      book_evt_histograms(fHist->evt[i],RunNumber,&dir);
    }
  }

//-----------------------------------------------------------------------------
// book panel histograms
//-----------------------------------------------------------------------------
  int book_pnl_histset[kNPnlHistSets];
  for (int i=0; i<kNPnlHistSets; i++) book_pnl_histset[i] = 0;

  for (int i=fMinPanel; i<fMaxPanel+1; i++) {
    book_pnl_histset[i] = 1;              // all events
  }

  for (int i=0; i<kNPnlHistSets; i++) {
    if (book_pnl_histset[i] != 0) {
      art::TFileDirectory dir = tfs->mkdir(std::format("pnl_{:03d}",i));
      fHist->pnl[i] = new PnlHist_t;
      book_pnl_histograms(fHist->pnl[i],RunNumber,&dir);
    }
  }

//-----------------------------------------------------------------------------
// book segment histograms
//-----------------------------------------------------------------------------
  int book_seg_histset[kNSegHistSets];
  for (int i=0; i<kNSegHistSets; i++) book_seg_histset[i] = 0;

  book_seg_histset[0] = 1;              // all segments
  book_seg_histset[1] = 1;              // nhits > 10
  book_seg_histset[2] = 1;              // nhits > 15

  for (int i=0; i<kNSegHistSets; i++) {
    if (book_seg_histset[i] != 0) {
      art::TFileDirectory dir = tfs->mkdir(std::format("seg_{}",i));
      fHist->seg[i] = new SegHist_t;
      book_seg_histograms(fHist->seg[i],RunNumber,&dir);
    }
  }
//-----------------------------------------------------------------------------
// book slot histograms
//-----------------------------------------------------------------------------
  int book_slot_histset[kNSlotHistSets];
  for (int i=0; i<kNSlotHistSets; i++) book_slot_histset[i] = 1;

  for (int i=0; i<kNSlotHistSets; i++) {
    if (book_slot_histset[i] != 0) {
      art::TFileDirectory dir = tfs->mkdir(std::format("slot_{}",i));
      fHist->slot[i] = new SlotHist_t;
      book_slot_histograms(fHist->slot[i],RunNumber,&dir);
    }
  }
}

//-----------------------------------------------------------------------------
// art calls beginRun for each new run in the input
//-----------------------------------------------------------------------------
void ReadTrkSegments::beginRun(art::Run const& ArtRun) {
  int rn = ArtRun.run();
  if (rn == fRunNumber) return;
  fRunNumber = rn;
  
  // book histograms only once
  if (not fHistogramsBooked) {
    book_histograms(rn);
    fHistogramsBooked = true;
  }

  art::EventID eid(rn,1,1);
  fTracker = fAlignedTracker.getPtr(eid).get();

}

//-----------------------------------------------------------------------------
  void ReadTrkSegments::fill_eff_histograms(EffHist_t* Hist, SegmentHit* Hit, EffPar_t* EffP) {
    int panel = EffP->ip216;
    int straw = Hit->Straw();
    Hist->h_den[panel]->Fill(straw);
    if (Hit->ComboHit() != nullptr) {
      // there is a [some] hit in this straw
      Hist->h_num[panel]->Fill(straw);
    }

    float doca = Hit->Doca();
    Hist->h_r_den[panel]->Fill(doca);
    if (Hit->ComboHit() != nullptr) {
      Hist->h_r_num[panel]->Fill(doca);
    }
  }
  

//-----------------------------------------------------------------------------
  void ReadTrkSegments::fill_evt_histograms(EvtHist_t* Hist, EvtPar_t* EvtP) {
  Hist->h_nseg->Fill(EvtP->nseg);
  Hist->h_nseg_close->Fill(fNTsClose);
  Hist->h_nts6->Fill(fNTs6);
  Hist->h_nts6_close->Fill(fNTs6Close);
}

//-----------------------------------------------------------------------------
// use only segments with N>=10 hits here
//-----------------------------------------------------------------------------
  void ReadTrkSegments::fill_pnl_histograms(PnlHist_t* Hist, const SegmentHit* Hit, HitPar_t* HitP) {
    int is = Hit->Straw();
    float doca = fabs(Hit->Doca());
    float dr  = Hit->R()-doca;
    float udr = Hit->Ubdr();
    if (fDebugMode and debugBit_[4]) {
      std::cout << std::format("[ReadTrkSegments::fill_pnl_histograms] Hit plane:panel:straw:{:02d}:{:d}:{:02d} R:{:10.3f} doca:{:10.3f} dr:{:10.3f} Hit->Drs:{} fMask:{:#x}\n",
                               Hit->Sid().plane(),Hit->Sid().panel(),Hit->Sid().straw(),
                               Hit->R(),Hit->Doca(),dr,Hit->Drs(),Hit->fMask);
    }

    Hist->h_dr_vs_doca->Fill (doca,dr);
    Hist->h_udr_vs_doca->Fill(doca,udr);
    Hist->h_occup->Fill(is);

    if (doca > 0.5) {
      // plot residuals only for hits with well defined radius and drift sign
      if (Hit->Drs() > 0) {
        Hist->h_dr [is][0]->Fill(dr);
        Hist->h_udr[is][0]->Fill(udr);
      }
      else if (Hit->Drs() < 0) {
        Hist->h_dr [is][1]->Fill(dr);
        Hist->h_udr[is][1]->Fill(udr);
      }
      // the difference of the two residuals below is sensitive to the displacement in X_fit direction
      if (HitP->seg_dydx*Hit->Drs() > 0) {
        Hist->h_dr2[is][0]->Fill(dr);
      }
      else {
        Hist->h_dr2[is][1]->Fill(dr);
      }
    }
    
    if (fDebugMode and debugBit_[5]) {
      if ((doca > 2.5) and (dr < 0.6)) {
        std::cout << std::format("ReadTrkSegments bit_05 : {:6d}:{:6d}:{:8d} doca:{:10.3f} dr:{:10.3f}\n",
                                 fEvent->run(),fEvent->subRun(),fEvent->event(),doca,dr);
      }
    }
  }

//-----------------------------------------------------------------------------
  void ReadTrkSegments::fill_seg_histograms(SegHist_t* Hist, const TrkSegment* Seg, SegPar_t* SegP) {
    Hist->h_nhits_all->Fill(Seg->NHitsWithComboHit());
    Hist->h_chi2d_all->Fill(Seg->Chi2Dof());
    Hist->h_dydx_all->Fill(Seg->DyDx());
                                        // residuals from MC
    Hist->h_ddydx_all->Fill(SegP->ddydx);
    Hist->h_dt0_all->Fill(SegP->dt0);
  }

//-----------------------------------------------------------------------------
void ReadTrkSegments::fill_histograms() {

  fEvtPar[0].nseg = fNTs;
  fill_evt_histograms(fHist->evt[0],&fEvtPar[0]);

  for (int is=0; is<fNTs; ++is) {
    TrkSegment const* seg = &fListOfSegments.at(is);
    SegPar_t*        segp = &fSegPar[is];
    int p216 = seg->P216();
    fill_seg_histograms(fHist->seg[0],seg,segp);
    int nh = seg->NHitsWithComboHit();
    if (nh >= 10) {
      fill_seg_histograms(fHist->seg[1],seg,segp);
      fHist->pnl[p216]->h_seg_nhits->Fill(seg->NHitsWithComboHit());
      fHist->pnl[p216]->h_seg_chi2d->Fill(seg->Chi2Dof());
      fHist->pnl[p216]->h_seg_dydx->Fill(seg->DyDx());
    }
    else if (nh >= 15) {
      fill_seg_histograms(fHist->seg[2],seg,segp);
    }
  }
//-----------------------------------------------------------------------------
// now - fill efficiency histograms
//-----------------------------------------------------------------------------
  EffPar_t effp;
  HitPar_t hitp;
  for (int is=0; is<fNTs; ++is) {
    TrkSegment const* seg = &fListOfSegments[is];
    //    if (seg->NHitsWithComboHit() < 10) continue;
    if (seg->NHitsWithComboHit() < fMinSegNHits) continue;
//-----------------------------------------------------------------------------
// use only segments with sufficient number of hits (default: 10) 
//-----------------------------------------------------------------------------
    if (fDebugMode and debugBit_[4]) {
      std::cout << std::format("[ReadTrkSegments] segment index:{} nhits:{}\n", is, seg->NHitsWithComboHit());
    }
    if (seg->Chi2Dof()           > 10) continue;
    // skip vertical segments
    if (fabs(seg->Ny()) < 0.01) continue;

    int plane = seg->Plane();
    int panel = seg->Panel();
    int p216  = 6*plane+panel;

    effp.ip216 = p216;
//-----------------------------------------------------------------------------
// the first and the last hits are always present, therefore they should not be used
// for the efficiency determination
//-----------------------------------------------------------------------------
    hitp.seg_dydx = seg->DyDx(); 
    int nstraws = seg->NStraws();
    for (int is=1; is<nstraws-1; ++is) {
      SegmentHit* hit = seg->Hit(is);
      // a straw with a long-term or short-term status flag is filled with light gray
      bool good_straw = fTrackerStatus->strawStatus(StrawId(plane,panel,hit->Straw())).empty();
      
      if (not good_straw) continue;
      double doca = hit->Doca();
      if (doca < 2.5) {
        //expect to have a hit
        fill_eff_histograms(fHist->eff[0],hit,&effp);
      }
    }

    for (int is=0; is<nstraws; ++is) {
      SegmentHit* hit = seg->Hit(is);
      // a straw with a long-term or short-term status flag is filled with light gray
      bool good_straw = fTrackerStatus->strawStatus(StrawId(plane,panel,hit->Straw())).empty();
      
      if (not good_straw) continue;
      // these histograms have to be filled for straws with hits
      if (hit->ComboHit() == nullptr) continue;

      // the rest are not booked
      if ((p216 >= fMinPanel) and (p216 <= fMaxPanel)) {
        fill_pnl_histograms(fHist->pnl[p216],hit,&hitp);
      }
    }
  }
  
//-----------------------------------------------------------------------------
// two-segment histograms, for delta(T) use all reasonable ones
//-----------------------------------------------------------------------------
  for (int is1=0; is1<fNTs-1; ++is1) {
    TrkSegment const* seg1 = &fListOfSegments[is1];
    if (seg1->Chi2Dof()           > 10) continue;
    // skip vertical segments
    if (fabs(seg1->Ny()) < 0.01) continue;

    int plane1 = seg1->Plane();
    int slot1  = plane1 / 2;
    int p12_1  = seg1->Panel() + (plane1 % 2)*6;
    
    for (int is2=is1+1; is2<fNTs; ++is2) {
      TrkSegment const* seg2 = &fListOfSegments[is2];
      if (seg2->Chi2Dof()           > 10) continue;
      // skip vertical segments
      if (fabs(seg2->Ny()) < 0.01) continue;

      int plane2 = seg2->Plane();
      int slot2  = plane2 / 2;
      int p12_2  = seg2->Panel() + (plane2 % 2)*6;
      // so far, only within one station
      if (slot2 != slot1)  continue;
      float dt = seg2->T0()-seg1->T0();
      if (fabs(dt) > 50) continue;
      
      if (p12_2 > p12_1) {
        fHist->slot[slot2]->h_dt_seg[p12_2][p12_1]->Fill(dt);
      }
      else if (p12_2 < p12_1) {
        fHist->slot[slot2]->h_dt_seg[p12_1][p12_2]->Fill(-dt);
      }
    }
  }

//-----------------------------------------------------------------------------
// residuals between segments in the same station: for each segment S1 (reference),
// loop over all other segments S2 in the station, map the S2 line into the panel
// frame of S1 and compare its slope and its Y at the local X=0 of S1
// (the panel frame of a segment: X = posl.y, Y = posl.z, line: Y = DyDx*X + Y0)
//-----------------------------------------------------------------------------
  for (int is1=0; is1<fNTs; ++is1) {
    TrkSegment const* seg1 = &fListOfSegments[is1];
    if (seg1->Chi2Dof()           > 10) continue;
    if (fabs(seg1->Ny()) < 0.01) continue;

    int plane1 = seg1->Plane();
    int slot1  = plane1 / 2;
    int p12_1  = seg1->Panel() + (plane1 % 2)*6;
    auto const& pnl1 = fTracker->getPlane(plane1).getPanel(seg1->Panel());

    for (int is2=0; is2<fNTs; ++is2) {
      if (is2 == is1) continue;
      TrkSegment const* seg2 = &fListOfSegments[is2];
      if (seg2->Chi2Dof()  > 10  ) continue;
      if (fabs(seg2->Ny()) < 0.01) continue;

      int plane2 = seg2->Plane();
      int slot2  = plane2 / 2;
      if (slot2 != slot1) continue;
      // also require the two segments to be close in time
      float dt = seg2->T0()-seg1->T0();
      if (fabs(dt) > 50) continue;
      
      int p12_2  = seg2->Panel() + (plane2 % 2)*6;
      // one entry per unordered pair of distinct panels: the lower index is the reference,
      // and (i,i) residuals are zero by construction
      if (p12_1 >= p12_2) continue;
      auto const& pnl2 = fTracker->getPlane(plane2).getPanel(seg2->Panel());

//-----------------------------------------------------------------------------
// two points on the S2 line (in the panel frame of S2, U=0), mapped to the S1 panel frame:
// dsToPanel() maps DS -> panel frame, so panel2 -> DS is dsToPanel().inverse()
//-----------------------------------------------------------------------------
      double v0 = 0.;
      double v1 = 10.;                  // mm
      
      CLHEP::Hep3Vector p_10(0., v0, seg2->DyDx()*v0+seg2->y0_rec());
      CLHEP::Hep3Vector p_11(0., v1, seg2->DyDx()*v1+seg2->y0_rec());
      CLHEP::Hep3Vector q_10 = pnl1.panelToDS()*p_10;
      CLHEP::Hep3Vector q_11 = pnl1.panelToDS()*p_11;

      CLHEP::Hep3Vector p_20(0., v0, seg2->DyDx()*v0+seg2->y0_rec());
      CLHEP::Hep3Vector p_21(0., v1, seg2->DyDx()*v1+seg2->y0_rec());
      CLHEP::Hep3Vector q_20 = pnl2.panelToDS()*p_20;
      CLHEP::Hep3Vector q_21 = pnl2.panelToDS()*p_21;

      double dv1 = q_11.y()-q_10.y();                        // local X
      if (fabs(dv1) < 1.e-3) continue;                   // S1 line parallel to the S1 X-axis: slope undefined
      double dydx_1 = (q_11.z()-q_10.z())/dv1;               // S1 slope in the S1 frame
      if (p12_1 % 2 == 1) dydx_1 = -dydx_1;
      double y_1_at0 = q_10.z() + dydx_1*(0.-q_10.y());     // S1 at local X=0 of S1

      double dv2     = q_21.y()-q_20.y();                        // local X
      if (fabs(dv2) < 1.e-3) continue;                     // S2 line parallel to the S1 X-axis: slope undefined
      double dydx_2  = (q_21.z()-q_20.z())/dv2;               // S2 slope in the S1 frame
      if (p12_2 % 2 == 1) dydx_2 = -dydx_2;
      double y_2_at0 = q_20.z() + dydx_2*(0.-q_20.y());       // S2 at local X=0 of S1

      TLOG(TLVL_DEBUG) << std::format("event {}:{}:{} : slot:{} p12_1:{:2} p12_2:{:2} dydx_1:{:10.5f} dydx_2:{:10.5f}",
                                      fEvent->run(),fEvent->subRun(),fEvent->event(),
                                      slot1,p12_1,p12_2,dydx_1,dydx_2);
                                      
      fHist->slot[slot1]->h_dydx_res[p12_2][p12_1]->Fill(dydx_2 - dydx_1);
      fHist->slot[slot1]->h_dy_res  [p12_2][p12_1]->Fill(y_2_at0 - y_1_at0);
    }
  }

}

//-----------------------------------------------------------------------------
void ReadTrkSegments::analyze(art::Event const& event) {

  fEvent          = &event;
  fTrackerStatus  = fTrackerStatusH.getPtr(event.id());

  if (fSimTsCollTag != "") {
    auto const simSegH = event.getValidHandle<TrkSegmentCollection>(fSimTsCollTag);
    fSimTsColl = simSegH.product();
    fSimTs     = &fSimTsColl->at(0);
  }
  auto const segH = event.getValidHandle<TrkSegmentCollection>(fTsCollTag);
 
                                        // read the ComboHits explicitly, the segment hits refer to them
  art::InputTag const chCollTag = comboHitTagOf(segH,event);
  auto          const chH       = event.getValidHandle<mu2e::ComboHitCollection>(chCollTag);
  
  // std::cout << std::format("ReadTrkSegments: ComboHits {} nComboHits {}\n",chCollTag.encode(),chH->size());

  // std::cout << std::format("ReadTrkSegments: event {} run {} subrun {} nsegments {}\n",
  //                          event.event(),event.run(),event.subRun(),segH->size());

  fListOfSegments.clear();
  fNTs    = segH->size();
  for (int i=0; i<fNTs; ++i) {
    TrkSegment seg = segH->at(i);
    seg.setComboHits(chH.product());
    fListOfSegments.push_back(seg);
  }
//-----------------------------------------------------------------------------
// calculate additional segment parameters
//-----------------------------------------------------------------------------
  fSegPar.resize(fNTs);
  for (int i=0; i<fNTs; ++i) {
    TrkSegment* seg = &fListOfSegments[i];
    SegPar_t*   sp  = &fSegPar[i];
    sp->ddydx = 1.e6;
    sp->dt0   = 1.e6;
    
    if (fSimTs != nullptr) {
      sp->ddydx = seg->DyDx()-fSimTs->DyDx();
      sp->dt0   = seg->t0_rec()-fSimTs->t0_rec();
      if (sp->dt0 > 3) {
        TLOG(TLVL_DEBUG) << std::format("event: {}:{}:{} dt0:{:10.3f}",
                                        fEvent->run(),fEvent->subRun(),fEvent->event(),
                                        sp->dt0);
        seg->print("large dt0");
        // fSimTs->print("simulated segment");
      }
    }
  }
//-----------------------------------------------------------------------------
// find close in time (< 25 ns) segments - brute force
//-----------------------------------------------------------------------------
  std::vector<int> n_ts_close(fNTs,0);
  fNTsClose = 0;
  for (int i1=0; i1<fNTs-1; i1++) {
    TrkSegment* s1 = &fListOfSegments.at(i1);
    for (int i2=i1+1; i2<fNTs; i2++) {
      TrkSegment* s2 = &fListOfSegments.at(i2);
      float dt = s1->T0()-s2->T0();
      if (fabs(dt) < 25) {
        n_ts_close[i1]++;
        if (n_ts_close[i1] > fNTsClose) fNTsClose = n_ts_close[i1];
      }
    }
  }
//-----------------------------------------------------------------------------
// identify segments with N(hits) >= 6
//-----------------------------------------------------------------------------
  fListOfTs6.clear();
  for (int i=0; i<fNTs; i++) {
    TrkSegment* seg = &fListOfSegments.at(i);
    if (seg->NHitsWithComboHit() < 6) continue;
    fListOfTs6.push_back(seg);
  }
  fNTs6 = fListOfTs6.size();
//-----------------------------------------------------------------------------
// and find close in time 6 hit segments - same brute force
//-----------------------------------------------------------------------------
  std::vector<int> n_ts6_close(fNTs6,0);
  fNTs6Close = 0;
  for (int i1=0; i1<fNTs6-1; i1++) {
    TrkSegment* s1 = fListOfTs6.at(i1);
    for (int i2=i1+1; i2<fNTs6; i2++) {
      TrkSegment* s2 = fListOfTs6.at(i2);
      float dt = s1->T0()-s2->T0();
      if (fabs(dt) < 25) {
        n_ts6_close[i1]++;
        if (n_ts6_close[i1] > fNTs6Close) fNTs6Close = n_ts6_close[i1];
      }
    }
  }
  
  if (fDebugMode and (debugBit_[3] == 1)) {
    Debug(3);
  }
  
  fChColl = chH.product();

  fEvtPar.resize(1);

  if (fDebugMode and debugBit_[4]) {
    std::cout << std::format("[ReadTrkSegments] event {} run {} nsegments {}\n", event.event(), event.run(), fNTs);
  }
  fill_histograms();
}

//-----------------------------------------------------------------------------
  void ReadTrkSegments::Debug(int DebugBit) {

    if (not fDebugMode) return;
    
    std::cout << std::format("---- ReadTrkFragments:: bit:{}\n",DebugBit);

    if (DebugBit == 3) {
      int nseg = fListOfSegments.size();
      for (int i = 0; i < nseg; ++i) {
        auto* seg = &fListOfSegments.at(i);
        seg->print("ReadTrkSegments: on read:");
      }
    }
    else {
      std::cout << std::format("bit {}: printout undefined\n",DebugBit);
    }

  }
}  // namespace mu2e

DEFINE_ART_MODULE(mu2e::ReadTrkSegments)
