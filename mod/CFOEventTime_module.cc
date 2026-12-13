//-----------------------------------------------------------------------------
// CFOEventTime: print the Linux time of each event.
//
// The Linux time is the 32-bit linux_timestamp field of CFO_EventRecord, stored
// in the CFO event fragment (see artdaq-core-mu2e CFO_Packets/CFO_EventRecord.h).
// One line is printed per event: run:subrun:event, the time in seconds since the
// epoch and the same time in UTC.
//-----------------------------------------------------------------------------
#include <ctime>
#include <string>

#include "art/Framework/Core/EDAnalyzer.h"
#include "art/Framework/Core/ModuleMacros.h"
#include "art/Framework/Principal/Event.h"
#include "art/Framework/Principal/Handle.h"
#include "canvas/Utilities/InputTag.h"
#include "fhiclcpp/types/Atom.h"
#include "fhiclcpp/types/Name.h"
#include "fhiclcpp/types/Comment.h"
#include "messagefacility/MessageLogger/MessageLogger.h"

#include <artdaq-core/Data/Fragment.hh>
#include "artdaq-core-mu2e/Overlays/CFOEventFragment.hh"
#include "artdaq-core-mu2e/Overlays/CFO_Packets/CFO_EventRecord.h"
#include "artdaq-core-mu2e/Overlays/FragmentType.hh"

namespace mu2e {

class CFOEventTime : public art::EDAnalyzer {
public:
  struct Config {
    using Name    = fhicl::Name;
    using Comment = fhicl::Comment;
    fhicl::Atom<art::InputTag> cfoTag{Name("cfoTag"), Comment("input CFO fragment collection"), art::InputTag("daq:CFO")};
  };
  using Parameters = art::EDAnalyzer::Table<Config>;

  explicit CFOEventTime(Parameters const& conf);

  void analyze(art::Event const& event) override;

private:
  art::InputTag cfoTag_;
};

//-----------------------------------------------------------------------------
CFOEventTime::CFOEventTime(Parameters const& conf) :
  art::EDAnalyzer(conf),
  cfoTag_(conf().cfoTag()) {
}

//-----------------------------------------------------------------------------
void CFOEventTime::analyze(art::Event const& event) {
  art::Handle<artdaq::Fragments> handle;
  event.getByLabel(cfoTag_, handle);

  if (!handle.isValid() or handle->empty()) {
    mf::LogWarning("CFOEventTime") << "event " << event.id() << ": no CFO fragment in " << cfoTag_.encode();
    return;
  }

  // one CFO fragment per event
  const auto& frag = handle->at(0);
  if (frag.type() != mu2e::FragmentType::CFO) {
    mf::LogWarning("CFOEventTime") << "event " << event.id() << ": fragment type " << int(frag.type())
                                   << " is not CFO";
    return;
  }

  mu2e::CFOEventFragment cfoFrag(frag);
  // copy by value: getData() returns a temporary, so a reference to its record would dangle
  CFOLib::CFO_EventRecord const record = cfoFrag.getData().GetEventRecord();

  // local time zone of the process (TZ environment variable); %Z prints the zone abbreviation
  time_t    tsec = static_cast<time_t>(record.linux_timestamp);
  struct tm local{};
  localtime_r(&tsec, &local);
  char buf[64];
  strftime(buf, sizeof(buf), "%Y-%m-%d %H:%M:%S %Z", &local);

  // LogVerbatim: the line is printed as is, without the %MSG-i header and trailer
  mf::LogVerbatim("CFOEventTime") << "event " << event.id() << " linux_time " << record.linux_timestamp
                                  << " " << buf;
}

} // namespace mu2e

DEFINE_ART_MODULE(mu2e::CFOEventTime)
