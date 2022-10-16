#ifndef ROOT_THcHitList
#define ROOT_THcHitList

#include "THcRawHit.h"
#include "THaDetMap.h"
#include "THaEvData.h"
#include "TClonesArray.h"

#include <iomanip>
#include <vector>
#include <map>
#include <functional>

namespace Decoder { class THaCrateMap; class Fadc250Module; }
using namespace std;

//////////////////////////////////////////////////////////////////////////
//
// THcHitList
//
//////////////////////////////////////////////////////////////////////////

//class THaDetMap;
class THcConfigEvtHandler;

class THcHitList {

public:

  virtual ~THcHitList();

  THcHitList();

  virtual Int_t DecodeToHitList( const THaEvData& evdata, Bool_t suppress=kFALSE );
  void          InitHitList(THaDetMap* detmap,
			    const char *hitclass, Int_t maxhits,
			    Int_t tdcref_cut=0, Int_t adcref_cut=0);

  TClonesArray* GetHitList() const {return fRawHitList; }
  void          CreateMissReportParms(const char *prefix) const;
  void          MissReport(const char *name) const;
  void          DisableSlipCorrection() {fDisableSlipCorrection = kTRUE;}

protected:

  UInt_t        fNRawHits;
  Int_t         fNMaxRawHits;
  UInt_t        fTDCRefTimeCut;
  UInt_t        fADCRefTimeCut;
  Bool_t        fTDC_RefTimeBest;
  Bool_t        fADC_RefTimeBest;
  Bool_t        fHaveFADCInfo;
  Bool_t        fDisableSlipCorrection;

  TClonesArray* fRawHitList; // List of raw hits
  THaDetMap*    fdMap;

  struct RefChannel { // Mapping for one reference channel
    RefChannel(UInt_t crate, UInt_t slot, UInt_t chan)
      : crate{crate}
      , slot{slot}
      , channel{chan}
      , reftime{0}
      , refdifftime{0}
      , has_hit{false}
    {}
    RefChannel() : RefChannel(0,0,0) {}
    UInt_t crate;
    UInt_t slot;
    UInt_t channel;
    UInt_t reftime;
    Int_t  refdifftime;
    Bool_t has_hit;
  };
  std::map<UInt_t, RefChannel> fRefIndexMap;

  std::vector<THcRawHit::ESignalType> fSignalTypes;

  THcConfigEvtHandler* fPSE125;
  Int_t fNSA;
  Int_t fNSB;
  Int_t fNPED;

  Int_t fNTDCRef_miss;
  Int_t fNADCRef_miss;

  Decoder::THaCrateMap* fMap;	/* The Crate map */
  UInt_t fTISlot;
  UInt_t fTICrate;
  std::map<UInt_t, Int_t> fTrigTimeShiftMap;
  std::map<UInt_t, Decoder::Fadc250Module*> fFADCSlotMap;

  Int_t GetTimeShift( UInt_t slot, UInt_t titime );
  static Bool_t GetRefTime( UInt_t nhit, Int_t timeshift, UInt_t cut,
                            UInt_t& reftime, Int_t& difftime,
                            const std::function<UInt_t( UInt_t )>& get_data );

  ClassDef(THcHitList,0);  // List of raw hits sorted by plane, counter
};
#endif
