// Remove this line to restore missing ADC reference time messages
/** \class THcHitList
    \ingroup Base

\brief Builds a Hall C ENGx1INE style list of raw hits from raw data

 Detectors that use hit lists need to inherit from this class
 as well as THaTrackingDetector or THaNonTrackingDetector

*/
#include "THcHitList.h"
#include "TError.h"
#include "TClass.h"

#include "THcConfigEvtHandler.h"
#include "THcRawAdcHit.h"
#include "THaGlobals.h"
#include "THcGlobals.h"
#include "THcParmList.h"
#include "TList.h"
#include "THaCrateMap.h"
#include "Fadc250Module.h"
#include "TIBlobModule.h"
#include <stdexcept>
#include <type_traits>  // make_signed
#include <limits>
#include <utility>

using namespace std;
using namespace Decoder;

// Cast unsigned to signed where unsigned is expected to be within signed range
template<typename T>
typename std::make_signed<T>::type SINT(T uint) {
  if( uint > std::numeric_limits<typename std::make_signed<T>::type>::max() )
    throw std::out_of_range("Unsigned integer out of signed integer range");
  return static_cast<typename std::make_signed<T>::type>(uint);
}

#define SUPPRESSMISSINGADCREFTIMEMESSAGES 1
THcHitList::THcHitList()
  : fNRawHits{0}
  , fNMaxRawHits{0}
  , fTDCRefTimeCut{0}
  , fADCRefTimeCut{0}
  , fTDC_RefTimeBest{false}
  , fADC_RefTimeBest{false}
  , fHaveFADCInfo{false}
  , fDisableSlipCorrection{false}
  , fRawHitList{nullptr}
  , fdMap{nullptr}
  , fPSE125{nullptr}
  , fNSA{0}
  , fNSB{0}
  , fNPED{0}
  , fNTDCRef_miss{0}
  , fNADCRef_miss{0}
  , fMap{nullptr}
  , fTISlot{0}
  , fTICrate{0}
{
  /// Normal constructor.
}

THcHitList::~THcHitList() {
  /// Destructor
  delete fRawHitList;
}
/**

\brief Save the electronics module to detector mapping and
initialize a hit array of hits of class hitclass

\param[in] detmap Electronics mapping made by THcDetectorMap::FillMap
\param[in] hitclass Name of hit class used by this detector
\param[in] maxhits Maximum number of hits for this detector
\param[in] tdcref_cut Threshold above which TDC reference times acceptable.
 If negative, use last hit even if no hits above cut.
\param[in] adcref_cut Threshold above which ADC reference times acceptable.
 If negative, use last hit even if no hits above cut.
*/


/* TODO
InitHitList should make a list of ROCs that have FADCs in them.  (Probably
just one.)  It then needs to figure out where the TI is and make sure
the decoder is set up for pulling out the event time.

Do we need to somehow configure this in the Hall C style map file?  Is there
a method to ask the OO decoder what kind of module is in a given slot?

*/

void THcHitList::InitHitList( THaDetMap* detmap, const char* hitclass,
                              Int_t maxhits, Int_t tdcref_cut,
                              Int_t adcref_cut ) {
  cout << "InitHitList: " << hitclass
       << " RefTimeCuts: " << tdcref_cut << " " << adcref_cut << endl;
  delete fRawHitList;
  fRawHitList = new TClonesArray(hitclass, maxhits);
  fNMaxRawHits = maxhits;
  fNRawHits = 0;

  if( tdcref_cut >= 0 ) {
    fTDC_RefTimeBest = kFALSE;
    fTDCRefTimeCut = tdcref_cut;
  } else {
    fTDC_RefTimeBest = kTRUE;
    fTDCRefTimeCut = -tdcref_cut;
  }
  if( adcref_cut >= 0 ) {
    fADC_RefTimeBest = kFALSE;
    fADCRefTimeCut = adcref_cut;
  } else {
    fADC_RefTimeBest = kTRUE;
    fADCRefTimeCut = -adcref_cut;
  }

  for( Int_t i = 0; i < maxhits; i++ ) {
    fRawHitList->ConstructedAt(i);
  }
  // Query a raw hit object to see what kind of data to deliver
  auto* rawhit = (THcRawHit*) (*fRawHitList)[0];
  Int_t nsignals = rawhit->GetNSignals();
  fSignalTypes.resize(nsignals);
  for( Int_t isig = 0; isig < nsignals; isig++ ) {
    fSignalTypes[isig] = rawhit->GetSignalType(isig);
  }

  fdMap = detmap;

  /* Pull out all the reference channels */
  fRefIndexMap.clear();
  for( UInt_t i = 0; i < fdMap->GetSize(); i++ ) {
    THaDetMap::Module* d = fdMap->GetModule(i);
    if( d->plane >= 1000 ) {
      fRefIndexMap.insert(
        make_pair(d->signal, RefChannel(d->crate, d->slot, d->lo)));
    }
  }

  // Loop to check that requested reference indices are defined
  // and that signal #'s are in range
  for( UInt_t i = 0; i < fdMap->GetSize(); i++ ) {
    THaDetMap::Module* d = fdMap->GetModule(i);
    Int_t refindex = d->refindex;
    if( d->plane < 1000 ) {
      if( d->signal >= fSignalTypes.size() ) {
        cout << "Invalid signal " << d->signal << " for " <<
             " (" << d->crate << ", " << d->slot <<
             ", " << d->lo << ")" << endl;
      }
      if( refindex >= 0 ) {
        if( fRefIndexMap.find(refindex) == fRefIndexMap.end() ) {
          cout << "Refindex " << refindex << " not defined for " <<
               " (" << d->crate << ", " << d->slot <<
               ", " << d->lo << ")" << endl;
        }
      }
    }
  }

  // Find the Event 125 handler
  TObjLink *lnk = gHaEvtHandlers->FirstLink();
  while( lnk ) {
    if( strcmp(lnk->GetObject()->ClassName(), "THcConfigEvtHandler") == 0 ) {
      break;
    }
    lnk = lnk->Next();
  }
  if(lnk) {
    fPSE125 = dynamic_cast<THcConfigEvtHandler*>(lnk->GetObject());
  } else {
    cout << "THcHitList::InitHitList : Prestart event 125 not found." << endl;
    fPSE125 = nullptr;
  }
  fHaveFADCInfo = kFALSE;

  fNTDCRef_miss = 0;
  fNADCRef_miss = 0;

  fFADCSlotMap.clear();
  //  DisableSlipCorrection();
}

/**

\brief Populate the hitlist from the raw event data.

Clears the hit list then, finds all populated channels belonging to the detector and add
sort it into the hitlist.  A given counter in the detector can have
at most one entry in the hit list.  However, the raw "hit" can contain
multiple signal types (e.g. ADC+, ADC-, TDC+, TDC-), or multiple hits for multi-hit TDCs.
The hit list is sorted (by plane, counter) after filling.

*/
Int_t THcHitList::DecodeToHitList( const THaEvData& evdata, Bool_t suppresswarnings ) {

  // Find the TI slot for ADCs
  if( fDisableSlipCorrection ) {
    fTISlot = 0;
  }
  else if( !fMap ) {
    //FIXME Assumes that all FADCs are in the same crate
    //cout << "Got the Crate map" << endl;
    fMap = evdata.GetCrateMap();
    fTISlot = 0;
    fFADCSlotMap.clear();
    for( UInt_t i = 0; i < fdMap->GetSize(); i++ ) {
      // Look for a FADC250
      THaDetMap::Module* d = fdMap->GetModule(i);
      auto* isfadc = dynamic_cast<Fadc250Module*>(evdata.GetModule(d->crate,
                                                                   d->slot));
      if( isfadc ) {
        // Scan this crate to find the TI.
        for( UInt_t slot = 1; slot < MAXSLOT; slot++ ) {
          if( fMap->getModel(d->crate, slot) == 4 ) {
            fTISlot = slot;
            fTICrate = d->crate;
            //cout << "TI Slot = " << fTISlot << endl;
            break;
          }
        }
        // Now make a map of all the FADCs in this crate
        if( fTISlot > 0 ) {
          for( UInt_t slot = 0; slot < MAXSLOT; slot++ ) {
            if( auto* fadc =
              dynamic_cast<Fadc250Module*>(evdata.GetModule(d->crate, slot)) )
              fFADCSlotMap[slot] = fadc;
          }
        }
        break;
      }
    }
  }

  UInt_t titime = 0;
  Bool_t TI_TRIGGER_TIME_FOUND = kFALSE;
  if( fTISlot > 0 ) {
    const UInt_t FUDGE = 7;
    if( evdata.GetNumHits(fTICrate, fTISlot, TIBlobModule::kTimestamp) > 0 ) {
      titime = evdata.GetData(fTICrate, fTISlot, TIBlobModule::kTimestamp, 0);
      if( titime >= FUDGE ) {
        titime -= FUDGE;
        TI_TRIGGER_TIME_FOUND = kTRUE;
      } else {
        Warning(Here("DecodeToHitList"), "Invalid TI time %u - %u < 0 "
                                         " for crate/slot = %u/%u",
                titime, FUDGE, fTICrate, fTISlot);
        titime = 0;
      }
      // Need to get the FADC time for all modules in this crate
      // that have hits.  Make a map with these times.
      fTrigTimeShiftMap.clear();
    }
  }

  // cout << " Clearing TClonesArray " << endl;
  fRawHitList->Clear();
  fNRawHits = 0;
  Bool_t tdcref_miss = kFALSE;
  Bool_t adcref_miss = kFALSE;

  // Get the indexed reference times for this event
  for( auto& refidx: fRefIndexMap ) {
    auto& refchan = refidx.second;
    UInt_t crate = refchan.crate;
    UInt_t slot = refchan.slot;
    UInt_t chan = refchan.channel;
    refchan.has_hit = kFALSE;
    if( evdata.IsMultifunction(crate, slot) ) {
      // Multifunction module (e.g. FADC)
      // Make sure at least one pulse
      Int_t timeshift = 0;
      if( TI_TRIGGER_TIME_FOUND ) {    // Get the trigger time for this module
        timeshift = GetTimeShift(slot, titime);
      }
      UInt_t nrefhits = evdata.GetNumEvents(kPulseTime, crate, slot, chan);
      UInt_t reftime = 0;
      Int_t difftime = 0;
      Bool_t goodreftime = GetRefTime(
        nrefhits, timeshift, fADCRefTimeCut, reftime, difftime,
        [&]( UInt_t ihit ) -> UInt_t {
          return evdata.GetData(kPulseTime, crate, slot, chan, ihit);
        });
      //
      UInt_t nrefsamples =
        evdata.GetNumEvents(kSampleADC, crate, slot, chan);
      if( nrefhits == 0 && nrefsamples > 0 ) {
        THcRawAdcHit refrawhit;
        Int_t ref_fNSA = 0;
        Int_t ref_fNSB = 0;
        Int_t ref_fNPED = 0;
        if( fPSE125 ) {
          ref_fNSA = fPSE125->GetNSA(SINT(crate));
          ref_fNSB = fPSE125->GetNSB(SINT(crate));
          ref_fNPED = fPSE125->GetNPED(SINT(crate));
          // DJH 14 Sep 22 -- fudge for now until I fix 125 decode
          if (ref_fNSA == -1) ref_fNSA  = 26;
          if (ref_fNSB == -1) ref_fNSB  = 3;
          if (ref_fNPED == -1) ref_fNPED = 4;
        } else {
          ref_fNSA  = 26;
          ref_fNSB  = 3;
          ref_fNPED = 4;
        }
        // Set F250 parameters.
        refrawhit.SetF250Params(ref_fNSA, ref_fNSB, ref_fNPED);
        for( UInt_t isamp = 0; isamp < nrefsamples; isamp++ ) {
          refrawhit.SetSample(
            SINT(evdata.GetData(kSampleADC, crate, slot, chan, isamp))
          );
        }
        refrawhit.SetSampThreshold(20.);
        refrawhit.SetSampIntTimePedestalPeak();
        goodreftime = GetRefTime(
          refrawhit.GetNSampPulses(), timeshift, fADCRefTimeCut,
          reftime, difftime,
          [&]( UInt_t ihit ) -> UInt_t {
            return refrawhit.GetSampPulseTimeRaw(ihit);
          });
      }
      //
      if( goodreftime || (nrefhits > 0 && fADC_RefTimeBest) ||
          (nrefsamples > 0 && fADC_RefTimeBest) ) {
        refchan.reftime = reftime;
        refchan.refdifftime = difftime;
        refchan.has_hit = kTRUE;
      }
    } else {      // Assume this is a TDC
      UInt_t nrefhits = evdata.GetNumHits(crate, slot, chan);
      // Only take first hit in this reference channel that is bigger
      // than fTDCRefTimeCut
      UInt_t reftime = 0;
      Int_t difftime = 0;
      Bool_t goodreftime = GetRefTime(
        nrefhits, 0, fTDCRefTimeCut, reftime, difftime,
        [&]( UInt_t ihit ) -> UInt_t {
          return evdata.GetData(crate, slot, chan, ihit);
        });
      if( goodreftime || (nrefhits > 0 && fTDC_RefTimeBest) ) {
        refchan.reftime = reftime;
        refchan.refdifftime = difftime;
        refchan.has_hit = kTRUE;
      }
    }
  }

  for( UInt_t i = 0; i < fdMap->GetSize(); i++ ) {
    THaDetMap::Module* d = fdMap->GetModule(i);

    // Loop over all channels that have a hit.
    //    cout << "Crate/Slot: " << d->crate << "/" << d->slot << endl;
    if( d->plane >= 1000 )
      continue; // Skip reference times
    UInt_t signaltype =
      // Checked in InitHitList(), but only resulting in a warning, so protect
      // against possible crash here
      d->signal < fSignalTypes.size() ? fSignalTypes[d->signal]
                                      : THcRawHit::kUndefined;
    Bool_t multifunction = evdata.IsMultifunction(d->crate, d->slot);
    auto plane = SINT(d->plane);
    auto signal = SINT(d->signal);
    // Should probably get the Decoder::Module object and use its
    // methods.  Saving a THaEvData::GetModule call every time

    for( UInt_t j = 0; j < evdata.GetNumChan(d->crate, d->slot); j++ ) {
      UInt_t chan = evdata.GetNextChan(d->crate, d->slot, j);
      if( chan < d->lo || chan > d->hi ) continue;     // Not one of my channels

      // Need to convert crate, slot, chan into plane, counter, signal
      // Search hitlist for this plane,counter,signal
      Int_t counter = d->reverse ? SINT(d->first + d->hi) - SINT(chan)
                                 : SINT(d->first + chan) - SINT(d->lo);
      //cout << d->crate << " " << d->slot << " " << chan << " " << plane << " "
      // << counter << " " << signal << endl;
      // Search hit list for plane and counter
      // We could do sorting
      THcRawHit* rawhit = nullptr;
      UInt_t hitidx = 0;
      while( hitidx < fNRawHits ) {
        rawhit = (THcRawHit*) (*fRawHitList)[SINT(hitidx)];
        if( plane == rawhit->fPlane && counter == rawhit->fCounter ) {
          //  cout << "Found as " << hitidx << "/" << fNRawHits
          //       << " pl = " << plane << " c = " << counter << endl;
          break;
        }
        hitidx++;
      }

      if( hitidx == fNRawHits ) {
        ++fNRawHits;
        rawhit = (THcRawHit*) fRawHitList->ConstructedAt(SINT(hitidx), "");
        rawhit->fPlane = plane;
        rawhit->fCounter = counter;
        //	cout << "Found as " << hitidx << " = " << fNRawHits
        //     	 << " pl = " << plane << " c = " << counter << endl;
      }

      // Get the data from this channel
      // Allow for multiple hits
      if( signaltype == THcRawHit::kTDC || !multifunction ) {
        UInt_t nMHits = evdata.GetNumHits(d->crate, d->slot, chan);
        for( UInt_t mhit = 0; mhit < nMHits; mhit++ ) {
          auto data = SINT(evdata.GetData(d->crate, d->slot, chan, mhit));
          // cout << "Signal " << signal << "=" << data << endl;
          rawhit->SetData(signal, data);
        }
        // Get the reference time.
        if( d->refchan >= 0 ) {
          UInt_t nrefhits = evdata.GetNumHits(d->crate, d->slot, d->refchan);
          UInt_t reftime = 0;
          Int_t difftime = 0;
          Bool_t goodreftime = GetRefTime(
            nrefhits, 0, fTDCRefTimeCut, reftime, difftime,
            [&]( UInt_t ihit ) -> UInt_t {
              return evdata.GetData(d->crate, d->slot, d->refchan, ihit);
            });
          // If RefTimeBest flag set, take the last hit if none of the
          // hits make the RefTimeCut
          if( goodreftime || (nrefhits > 0 && fTDC_RefTimeBest) ) {
            rawhit->SetReference(signal, static_cast<Int_t>(reftime));
            rawhit->SetReferenceDiff(signal, difftime);
          } else if( !suppresswarnings ) {
            cout << "HitList(event=" << evdata.GetEvNum() << "): refchan " << d->refchan <<
                 " missing for (" << d->crate << ", " << d->slot <<
                 ", " << chan << ")" << endl;
            tdcref_miss = kTRUE;
          }
        } else if( d->refindex >= 0 ) {
          auto refidx = fRefIndexMap.find(d->refindex);
          // Checked in InitHitList(), but only resulting in a warning
          if( refidx != fRefIndexMap.end() ) {
            const auto& refchan = refidx->second;
            if( refchan.has_hit ) {
              rawhit->SetReference(signal, static_cast<Int_t>(refchan.reftime));
              rawhit->SetReferenceDiff(signal, refchan.refdifftime);
            } else {
              if( !suppresswarnings ) {
                cout << "HitList(event=" << evdata.GetEvNum() << "): refindex "
                     << d->refindex
                     << " (" << refchan.crate
                     << ", " << refchan.slot
                     << ", " << refchan.channel << ")"
                     << " missing for (" << d->crate << ", " << d->slot
                     << ", " << chan << ")" << endl;
                tdcref_miss = kTRUE;
              }
            }
          }
        }
      } else {      // This is a Flash ADC

        if (fPSE125) {
          if( !fHaveFADCInfo ) {
            fNSA = fPSE125->GetNSA(SINT(d->crate));
            fNSB = fPSE125->GetNSB(SINT(d->crate));
            fNPED = fPSE125->GetNPED(SINT(d->crate));
            if (fNSA == -1) fNSA  = 26;
            if (fNSB == -1) fNSB  = 3;
            if (fNPED == -1) fNPED = 4;
            fHaveFADCInfo = kTRUE;
          }

        } else if (!fHaveFADCInfo) {
          fNSA  = 26;
          fNSB  = 3;
          fNPED = 4;
          fHaveFADCInfo = kTRUE;
        }
        // Set F250 parameters.
        rawhit->SetF250Params(fNSA, fNSB, fNPED);

        // Copy the samples
        UInt_t nsamples = evdata.GetNumEvents(kSampleADC,
                                              d->crate,
                                              d->slot,
                                              chan);

        // If nsamples comes back zero, may want to suppress further attempts to
        // get sample data for this or all modules
        for( UInt_t isamp = 0; isamp < nsamples; isamp++ ) {
          rawhit->SetSample(signal,
                            SINT(evdata.GetData(kSampleADC,
                                                d->crate,
                                                d->slot,
                                                chan,
                                                isamp))
          );
        }
        // Now get the pulse mode data
        // Pulse area will go into regular SetData, others will use special hit methods
        UInt_t npulses = evdata.GetNumEvents(kPulseIntegral,
                                             d->crate,
                                             d->slot,
                                             chan);
        // Assume that the # of pulses for kPulseTime, kPulsePeak and kPulsePedestal are same;
        Int_t timeshift = 0;
        if( TI_TRIGGER_TIME_FOUND ) {    // Get the trigger time for this module
          timeshift = GetTimeShift(d->slot, titime);
        }
        for( UInt_t ipulse = 0; ipulse < npulses; ipulse++ ) {
          rawhit->SetDataTimePedestalPeak(
            signal,
            SINT(evdata.GetData(kPulseIntegral,
                                d->crate, d->slot, chan, ipulse)),
            SINT(evdata.GetData(kPulseTime,
                                d->crate, d->slot, chan, ipulse)) + 64 * timeshift,
            SINT(evdata.GetData(kPulsePedestal,
                                d->crate, d->slot, chan, ipulse)),
            SINT(evdata.GetData(kPulsePeak,
                                d->crate, d->slot, chan, ipulse))
          );
        }
        if( nsamples > 0 ) {
          rawhit->SetSampIntTimePedestalPeak(signal);
        }
        // Get the reference time for the FADC pulse time
        if( d->refchan >= 0 ) {  // Reference time for the slot
          UInt_t nrefhits = evdata.GetNumEvents(kPulseIntegral,
                                                d->crate,
                                                d->slot,
                                                d->refchan);
          timeshift = 0;
          if( TI_TRIGGER_TIME_FOUND ) {    // Get the trigger time for this module
            timeshift = GetTimeShift(d->slot, titime);
          }
          UInt_t reftime = 0;
          Int_t difftime = 0;
          Bool_t goodreftime = GetRefTime(
            nrefhits, timeshift, fADCRefTimeCut, reftime, difftime,
            [&]( UInt_t ihit ) -> UInt_t {
              return evdata.GetData(kPulseTime, d->crate, d->slot,
                                    d->refchan, ihit);
            });
          //
          UInt_t nrefsamples = evdata.GetNumEvents(kSampleADC,
                                                   d->crate,
                                                   d->slot,
                                                   d->refchan);
          if( nrefhits == 0 && nrefsamples > 0 ) {
            THcRawAdcHit refrawhit;
            for( UInt_t isamp = 0; isamp < nrefsamples; isamp++ ) {
              refrawhit.SetSample(SINT(evdata.GetData(kSampleADC,
                                                      d->crate,
                                                      d->slot,
                                                      d->refchan,
                                                      isamp))
              );
            }
            refrawhit.SetSampThreshold(20.);
            refrawhit.SetSampIntTimePedestalPeak();
            goodreftime = GetRefTime(
              refrawhit.GetNSampPulses(), timeshift, fADCRefTimeCut,
              reftime, difftime,
              [&]( UInt_t ihit ) -> UInt_t {
                return refrawhit.GetSampPulseTimeRaw(ihit);
              });
          }
          //
          // If RefTimeBest flag set, take the last hit if none of the
          // hits make the RefTimeCut
          if( goodreftime || (nrefhits > 0 && fADC_RefTimeBest) ||
              (nrefsamples > 0 && fADC_RefTimeBest) ) {
            rawhit->SetReference(signal, static_cast<Int_t>(reftime));
            rawhit->SetReferenceDiff(signal, difftime);
          } else if( !suppresswarnings ) {
#ifndef SUPPRESSMISSINGADCREFTIMEMESSAGES
            cout << "HitList(event=" << evdata.GetEvNum() << "): refchan " << d->refchan <<
              " missing for (" << d->crate << ", " << d->slot <<
              ", " << chan << ")" << endl;
#endif
            adcref_miss = kTRUE;
          }
        } else if( d->refindex >= 0 ) {
          auto refidx = fRefIndexMap.find(d->refindex);
          // Checked in InitHitList(), but only resulting in a warning
          if( refidx != fRefIndexMap.end() ) {
            const auto& refchan = refidx->second;
            if( refchan.has_hit ) {
              rawhit->SetReference(signal, static_cast<Int_t>(refchan.reftime));
              rawhit->SetReferenceDiff(signal, refchan.refdifftime);
            } else {
              if( !suppresswarnings ) {
#ifndef SUPPRESSMISSINGADCREFTIMEMESSAGES
                cout << "HitList(event=" << evdata.GetEvNum() << "): "
                     << "refindex " << d->refindex
                     << " (" << refchan.crate
                     << ", " << refchan.slot
                     << ", " << refchan.channel << ")"
                     << " missing for (" << d->crate << ", " << d->slot
                     << ", " << chan << ")" << endl;
#endif
                adcref_miss = kTRUE;
              }
            }
          }
        }
      }
    }
  }
#if 1
  if( fTISlot > 0 ) {
    if( TI_TRIGGER_TIME_FOUND ) {
      //    cout << "TI ROC: " << fTICrate << "   TI Time: " << titime << endl;
      for( auto& it: fTrigTimeShiftMap ) {
        if( it.second < -3 || it.second > 3 ) {
          cout << "Big ADC Trigger Time Shift, ROC " << fTICrate << endl;
          cout << it.first << " " << it.second << endl;
        }
      }
    } else {
      cout << "TI Trigger Time Not found for event type = " << evdata.GetEvType()
           << " event num = " << evdata.GetEvNum() << " TI Crate = " << fTICrate
           << " TI Slot = " << fTISlot << endl;
    }
  }
#endif
  fRawHitList->Sort(SINT(fNRawHits));

  if( tdcref_miss )
    ++fNTDCRef_miss;
  if( adcref_miss )
    ++fNADCRef_miss;
  return SINT(fNRawHits);		// Does anything care what is returned?
}

/**
\brief Get the time shift for a module

\details The time shift that is the trigger time reported by the module
 minus the trigger time reported by the TI. Results for the current event
 are cached in fTrigTimeShiftMap.

\param[in] slot Slot number of module
\param[in] titime Trigger time from TI

\return Difference between module time and TI time
*/

Int_t THcHitList::GetTimeShift( UInt_t slot, UInt_t titime )
{
  Int_t timeshift = 0;

  auto ishift = fTrigTimeShiftMap.find(slot);
  if( ishift == fTrigTimeShiftMap.end() ) {
    auto ifadc = fFADCSlotMap.find(slot);
    if( ifadc != fFADCSlotMap.end() ) {
      timeshift = static_cast<Int_t>(ifadc->second->GetTriggerTime() - titime);
      fTrigTimeShiftMap.emplace(slot, timeshift);
    }
  } else
    timeshift = ishift->second;

  return timeshift;
}

/**
\brief Get the reference time from a collection of hits

\param[in] nhit Number of hits in the hit collection
\param[in] timeshift Time correction to apply in units of 1/64 ns
\param[in] cut Threshold above (>=) which reference time is accepted
\param[out] reftime Extracted reference time in units of 4 ns. This is the value
 for the first hit above cut, or otherwise the value for the last hit in the
 collection. Hits are checked in order from 0 to nhit-1.
\param[out] difftime Difference between extracted reftime and that of previous hit
\param[in] get_data Method for retrieving time for given hit number between 0
 and nhit-1

\return True if reftime above cut, false otherwise
*/

Bool_t
THcHitList::GetRefTime( UInt_t nhit, Int_t timeshift, UInt_t cut,
                        UInt_t& reftime, Int_t& difftime,
                        const std::function<UInt_t( UInt_t )>& get_data )
{
  Bool_t goodreftime = kFALSE;
  UInt_t prevtime = 0;
  reftime = 0;
  difftime = 0;
  for( UInt_t ihit = 0; ihit < nhit; ihit++ ) {
    reftime = get_data(ihit);
    reftime += 64 * timeshift;
    if( ihit != 0 )
      difftime = static_cast<Int_t>(reftime - prevtime);
    prevtime = reftime;
    if( reftime >= cut ) {
      goodreftime = kTRUE;
      break;
    }
  }
  return goodreftime;
}

void THcHitList::CreateMissReportParms(const char *prefix) const
{
  /**

\brief Create parameters to hold missing reference time statistics

Parameters created are ${prefix}_tdcref_miss and ${prefix}_adcref_miss

  */
  cout << "Defining " << Form("%s_tdcref_miss", prefix) << " and "
       << Form("%s_adcref_miss", prefix) << endl;
  gHcParms->Define(Form("%s_tdcref_miss", prefix),
                   "Missing TDC reference times", fNTDCRef_miss);
  gHcParms->Define(Form("%s_adcref_miss", prefix),
                   "Missing ADC reference times", fNADCRef_miss);
}

void THcHitList::MissReport(const char *name) const
{
  cout << "Missing Ref times:"
       << setw(20) << name
       << setw(10) << fNTDCRef_miss
       << setw(10) << fNADCRef_miss
       << endl;
}

ClassImp(THcHitList)
