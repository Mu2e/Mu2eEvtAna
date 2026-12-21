//
// Normalization information
// Michael MacKenzie (2025)

#ifndef MU2EEVTANA_NORM_T_HH
#define MU2EEVTANA_NORM_T_HH

// ROOT includes
#include "Rtypes.h"

namespace Mu2eEvtAna {
  struct Norm_t {
    Long64_t ngen_    = 0; //N(generated events) from the subruns of the input files; 0 (not the entry count) when ngen_ok_ = 0
    Long64_t nntuple_ = 0; //N(events in the input ntuple)
    Long64_t nseen_   = 0; //N(input entries in the processed range, including those failing the preselection)
    Long64_t npresel_ = 0; //N(entries passing the preselection, i.e. actually read and processed; = nseen_ without one)
    Long64_t naccept_ = 0; //N(accepted events)
    Long64_t nneg_    = 0; //N(negative weight events)
    // From the input files' EventNtuple/subrunNtuple (files made before it existed have none). Nothing is guessed:
    // when a count is unavailable the *_ok_ flag is 0 and the value is not to be used.
    Long64_t nproc_    = 0;  //N(events the ntuple maker processed, summed over the subruns of the files read)
    Long64_t proc_ok_  = 0;  //1 if nproc_ is available and equals the entries of the files read, else 0
    Long64_t ngen_ok_  = 0;  //1 if ngen_ is available (genEventCount in every subrun, none repeated across files), else 0
    Double_t livetime_ = 0.; //cosmic livetime [s], summed over the subruns of the files read
    Long64_t live_ok_  = 0;  //1 if livetime_ is available (cosmicLivetime >= 0 in every subrun, none repeated), else 0
  };
}
#endif
