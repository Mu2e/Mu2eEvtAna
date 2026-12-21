#ifndef Mu2eEvtAna_DataFilePath_hh
#define Mu2eEvtAna_DataFilePath_hh
// Locate a data file of the Mu2eEvtAna package, independent of $MUSE_WORK_DIR.
// relative_name is relative to the package root, e.g. "data/trkqual_MLP.weights.xml".
// Lookup order (first existing file wins):
//   1. $MU2EEVTANA_DIR/<relative_name>
//   2. mu2e::ConfigFileLookupPolicy on "Mu2eEvtAna/<relative_name>" ($MU2E_SEARCH_PATH: work area,
//      backing and musing source directories)
//   3. <legacy_root>/Mu2eEvtAna/<relative_name>; legacy_root "" means $MUSE_WORK_DIR, else "."
// Throws std::runtime_error listing every location tried if the file is not found.
#include "TString.h"

namespace Mu2eEvtAna {
  TString DataFilePath(const char* relative_name, const char* legacy_root = "");
}

#endif
