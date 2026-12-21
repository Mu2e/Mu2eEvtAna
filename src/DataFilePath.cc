// Locate package data files (e.g. MVA weights) from a work area or an installed musing.
#include "Mu2eEvtAna/inc/DataFilePath.hh"

#include <fstream>
#include <sstream>
#include <stdexcept>
#include <cstdlib>
#include <string>

#include "Offline/ConfigTools/inc/ConfigFileLookupPolicy.hh"
#include "cetlib_except/exception.h"

namespace Mu2eEvtAna {

  namespace {
    bool Exists(const std::string& path) { return std::ifstream(path).good(); }
  }

  TString DataFilePath(const char* relative_name, const char* legacy_root) {
    const std::string rel(relative_name);
    std::ostringstream tried;

    // 1. $MU2EEVTANA_DIR/<relative>
    const char* pkg = std::getenv("MU2EEVTANA_DIR");
    if(pkg && *pkg) {
      const std::string path = std::string(pkg) + "/" + rel;
      if(Exists(path)) return path.c_str();
      tried << "\n  $MU2EEVTANA_DIR: " << path << " (not found)";
    } else {
      tried << "\n  $MU2EEVTANA_DIR: not set";
    }

    // 2. mu2e::ConfigFileLookupPolicy: Mu2eEvtAna/<relative> in the $MU2E_SEARCH_PATH directories
    const std::string search_name = "Mu2eEvtAna/" + rel;
    const char* sp = std::getenv("MU2E_SEARCH_PATH");
    if(sp && *sp) {
      try {
        mu2e::ConfigFileLookupPolicy lookup;
        const std::string path = lookup(search_name);
        if(Exists(path)) return path.c_str();
      } catch(const cet::exception&) {
        // not found in the search path, try the legacy location
      }
      tried << "\n  $MU2E_SEARCH_PATH: " << search_name << " not found in " << sp;
    } else {
      tried << "\n  $MU2E_SEARCH_PATH: not set";
    }

    // 3. legacy: <legacy_root>/Mu2eEvtAna/<relative> (legacy_root defaults to $MUSE_WORK_DIR or ".")
    TString root(legacy_root ? legacy_root : "");
    if(root == "") {
      const char* work = std::getenv("MUSE_WORK_DIR");
      root = (work && *work) ? work : ".";
    }
    const std::string legacy = std::string(root.Data()) + "/" + search_name;
    if(Exists(legacy)) return legacy.c_str();
    tried << "\n  work area: " << legacy << " (not found)";

    throw std::runtime_error("Mu2eEvtAna data file '" + rel + "' not found. Locations tried:" + tried.str());
  }

}
