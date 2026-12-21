// Summarize a Mu2eEvtAna histogram file as ONE JSON document printed between marker lines, so that ROOT's banner and
// log noise cannot break the parsing. Run in the muse environment (no Mu2eEvtAna library is needed):
//   root.exe -q -b 'inspect_file.C("file.root", "<type>/<hist>", 0)'
//
//   path     : the histogram file
//   reference: histogram whose entries/integral are reported per set, "<type>/<name>" (e.g. "trk/obs");
//              if empty, the first histogram of the set's `trk` directory (else `evt`)
//   list_hists: 1 to list every histogram name of each set (default: only the counts)
//
// Layout read: Ana/Hist/<type>_<set>/<hist>, Ana/data/Norm (every leaf of every row), Ana/sets (JSON index of the
// configured sets, as a string), Ana/selection_config. Nothing is derived or defaulted: absent things are absent.
#include <cmath>
#include <cstdio>
#include <map>
#include <set>
#include <string>
#include <vector>
#include "TClass.h"
#include "TDirectory.h"
#include "TFile.h"
#include "TH1.h"
#include "TKey.h"
#include "TLeaf.h"
#include "TList.h"
#include "TNamed.h"
#include "TTree.h"

namespace evtana_inspect {

std::string esc(const std::string& s) {
  std::string o = "\"";
  for(unsigned char c : s) {
    switch(c) {
      case '"' : o += "\\\""; break;
      case '\\': o += "\\\\"; break;
      case '\n': o += "\\n"; break;
      case '\r': o += "\\r"; break;
      case '\t': o += "\\t"; break;
      default:
        if(c < 32) { char b[8]; snprintf(b, sizeof b, "\\u%04x", c); o += b; }
        else o += (char) c;
    }
  }
  return o + "\"";
}

std::string num(double v) {
  if(!std::isfinite(v)) return "null";
  char b[64];
  if(v == std::floor(v) && std::fabs(v) < 1e15) snprintf(b, sizeof b, "%.0f", v);
  else snprintf(b, sizeof b, "%.17g", v);
  return b;
}

bool is_hist(TKey* key) {
  TClass* cl = TClass::GetClass(key->GetClassName());
  return cl && cl->InheritsFrom("TH1");
}

std::string join(const std::vector<std::string>& v) {
  std::string o;
  for(size_t i = 0; i < v.size(); ++i) o += (i ? "," : "") + v[i];
  return o;
}

}  // namespace evtana_inspect

void inspect_file(const char* path, const char* reference = "", int list_hists = 0) {
  using namespace evtana_inspect;
  std::string out = "{";
  auto finish = [&](const std::string& body) {
    printf("\n===MU2EEVTANA_JSON_BEGIN===\n%s\n===MU2EEVTANA_JSON_END===\n", body.c_str());
  };
  TFile* f = TFile::Open(path, "READ");
  if(!f || f->IsZombie()) {
    finish("{\"ok\":false,\"error\":" + esc(std::string("cannot open ") + path) + "}");
    return;
  }
  out += "\"ok\":true,\"file\":" + esc(path) + ",\"size_bytes\":" + num(f->GetSize()) + ",\"reference_requested\":" +
         esc(reference);

  // histogram sets
  std::map<long, std::map<std::string, std::vector<std::string>>> sets;   // id -> type -> histogram names
  std::map<long, std::map<std::string, std::string>> dirs;
  TDirectory* hist = dynamic_cast<TDirectory*>(f->Get("Ana/Hist"));
  if(hist) {
    TIter next(hist->GetListOfKeys());
    while(TKey* key = (TKey*) next()) {
      TClass* cl = TClass::GetClass(key->GetClassName());
      if(!cl || !cl->InheritsFrom("TDirectory")) continue;
      std::string name = key->GetName();
      const size_t us = name.rfind('_');
      if(us == std::string::npos || us + 1 >= name.size() ||
         name.find_first_not_of("0123456789", us + 1) != std::string::npos) continue;
      const long id = std::stol(name.substr(us + 1));
      const std::string type = name.substr(0, us);
      auto* d = dynamic_cast<TDirectory*>(key->ReadObj());
      std::vector<std::string> names;
      if(d) {
        TIter nk(d->GetListOfKeys());
        std::set<std::string> seen;
        while(TKey* hk = (TKey*) nk()) if(is_hist(hk) && seen.insert(hk->GetName()).second) names.push_back(hk->GetName());
      }
      sets[id][type] = names;
      dirs[id][type] = name;
    }
  } else {
    out += ",\"warning\":\"no Ana/Hist directory\"";
  }
  out += ",\"sets\":[";
  bool first_set = true;
  for(auto& [id, types] : sets) {
    out += std::string(first_set ? "" : ",") + "{\"id\":" + std::to_string(id) + ",\"types\":{";
    first_set = false;
    bool ft = true;
    for(auto& [type, names] : types) {
      out += std::string(ft ? "" : ",") + esc(type) + ":" + (list_hists ? "[" : "") ;
      ft = false;
      if(list_hists) {
        std::vector<std::string> q;
        for(auto& n : names) q.push_back(esc(n));
        out += join(q) + "]";
      } else {
        out += std::to_string(names.size());
      }
    }
    out += "}";
    // reference histogram
    std::string rtype, rname;
    const std::string ref = reference;
    if(ref.find('/') != std::string::npos) { rtype = ref.substr(0, ref.find('/')); rname = ref.substr(ref.find('/') + 1); }
    else {
      for(const char* t : {"trk", "evt"}) if(types.count(t) && !types[t].empty()) { rtype = t; rname = types[t][0]; break; }
    }
    if(!rtype.empty() && dirs[id].count(rtype)) {
      auto* h = dynamic_cast<TH1*>(f->Get((std::string("Ana/Hist/") + dirs[id][rtype] + "/" + rname).c_str()));
      if(h) out += ",\"reference\":" + esc(rtype + "/" + rname) + ",\"entries\":" + num(h->GetEntries()) +
                   ",\"integral\":" + num(h->Integral());
      else  out += ",\"reference\":null";
    } else {
      out += ",\"reference\":null";
    }
    out += "}";
  }
  out += "]";

  // Norm tree: every leaf of every row, as read
  TTree* norm = dynamic_cast<TTree*>(f->Get("Ana/data/Norm"));
  if(!norm) norm = dynamic_cast<TTree*>(f->Get("Ana/Norm"));
  if(norm) {
    std::vector<TLeaf*> leaves;
    for(int i = 0; i < norm->GetListOfLeaves()->GetEntries(); ++i) leaves.push_back((TLeaf*) norm->GetListOfLeaves()->At(i));
    std::vector<std::string> cols;
    for(auto* l : leaves) cols.push_back(esc(l->GetName()));
    out += ",\"norm\":{\"columns\":[" + join(cols) + "],\"rows\":[";
    for(Long64_t e = 0; e < norm->GetEntries(); ++e) {
      norm->GetEntry(e);
      std::vector<std::string> kv;
      for(auto* l : leaves) kv.push_back(esc(l->GetName()) + ":" + num(l->GetValue()));
      out += std::string(e ? "," : "") + "{" + join(kv) + "}";
    }
    out += "]}";
  } else {
    out += ",\"norm\":null";
  }

  // configured-set index and the configuration text
  if(auto* t = dynamic_cast<TNamed*>(f->Get("Ana/sets"))) out += ",\"ana_sets\":" + esc(t->GetTitle());
  out += std::string(",\"has_selection_config\":") + (f->Get("Ana/selection_config") ? "true" : "false");
  out += "}";
  f->Close();
  finish(out);
}
