//
// SelectionConfig: parse, validate and evaluate JSON selection sets (see inc/SelectionConfig.hh)
//
#include "Mu2eEvtAna/inc/SelectionConfig.hh"
#include "Mu2eEvtAna/inc/MiniJson.hh"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace Mu2eEvtAna {
  using minijson::Value;

  namespace {
    const char* const kHistTypes[] = {"evt", "trk", "crv", "sys", "trs"};

    [[noreturn]] void Fail(const std::string& where, const Value* v, const std::string& msg) {
      std::string out = where;
      if(v && v->line > 0) out += " (line " + std::to_string(v->line) + ")";
      throw std::runtime_error(out + ": " + msg);
    }

    void CheckKeys(const Value& obj, const std::string& where, const std::vector<std::string>& allowed) {
      for(const auto& key : obj.keys) {
        if(std::find(allowed.begin(), allowed.end(), key) == allowed.end()) {
          std::string list;
          for(const auto& a : allowed) list += (list.empty() ? "" : ", ") + a;
          Fail(where, &obj, "unknown key \"" + key + "\" (allowed: " + list + ")");
        }
      }
    }

    double GetNumber(const Value& v, const std::string& where, const std::string& key) {
      if(v.IsNumber()) return v.num;
      if(v.IsBool())   return v.b ? 1. : 0.;
      Fail(where, &v, "\"" + key + "\" must be a number, found " + Value::TypeName(v.type));
    }

    std::string GetString(const Value& obj, const std::string& where, const std::string& key, bool required) {
      const Value* v = obj.Find(key);
      if(!v) {
        if(required) Fail(where, &obj, "missing required key \"" + key + "\"");
        return "";
      }
      if(!v->IsString()) Fail(where, v, "\"" + key + "\" must be a string");
      return v->str;
    }

    std::vector<std::string> GetHists(const Value& v, const std::string& where) {
      if(!v.IsArray() || v.arr.empty()) Fail(where, &v, "\"hists\" must be a non-empty array of strings");
      std::vector<std::string> out;
      for(const auto& item : v.arr) {
        if(!item.IsString()) Fail(where, &item, "\"hists\" entries must be strings");
        const auto it = std::find(std::begin(kHistTypes), std::end(kHistTypes), item.str);
        if(it == std::end(kHistTypes)) Fail(where, &item, "unknown histogram type \"" + item.str + "\" (allowed: evt, trk, crv, sys, trs)");
        if(std::find(out.begin(), out.end(), item.str) == out.end()) out.push_back(item.str);
      }
      return out;
    }

    //----------------------------------------------------------------------------------
    // Expression parser with named-cut resolution
    class ExprBuilder {
    public:
      explicit ExprBuilder(const Value* cuts) {
        if(!cuts) return;
        if(!cuts->IsObject()) Fail("\"cuts\"", cuts, "must be an object mapping cut names to cuts");
        for(size_t i = 0; i < cuts->keys.size(); ++i) defs_[cuts->keys[i]] = &cuts->vals[i];
      }

      // Validate every named cut now, so unused cuts with errors are caught too
      void ParseAllNamed() { for(const auto& d : defs_) Named(d.first, "\"cuts\""); }

      const SelectionConfig::Expr& Named(const std::string& name, const std::string& where) {
        auto it = parsed_.find(name);
        if(it != parsed_.end()) return it->second;
        auto def = defs_.find(name);
        if(def == defs_.end()) Fail(where, nullptr, "unknown cut \"" + name + "\" (not defined in \"cuts\")");
        if(visiting_.count(name)) Fail("cut \"" + name + "\"", def->second, "cut definitions refer to each other in a cycle");
        visiting_.insert(name);
        SelectionConfig::Expr e = Parse(*def->second, "cut \"" + name + "\"");
        visiting_.erase(name);
        return parsed_.emplace(name, std::move(e)).first->second;
      }

      // A cut given as a name or an inline object
      SelectionConfig::Expr Item(const Value& v, const std::string& where) {
        if(v.IsString()) return Named(v.str, where);
        if(v.IsObject()) return Parse(v, where);
        Fail(where, &v, std::string("expected a cut name or a cut object, found ") + Value::TypeName(v.type));
      }

      SelectionConfig::Expr Parse(const Value& v, const std::string& where, int depth = 0) {
        using E = SelectionConfig::Expr;
        if(depth > 20) Fail(where, &v, "cuts nested too deeply");
        if(!v.IsObject()) Fail(where, &v, std::string("a cut must be an object, found ") + Value::TypeName(v.type));
        E e;
        e.text = minijson::Dump(v);
        const bool comb = v.Find("all") || v.Find("any") || v.Find("not");
        if(comb) {
          const int n = (v.Find("all") ? 1 : 0) + (v.Find("any") ? 1 : 0) + (v.Find("not") ? 1 : 0);
          if(n != 1 || v.Find("var")) Fail(where, &v, "a combinator cut must have exactly one of \"all\", \"any\", \"not\" and no \"var\"");
          CheckKeys(v, where, {"all", "any", "not", "description"});
          if(const Value* neg = v.Find("not")) {
            e.kind = E::kNot;
            e.children.push_back(Item(*neg, where + " > not"));
          } else {
            const bool is_all = v.Find("all") != nullptr;
            const Value* a = is_all ? v.Find("all") : v.Find("any");
            const std::string key = is_all ? "all" : "any";
            if(!a->IsArray() || a->arr.empty()) Fail(where, a, "\"" + key + "\" must be a non-empty array of cuts");
            e.kind = is_all ? E::kAll_ : E::kAny_;
            for(const auto& child : a->arr) e.children.push_back(Item(child, where + " > " + key));
          }
          return e;
        }

        CheckKeys(v, where, {"var", "min", "max", "gt", "le", "eq", "ne", "in", "outside", "abs", "quant", "description"});
        e.kind = E::kLeaf;
        const std::string vname = GetString(v, where, "var", true);
        e.var = SelectionConfig::FindVariable(vname);
        if(!e.var) Fail(where, v.Find("var"), "unknown variable \"" + vname + "\" (list them with Mu2eEvtAna::SelectionConfig::PrintVariables())");
        if(const Value* x = v.Find("abs")) {
          if(!x->IsBool()) Fail(where, x, "\"abs\" must be true or false");
          e.abs = x->b;
        }
        if(const Value* x = v.Find("quant")) {
          if(!x->IsString()) Fail(where, x, "\"quant\" must be a string");
          if     (x->str == "any" ) e.quant = SelectionConfig::kAny;
          else if(x->str == "all" ) e.quant = SelectionConfig::kAll;
          else if(x->str == "none") e.quant = SelectionConfig::kNoneOf;
          else Fail(where, x, "\"quant\" must be \"any\", \"all\" or \"none\"");
        }
        if(e.var->is_vector && e.quant == SelectionConfig::kNone)
          Fail(where, &v, "variable \"" + vname + "\" has several values per candidate: give \"quant\": \"any\", \"all\" or \"none\"");
        if(!e.var->is_vector && e.quant != SelectionConfig::kNone)
          Fail(where, &v, "\"quant\" only applies to multi-valued variables, and \"" + vname + "\" is a single value");
        int nops = 0;
        auto num = [&](const char* key, bool& has, double& val) {
          if(const Value* x = v.Find(key)) { has = true; val = GetNumber(*x, where, key); ++nops; }
        };
        num("min", e.has_min, e.min); num("max", e.has_max, e.max);
        num("gt" , e.has_gt , e.gt ); num("le" , e.has_le , e.le );
        num("eq" , e.has_eq , e.eq ); num("ne" , e.has_ne , e.ne );
        if(const Value* x = v.Find("in")) {
          if(!x->IsArray() || x->arr.empty()) Fail(where, x, "\"in\" must be a non-empty array of numbers");
          e.has_in = true; ++nops;
          for(const auto& item : x->arr) e.in.push_back(GetNumber(item, where, "in"));
        }
        if(const Value* x = v.Find("outside")) {
          if(!x->IsArray() || x->arr.size() != 2) Fail(where, x, "\"outside\" must be an array [low, high]");
          e.has_outside = true; ++nops;
          e.out_lo = GetNumber(x->arr[0], where, "outside"); e.out_hi = GetNumber(x->arr[1], where, "outside");
          if(!(e.out_lo < e.out_hi)) Fail(where, x, "\"outside\" needs low < high");
        }
        if(nops == 0) Fail(where, &v, "a cut on \"" + vname + "\" needs at least one of min, max, gt, le, eq, ne, in, outside");
        if(e.has_min && e.has_max && !(e.min < e.max)) Fail(where, &v, "min must be below max (the range is [min, max))");
        return e;
      }

    private:
      std::map<std::string, const Value*>              defs_;
      std::map<std::string, SelectionConfig::Expr>     parsed_;
      std::set<std::string>                            visiting_;
    };
  } // anonymous namespace

  //------------------------------------------------------------------------------------
  // Evaluation
  bool SelectionConfig::Expr::Test(double x) const {
    if(!std::isfinite(x)) return false;
    if(abs) x = std::fabs(x);
    if(has_min && !(x >= min)) return false;
    if(has_max && !(x <  max)) return false;
    if(has_gt  && !(x >  gt )) return false;
    if(has_le  && !(x <= le )) return false;
    if(has_eq  && !(x == eq )) return false;
    if(has_ne  && !(x != ne )) return false;
    if(has_in) {
      bool found = false;
      for(const double y : in) if(x == y) { found = true; break; }
      if(!found) return false;
    }
    if(has_outside && (x >= out_lo && x < out_hi)) return false;
    return true;
  }

  bool SelectionConfig::Expr::Evaluate(const SelectionContext& ctx) const {
    switch(kind) {
    case kAll_: for(const auto& c : children) if(!c.Evaluate(ctx)) return false; return true;
    case kAny_: for(const auto& c : children) if( c.Evaluate(ctx)) return true ; return false;
    case kNot : return !children[0].Evaluate(ctx);
    default: break;
    }
    if(!var->is_vector) return Test(var->scalar(ctx));
    thread_local std::vector<double> values;
    values.clear();
    var->vector(ctx, values);
    bool any = false, all = true;
    for(const double x : values) {
      if(Test(x)) any = true; else all = false;
    }
    switch(quant) {
    case kAny   : return any;
    case kAll   : return all;
    default     : return !any;
    }
  }

  //------------------------------------------------------------------------------------
  // Loading
  bool SelectionConfig::Load(const std::string& path, std::string& error, int max_id) {
    std::ifstream in(path);
    if(!in.is_open()) { error = "Unable to open selection config file " + path; return false; }
    std::stringstream buffer;
    buffer << in.rdbuf();
    return LoadText(buffer.str(), error, path, max_id);
  }

  bool SelectionConfig::LoadText(const std::string& text, std::string& error, const std::string& source, int max_id) {
    sets_.clear();
    text_ = text;
    source_ = source;
    try {
      const Value root = minijson::Parse(text);
      if(!root.IsObject()) Fail("top level", &root, "the file must contain a JSON object");
      CheckKeys(root, "top level", {"schema", "description", "cuts", "sets"});
      const Value* schema = root.Find("schema");
      if(!schema || !schema->IsString()) Fail("top level", schema, std::string("missing \"schema\": \"") + kSchema + "\"");
      if(schema->str != kSchema) Fail("top level", schema, "unsupported schema \"" + schema->str + "\" (this version reads \"" + kSchema + "\")");

      ExprBuilder builder(root.Find("cuts"));
      builder.ParseAllNamed();

      const Value* sets = root.Find("sets");
      if(!sets || !sets->IsArray() || sets->arr.empty()) Fail("top level", sets, "\"sets\" must be a non-empty array");

      std::map<int, std::string> used_ids;
      std::set<std::string> used_names;
      auto register_id = [&](const Value& obj, const std::string& where, int& id, std::string& name) {
        const Value* idv = obj.Find("id");
        if(!idv || !idv->IsNumber() || std::floor(idv->num) != idv->num) Fail(where, idv ? idv : &obj, "\"id\" must be an integer");
        id = (int) idv->num;
        if(id < 0 || id >= max_id) Fail(where, idv, "id " + std::to_string(id) + " is outside the allowed range [0, " + std::to_string(max_id) + ")");
        name = GetString(obj, where, "name", true);
        if(name.empty()) Fail(where, &obj, "\"name\" must not be empty");
        if(used_ids.count(id)) Fail(where, idv, "duplicate id " + std::to_string(id) + " (already used by \"" + used_ids[id] + "\")");
        if(used_names.count(name)) Fail(where, &obj, "duplicate name \"" + name + "\"");
        used_ids[id] = name; used_names.insert(name);
      };

      int iset = 0;
      for(const auto& sv : sets->arr) {
        const std::string where = "sets[" + std::to_string(iset++) + "]";
        if(!sv.IsObject()) Fail(where, &sv, "a set must be an object");
        CheckKeys(sv, where, {"id", "name", "description", "cuts", "hists", "regions"});
        Set set;
        register_id(sv, where, set.id, set.name);
        const std::string swhere = "set \"" + set.name + "\"";
        set.description = GetString(sv, swhere, "description", false);
        const Value* cuts = sv.Find("cuts");
        if(!cuts || !cuts->IsArray()) Fail(swhere, cuts ? cuts : &sv, "\"cuts\" must be an array of cut names or cut objects");
        int inline_count = 0;
        for(const auto& item : cuts->arr) {
          Cut cut;
          cut.name = item.IsString() ? item.str : "inline" + std::to_string(inline_count++);
          cut.expr = builder.Item(item, swhere + " > cuts");
          for(const auto& other : set.cuts) if(other.name == cut.name) Fail(swhere, &item, "cut \"" + cut.name + "\" is listed twice");
          set.cuts.push_back(std::move(cut));
        }
        if(const Value* h = sv.Find("hists")) set.hists = GetHists(*h, swhere);
        else                                  set.hists = {"evt", "trk"};
        sets_.push_back(set);

        if(const Value* regions = sv.Find("regions")) {
          if(!regions->IsArray()) Fail(swhere, regions, "\"regions\" must be an array");
          int ireg = 0;
          for(const auto& rv : regions->arr) {
            const std::string rwhere0 = swhere + " > regions[" + std::to_string(ireg++) + "]";
            if(!rv.IsObject()) Fail(rwhere0, &rv, "a region must be an object");
            CheckKeys(rv, rwhere0, {"id", "name", "description", "invert", "replace", "drop", "add", "hists"});
            Set reg;
            register_id(rv, rwhere0, reg.id, reg.name);
            const std::string rwhere = "region \"" + reg.name + "\" of set \"" + set.name + "\"";
            reg.description = GetString(rv, rwhere, "description", false);
            reg.parent = set.id;
            reg.cuts = set.cuts;
            auto find_cut = [&](const std::string& name, const Value& at, const char* op) -> Cut& {
              for(auto& c : reg.cuts) if(c.name == name) return c;
              Fail(rwhere, &at, std::string("\"") + op + "\" names \"" + name + "\", which is not in the cut list of set \"" + set.name + "\"");
            };
            auto names = [&](const char* key) {
              std::vector<std::string> out;
              if(const Value* a = rv.Find(key)) {
                if(!a->IsArray()) Fail(rwhere, a, std::string("\"") + key + "\" must be an array of cut names");
                for(const auto& item : a->arr) {
                  if(!item.IsString()) Fail(rwhere, &item, std::string("\"") + key + "\" entries must be cut names");
                  out.push_back(item.str);
                }
              }
              return out;
            };
            std::string how;
            if(const Value* rep = rv.Find("replace")) {
              if(!rep->IsObject()) Fail(rwhere, rep, "\"replace\" must be an object {cut name: new cut}");
              for(size_t i = 0; i < rep->keys.size(); ++i) {
                Cut& c = find_cut(rep->keys[i], rep->vals[i], "replace");
                c.expr = builder.Item(rep->vals[i], rwhere + " > replace");
                how += (how.empty() ? "" : "; ") + std::string("replace ") + rep->keys[i];
              }
            }
            for(const auto& n : names("invert")) {
              Cut& c = find_cut(n, *rv.Find("invert"), "invert");
              Expr neg; neg.kind = Expr::kNot; neg.text = "{\"not\":" + c.expr.text + "}";
              neg.children.push_back(c.expr);
              c.expr = neg;
              how += (how.empty() ? "" : "; ") + std::string("invert ") + n;
            }
            for(const auto& n : names("drop")) {
              find_cut(n, *rv.Find("drop"), "drop");
              reg.cuts.erase(std::remove_if(reg.cuts.begin(), reg.cuts.end(), [&](const Cut& c) { return c.name == n; }), reg.cuts.end());
              how += (how.empty() ? "" : "; ") + std::string("drop ") + n;
            }
            if(const Value* add = rv.Find("add")) {
              if(!add->IsArray()) Fail(rwhere, add, "\"add\" must be an array of cut names or cut objects");
              int nadd = 0;
              for(const auto& item : add->arr) {
                Cut c;
                c.name = item.IsString() ? item.str : "added" + std::to_string(nadd++);
                c.expr = builder.Item(item, rwhere + " > add");
                for(const auto& other : reg.cuts) if(other.name == c.name) Fail(rwhere, &item, "cut \"" + c.name + "\" is already in the region's cut list");
                reg.cuts.push_back(std::move(c));
                how += (how.empty() ? "" : "; ") + std::string("add ") + reg.cuts.back().name;
              }
            }
            reg.derivation = how;
            if(const Value* h = rv.Find("hists")) reg.hists = GetHists(*h, rwhere);
            else reg.hists = set.hists; // regions book the same histogram types as their parent unless told otherwise
            sets_.push_back(std::move(reg));
          }
        }
      }
    } catch(const std::exception& e) {
      error = std::string("Selection config ") + source + ": " + e.what();
      sets_.clear();
      return false;
    }
    return true;
  }

  //------------------------------------------------------------------------------------
  std::string SelectionConfig::IndexJSON() const {
    std::string out = "{\"schema\":" + minijson::Quote(kSchema) + ",\"source\":" + minijson::Quote(source_) + ",\"sets\":[";
    for(size_t i = 0; i < sets_.size(); ++i) {
      const Set& s = sets_[i];
      out += (i ? "," : "");
      out += "{\"id\":" + std::to_string(s.id) + ",\"name\":" + minijson::Quote(s.name);
      out += ",\"parent\":" + (s.parent >= 0 ? std::to_string(s.parent) : std::string("null"));
      out += ",\"derivation\":" + minijson::Quote(s.derivation);
      out += ",\"description\":" + minijson::Quote(s.description) + ",\"hists\":[";
      for(size_t j = 0; j < s.hists.size(); ++j) out += (j ? "," : "") + minijson::Quote(s.hists[j]);
      out += "],\"cuts\":[";
      for(size_t j = 0; j < s.cuts.size(); ++j)
        out += (j ? "," : "") + std::string("{\"name\":") + minijson::Quote(s.cuts[j].name) + ",\"cut\":" + s.cuts[j].expr.text + "}";
      out += "]}";
    }
    return out + "]}";
  }

  std::string SelectionConfig::VariableTable() {
    std::string out;
    size_t width = 0;
    for(const auto& v : Variables()) width = std::max(width, v.name.size());
    for(const auto& v : Variables()) {
      std::string line = v.name + std::string(width - v.name.size() + 2, ' ');
      line += (v.is_vector ? "[multi] " : "        ");
      line += v.description;
      if(!v.units.empty()) line += " [" + v.units + "]";
      out += line + "\n";
    }
    return out;
  }

  void SelectionConfig::PrintVariables() { std::cout << VariableTable(); }

  const SelectionVariable* SelectionConfig::FindVariable(const std::string& name) {
    for(const auto& v : Variables()) if(v.name == name) return &v;
    return nullptr;
  }
}
