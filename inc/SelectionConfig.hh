//
// SelectionConfig: histogram selection sets, cuts and control regions read from a JSON file.
// Schema "mu2eevtana.selections/1", see the "Configurable selection sets" section of the README.
//
// The configuration is parsed and validated once (Load); evaluating a set for a candidate track is then a loop over
// pre-resolved predicates on registered variables (see Variables()). There is no free-form expression language.
//
#ifndef MU2EEVTANA_SELECTIONCONFIG_HH
#define MU2EEVTANA_SELECTIONCONFIG_HH

#include <functional>
#include <map>
#include <string>
#include <vector>

namespace Mu2eEvtAna {
  class ConvAna;
  struct Track_t;

  // What a cut sees: the analyzer (event, trigger, other tracks, CRV clusters) and the candidate track
  struct SelectionContext {
    const ConvAna* ana = nullptr;
    const Track_t* trk = nullptr;
  };

  // A named quantity a cut can test. Scalar variables give one value per candidate; vector variables give a list of
  // values (e.g. one per CRV cluster) and a cut on them must state a quantifier (any/all/none).
  struct SelectionVariable {
    std::string name;
    std::string description;
    std::string units;
    bool        is_vector = false;
    std::function<double(const SelectionContext&)>                   scalar;
    std::function<void(const SelectionContext&, std::vector<double>&)> vector;
  };

  class SelectionConfig {
  public:
    static constexpr const char* kSchema = "mu2eevtana.selections/1";

    enum Quantifier { kNone = 0, kAny, kAll, kNoneOf };

    // One node of a cut expression: a predicate on a variable or a combinator of other nodes
    struct Expr {
      enum Kind { kLeaf, kAll_, kAny_, kNot } kind = kLeaf;
      std::string        text;                    // JSON of the node, for the set index
      const SelectionVariable* var = nullptr;
      bool   abs = false;
      Quantifier quant = kNone;
      bool   has_min = false, has_max = false, has_gt = false, has_le = false, has_eq = false, has_ne = false;
      bool   has_outside = false, has_in = false;
      double min = 0., max = 0., gt = 0., le = 0., eq = 0., ne = 0., out_lo = 0., out_hi = 0.;
      std::vector<double> in;
      std::vector<Expr>   children;               // operands of all/any/not
      bool Evaluate(const SelectionContext& ctx) const;
    private:
      bool Test(double x) const;
    };

    struct Cut {
      std::string name;
      Expr        expr;
    };

    // A signal-region style set or a control region derived from one
    struct Set {
      int                      id = -1;
      std::string              name;
      std::string              description;
      int                      parent = -1;      // id of the parent set for a region, else -1
      std::string              derivation;       // how a region differs from its parent, e.g. "invert crv"
      std::vector<std::string> hists;            // histogram types to book: evt, trk, crv, sys, trs
      std::vector<Cut>         cuts;             // all must pass
      bool Passes(const SelectionContext& ctx) const {
        for(const auto& cut : cuts) if(!cut.expr.Evaluate(ctx)) return false;
        return true;
      }
    };

    // Parse and validate a file / a JSON text. Return false and fill error (which says what and where) on failure.
    // max_id is the exclusive upper limit on set ids (the analyzer passes kMaxHists).
    bool Load(const std::string& path, std::string& error, int max_id = 10000);
    bool LoadText(const std::string& text, std::string& error, const std::string& source = "<text>", int max_id = 10000);

    const std::vector<Set>& Sets() const { return sets_; }
    const std::string&      Text() const { return text_; }
    const std::string&      Source() const { return source_; }

    // JSON index of the sets: [{"id", "name", "parent", "derivation", "hists", "cuts": [{"name", "cut"}]}]
    std::string IndexJSON() const;

    static const std::vector<SelectionVariable>& Variables();
    static const SelectionVariable*              FindVariable(const std::string& name);
    // Human-readable table of the variables ("name  [units]  description"), also usable from a macro:
    //   Mu2eEvtAna::SelectionConfig::PrintVariables();
    static std::string VariableTable();
    static void        PrintVariables();

  private:
    std::vector<Set> sets_;
    std::string      text_;
    std::string      source_;
  };
}
#endif
