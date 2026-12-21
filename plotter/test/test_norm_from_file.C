// Test Process_t::rate_from_norm: normalization from the ngen and livetime of the Norm tree.
//
// Usage: root.exe -q -b -l 'Mu2eEvtAna/plotter/test/test_norm_from_file.C("<output directory>")'
// Returns the number of failed checks.

#include "../Plotter.C"

using namespace mu2eplot;

namespace norm_test {

  int nfail_ = 0;

  void check(const bool pass, const TString& what) {
    printf("  [%s] %s\n", (pass) ? "PASS" : "FAIL", what.Data());
    if(!pass) ++nfail_;
  }

  bool close_to(const double a, const double b) { return std::fabs(a - b) <= 1.e-9*std::max(1., std::fabs(b)); }

  struct Entry_t { Long64_t ngen, nntuple, nseen, nproc, proc_ok, ngen_ok, live_ok; double livetime; };

  // A histogram file with a Norm tree of the given entries. flags = false writes the older Norm tree (nseen only,
  // ngen = the entry count)
  void make_file(const TString& name, const std::vector<Entry_t>& entries, const bool flags = true) {
    TFile f(name, "RECREATE");
    f.mkdir("Ana")->mkdir("Hist")->mkdir("trk_1")->cd();
    TH1F* h = new TH1F("p", "Track momentum", 10, 0., 100.);
    for(int bin = 1; bin <= 10; ++bin) { h->SetBinContent(bin, 10.); h->SetBinError(bin, 3.); }
    h->Write();
    f.GetDirectory("Ana")->mkdir("data")->cd();
    TTree* t = new TTree("Norm", "Normalization information");
    Entry_t e{};
    t->Branch("ngen", &e.ngen); t->Branch("nntuple", &e.nntuple); t->Branch("nseen", &e.nseen);
    if(flags) {
      t->Branch("nproc", &e.nproc); t->Branch("proc_ok", &e.proc_ok); t->Branch("ngen_ok", &e.ngen_ok);
      t->Branch("livetime", &e.livetime); t->Branch("live_ok", &e.live_ok);
    }
    for(const auto& entry : entries) { e = entry; t->Fill(); }
    t->Write();
    f.Close();
  }

  // init() result and the process' norm_ for a single process
  struct Result_t { int rc; double norm; };
  Result_t run(const TString& file, const ExposureKind_t kind, const double rate, const bool allow_missing = false,
               const double emin = 0., const double emax = 1.) {
    Plotter plotter;
    plotter.figdir_   = "norm_test_figs";
    plotter.exposure_.npot = 1.; plotter.exposure_.livetime = 1.; plotter.exposure_.nmuons = 1.;
    plotter.allow_missing_events_ = allow_missing;
    plotter.add_background("b", "B", kRed, file, 1., kind).rate_from_norm(rate, emin, emax);
    const int rc = plotter.init();
    return {rc, plotter.process("b")->norm_};
  }
}

int test_norm_from_file(TString outdir = "norm_test") {
  using namespace norm_test;
  gSystem->mkdir(outdir, true);
  const TString d = outdir + "/";

  //                       ngen  nntuple nseen nproc proc_ok ngen_ok live_ok livetime
  make_file(d + "full.root"   , {{1000, 200, 200, 200, 1, 1, 0, 0.}});
  make_file(d + "partial.root", {{1000, 200,  50, 200, 1, 1, 0, 0.}});                       // a quarter processed
  make_file(d + "threads.root", {{1000, 200, 200, 200, 1, 1, 0, 0.}, {500, 100, 100, 100, 1, 1, 0, 0.}});
  make_file(d + "live.root"   , {{0, 200, 200, 200, 1, 0, 1, 400.}});
  make_file(d + "nogen.root"  , {{0, 200, 200, 200, 1, 0, 1, 400.}});                       // livetime but no N(gen)
  make_file(d + "onebad.root" , {{1000, 200, 200, 200, 1, 1, 0, 0.}, {0, 100, 100, 100, 1, 0, 0, 0.}});
  make_file(d + "missing.root", {{1000, 200, 200, 190, 0, 1, 0, 0.}});                      // events may be missing
  make_file(d + "old.root"    , {{200, 200, 200, 0, 0, 0, 0, 0.}}, false);                  // ngen = entry count: a placeholder

  printf("Normalization from the Norm tree:\n");
  Result_t r = run(d + "full.root", kPOT, 5.);
  check(r.rc == 0 && close_to(r.norm, 5./1000.), "rate/N(gen)");
  r = run(d + "partial.root", kPOT, 5.);
  check(r.rc == 0 && close_to(r.norm, 5./250.), "N(gen) scaled by nseen/nntuple for partial processing");
  r = run(d + "threads.root", kPOT, 1.);
  check(r.rc == 0 && close_to(r.norm, 1./1500.), "Norm entries are summed");
  r = run(d + "full.root", kPOT, 5., false, 100., 110.);
  check(r.rc == 0 && close_to(r.norm, 5./1000.*10.), "flat generation range multiplies by emax - emin");
  r = run(d + "live.root", kLivetime, 1.);
  check(r.rc == 0 && close_to(r.norm, 1./400.), "livetime sample: rate per second / livetime");
  r = run(d + "nogen.root", kPOT, 1.);
  check(r.rc != 0, "N(gen) unavailable fails init");
  r = run(d + "full.root", kLivetime, 1.);
  check(r.rc != 0, "livetime unavailable fails init");
  r = run(d + "onebad.root", kPOT, 1.);
  check(r.rc != 0, "one entry without N(gen) makes it unavailable");
  r = run(d + "old.root", kPOT, 1.);
  check(r.rc != 0, "an older Norm tree without flags is unavailable (its ngen is not N(gen))");
  r = run(d + "missing.root", kPOT, 1.);
  check(r.rc != 0, "possible missing events fail init");
  r = run(d + "missing.root", kPOT, 1., true);
  check(r.rc == 0 && close_to(r.norm, 1./1000.), "allow_missing_events_ accepts them");

  Plotter both;
  both.exposure_.npot = 1.;
  both.add_background("b", "B", kRed, d + "full.root", 1.).rate_from_norm(1.).expected(200);
  check(both.init() != 0, "rate_from_norm with expected() is refused (double correction)");

  printf("%i check(s) failed\n", nfail_);
  return nfail_;
}
