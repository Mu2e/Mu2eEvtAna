#include "Mu2eEvtAna/inc/ConvAna.hh"
#include "Mu2eEvtAna/inc/DataFilePath.hh"

using namespace mu2e;
namespace Mu2eEvtAna {

  //------------------------------------------------------------------------------------
  // Constructor
  ConvAna::ConvAna(int verbose) : Mu2eEvtAna(verbose) {
    //initialize the arrays to null
    for(int ihist = 0; ihist < kMaxHists; ++ihist) {
      sys_hists_[ihist] = nullptr;
    }

    InitNMinusOne();

    // Initialize the MVA models

    if(evaluate_mvas_ > 0) {
      trkqual_ = new TMVA::Reader("!Color:!Silent");
      MVATools::InitializeVariables(*trkqual_, "TrkQual", tree_, trkqual_version_);
      try {
        trkqual_->BookMVA("TrkQual", DataFilePath("data/trkqual_MLP.weights.xml", MVAFilePath().Data()));
      } catch(const std::runtime_error& e) {
        std::cerr << "Error booking TrkQual! " << e.what() << std::endl;
        delete trkqual_;
        trkqual_ = nullptr;
      }

      try {
        pid_ = new TMVA::Reader("!Color:!Silent");
        MVATools::InitializeVariables(*pid_, "PID", tree_, pid_version_);
        pid_->BookMVA("PID", DataFilePath("data/pid_MLP.weights.xml", MVAFilePath().Data()));
      } catch(const std::runtime_error& e) {
        std::cerr << "Error booking PID! " << e.what() << std::endl;
        delete pid_;
        pid_ = nullptr;
      }

      try {
        trkpid_ = new TMVA::Reader("!Color:!Silent");
        MVATools::InitializeVariables(*trkpid_, "TrkPID", tree_, trkpid_version_);
        trkpid_->BookMVA("TrkPID", DataFilePath("data/trkpid_MLP.weights.xml", MVAFilePath().Data()));
      } catch(const std::runtime_error& e) {
        std::cerr << "Error booking TrkPID! " << e.what() << std::endl;
        delete trkpid_;
        trkpid_ = nullptr;
      }

      try {
        cosmic_id_ = new TMVA::Reader("!Color:!Silent");
        MVATools::InitializeVariables(*cosmic_id_, "CosmicID", tree_, cosmic_id_version_);
        cosmic_id_->BookMVA("CosmicID", DataFilePath("data/cosmicid_MLP.weights.xml", MVAFilePath().Data()));
      } catch(const std::runtime_error& e) {
        std::cerr << "Error booking CosmicID! " << e.what() << std::endl;
        delete cosmic_id_;
        cosmic_id_ = nullptr;
      }
    }
  }


  //------------------------------------------------------------------------------------
  // Define the histogram selections
  void ConvAna::InitHistSelections() {

    //-----------------------------------------------------------------------------
    // book histogram selections
    //-----------------------------------------------------------------------------
    struct hist_info_t {
      TString _dsc; // description of the selection
      bool    _trk; // track histograms
      bool    _hlx; // helix histograms
      bool    _smp; // sim particle histograms
      bool    _gnp; // gen particle histograms
      bool    _crv; // CRV histograms
      bool    _sys; // systematic histograms
      bool    _crs; // control regions included
      bool    _trs; // output trees
      hist_info_t(TString dsc = "", bool trk = false, bool hlx = false, bool smp = false, bool gnp = false,
                  bool crv = false, bool sys = false, bool crs = false, bool trs = false)
        : _dsc(dsc), _trk(trk), _hlx(hlx), _smp(smp), _gnp(gnp), _crv(crv), _sys(sys),
          _crs(crs), _trs(trs) {}
    };

    hist_info_t* hist_sets[kMaxHists];
    for (int i=0; i<kMaxHists; i++) {
      hist_sets[i] = nullptr;
    }

    //                                 description                         trk    hlx    simp   genp   crv    sys    crs    trs
    hist_sets[  0] = new hist_info_t("All events, Offline track"        ,  true,  true,  true,  true,  true, false, false, false);
    hist_sets[  1] = new hist_info_t("All events, APR track"            ,  true,  true,  true,  true, false, false, false, false);
    hist_sets[  2] = new hist_info_t("All events, CPR track"            ,  true,  true,  true,  true, false, false, false, false);
    hist_sets[  3] = new hist_info_t("No weights, Offline track"        ,  true,  true,  true,  true, false, false, false, false);
    hist_sets[  4] = new hist_info_t("e- and p > 95"                    ,  true, false,  true, false, false, false, false, false);
    hist_sets[  5] = new hist_info_t("e+ and p > 75"                    ,  true, false,  true, false, false, false, false, false);
    hist_sets[  6] = new hist_info_t("Gen(E) > 95"                      ,  true, false,  true, false, false, false, false, false);
    hist_sets[  7] = new hist_info_t("e+-, TrkID, no MC cut"            ,  true, false,  true, false, false, false, false, false);
    hist_sets[  8] = new hist_info_t("Events with a track"              ,  true, false,  true, false, false, false, false, false);
    hist_sets[ 10] = new hist_info_t("Offline, event selection"         ,  true, false, false, false, false, false,  true, false);
    hist_sets[ 11] = new hist_info_t("e+/-: trigger"                    ,  true, false, false, false, false, false,  true, false);
    hist_sets[ 12] = new hist_info_t("e+/-: failed trigger"             ,  true, false, false, false, false, false,  true, false);
    hist_sets[ 13] = new hist_info_t("e+/-: negative"                   ,  true, false, false, false, false, false,  true, false);
    hist_sets[ 14] = new hist_info_t("e+/-: positive"                   ,  true, false, false, false, false, false,  true, false);
    hist_sets[ 15] = new hist_info_t("e+/-: no weights"                 ,  true, false, false, false, false, false,  true, false);
    hist_sets[ 16] = new hist_info_t("e-: p > 95"                       ,  true, false, false, false, false, false,  true, false);
    hist_sets[ 20] = new hist_info_t("e-: full window"                  ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 21] = new hist_info_t("e-: narrow window"                ,  true,  true,  true,  true, false, false,  true, false);
    hist_sets[ 22] = new hist_info_t("e-: full window, no weights"      ,  true,  true,  true,  true, false, false,  true, false);
    hist_sets[ 23] = new hist_info_t("e-: high error"                   ,  true,  true,  true,  true, false, false,  true, false);
    hist_sets[ 24] = new hist_info_t("e-:  alt ID"                      ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 25] = new hist_info_t("e-: !alt ID"                      ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 30] = new hist_info_t("e-: no CRV veto"                  ,  true, false, false, false,  true, false,  true, false);
    hist_sets[ 31] = new hist_info_t("e+-: no CRV veto or p cut"        ,  true, false, false, false,  true, false,  true, false);
    hist_sets[ 34] = new hist_info_t("e-: low dP(ST)"                   ,  true, false, false, false, false,  true,  true, false);
    hist_sets[ 35] = new hist_info_t("e-: high dP(ST)"                  ,  true, false, false, false, false,  true,  true, false);
    hist_sets[ 40] = new hist_info_t("e+: full window"                  ,  true,  true,  true,  true,  true,  true,  true,  true);
    hist_sets[ 41] = new hist_info_t("e+: narrow window"                ,  true,  true,  true,  true, false, false,  true, false);
    hist_sets[ 42] = new hist_info_t("e+: broad window"                 ,  true,  true,  true,  true, false, false,  true, false);
    hist_sets[ 43] = new hist_info_t("e+: full window, no veto"         ,  true,  true,  true,  true,  true,  true,  true,  true);
    hist_sets[ 45] = new hist_info_t("e+: loose ID for opt"             ,  true,  true,  true,  true,  true,  true,  true,  true);
    hist_sets[ 46] = new hist_info_t("e+: calo cluster"                 ,  true, false, false, false, false,  true,  true, false);
    hist_sets[ 47] = new hist_info_t("e+: no calo cluster"              ,  true, false, false, false, false,  true,  true, false);
    hist_sets[ 50] = new hist_info_t("e+: no CRV veto"                  ,  true, false, false, false,  true, false,  true, false);
    hist_sets[ 51] = new hist_info_t("e+: Test cut set"                 ,  true, false, false, false,  true, false,  true, false);
    hist_sets[ 52] = new hist_info_t("e+: Test cut set"                 ,  true, false, false, false,  true, false,  true, false);
    hist_sets[ 55] = new hist_info_t("e+: cut-and-count analysis set"   ,  true, false, false, false,  true, false,  true, false);
    hist_sets[ 60] = new hist_info_t("e-: Run 1A ID"                    ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 62] = new hist_info_t("e-: Run 1A ID + upstream veto"    ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 65] = new hist_info_t("e-: Run 1A ID, loose time"        ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 66] = new hist_info_t("e-: Run 1A ID, cut-and-count"     ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 73] = new hist_info_t("e-: Optimized cut-set"            ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 74] = new hist_info_t("e-: Optimized cut-set"            ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 75] = new hist_info_t("e-: Provided cut-set"             ,  true,  true,  true,  true,  true,  true,  true,  true);
    hist_sets[ 77] = new hist_info_t("e-: ID, > 3 ST inters"            ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 78] = new hist_info_t("e-: ID, <= 3 ST inters"           ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 79] = new hist_info_t("e-: Test ID set"                  ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 80] = new hist_info_t("e-: 2D (t,p) selection"           ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 81] = new hist_info_t("e-: Initial ID for optimization"  ,  true, false, false, false, false, false, false,  true);
    hist_sets[ 82] = new hist_info_t("e-: Test ID set"                  ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 83] = new hist_info_t("e-: Test ID set"                  ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 85] = new hist_info_t("e-: Nominal target ID, no ST cuts",  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 86] = new hist_info_t("e-: st37plus6up6dn ID, no ST cuts",  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 87] = new hist_info_t("e-: st49hole1to5 ID, no ST cuts"  ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 88] = new hist_info_t("e-: st49hole9to41 ID, no ST cuts" ,  true,  true,  true,  true,  true,  true,  true, false);
    hist_sets[ 89] = new hist_info_t("e-: Common target ID, no ST cuts" ,  true,  true,  true,  true,  true,  true,  true, false);

    for (int i=0; i<kMaxHists; i++) {
      const int index = i % 1000; // base index, ignoring control region offset
      if(!hist_sets[index]) continue;
      const bool is_cr = i >= 1000 && !hist_sets[index]->_crs;
      if(is_cr && !hist_sets[index]->_crs) continue; // control region
      if(i >= 8000) break; //Control regions above 8000 not yet implemented
      evt_hists_[i] = new EventHist_t;
      if(hist_sets[index]->_trk) trk_hists_[i] = new TrackHist_t;
      if(hist_sets[index]->_crv && ! is_cr) crv_hists_[i] = new CRVHist_t;
      if(hist_sets[index]->_sys) sys_hists_[i] = new SysHist_t;
      if(fill_trees_ && hist_sets[index]->_trs) trs_hists_[i] = new Tree_t;
      // FIXME: Add missing histogram types
    }

    if(use_selection_config_) BookConfiguredSets();
  }

  //------------------------------------------------------------------------------------
  // Load the JSON selection sets
  bool ConvAna::SetSelectionConfig(const char* path) {
    std::string error;
    if(!selection_config_.Load(path, error, kMaxHists)) {
      printf("[ConvAna::%s] ERROR: %s\n", __func__, error.c_str());
      use_selection_config_ = false;
      return false;
    }
    use_selection_config_ = true;
    printf("[ConvAna::%s] Loaded %lu configured selection sets/regions from %s\n", __func__, selection_config_.Sets().size(), path);
    return true;
  }

  //------------------------------------------------------------------------------------
  // Book the configured sets and regions, after the hard-coded ones (their ids must not collide)
  void ConvAna::BookConfiguredSets() {
    for(const auto& set : selection_config_.Sets()) {
      const int id = set.id;
      if(id < 0 || id >= kMaxHists || evt_hists_[id] || trk_hists_[id] || crv_hists_[id] || sys_hists_[id] || trs_hists_[id]) {
        printf("[ConvAna::%s] ERROR: Selection config %s: id %i of \"%s\" collides with a hard-coded set that is booked (or is out of range)\n",
               __func__, selection_config_.Source().c_str(), id, set.name.c_str());
        fflush(stdout);
        std::exit(2); // the output would not be what was asked for
      }
      for(const auto& type : set.hists) {
        if     (type == "evt") evt_hists_[id] = new EventHist_t;
        else if(type == "trk") trk_hists_[id] = new TrackHist_t;
        else if(type == "crv") crv_hists_[id] = new CRVHist_t;
        else if(type == "sys") sys_hists_[id] = new SysHist_t;
        else if(type == "trs") { if(fill_trees_) trs_hists_[id] = new Tree_t; }
      }
    }
  }

  //------------------------------------------------------------------------------------
  // Fill the configured sets that the current candidate track passes
  void ConvAna::FillConfiguredSets() {
    SelectionContext ctx;
    ctx.ana = this;
    ctx.trk = track_;
    for(const auto& set : selection_config_.Sets()) {
      if(set.Passes(ctx)) FillAllHistograms(set.id);
    }
  }

  //------------------------------------------------------------------------------------
  // Initialize systematic histograms
  void ConvAna::BookSystematicHist(SysHist_t* Hist, const char* Folder) {
    if(!Hist) {
      throw std::runtime_error("Attempting to book histograms in a null SysHist_t\n");
    }
    for(const int isys : systematics_.Defined()) {
      const TString name = systematics_.GetName(isys);
      Hist->fObs[isys] = new TH1F(Form("obs_%i", isys),Form("%s: Systematic %s",Folder, name.Data()), 300, 80., 110.); //FIXME: This should inherit from the nominal observable binning
      // For debug investigations
      if(fill_verbose_sys_) {
        Hist->fDeltaObs   [isys] = new TH1F(Form("delta_obs_%i"   , isys),Form("%s: Systematic %s: #DeltaObs"   ,Folder, name.Data()), 100, -2., 2.);
        Hist->fWeight     [isys] = new TH1F(Form("weight_%i"      , isys),Form("%s: Systematic %s: Weight"      ,Folder, name.Data()), 100,  0., 2.);
        Hist->fDeltaWeight[isys] = new TH1F(Form("delta_weight_%i", isys),Form("%s: Systematic %s: #DeltaWt/Wt" ,Folder, name.Data()), 100, -1., 1.);
      }
    }
  }

  //------------------------------------------------------------------------------------
  // Initialize the histogram sets
  void ConvAna::BookHistograms(TDirectory* dir) {
    Mu2eEvtAna::BookHistograms(dir);
    if(use_selection_config_ && top_dir_) { // record which ids the configured sets are, and the config they came from
      top_dir_->cd();
      TNamed("sets", selection_config_.IndexJSON().c_str()).Write();
      TNamed("selection_config", selection_config_.Text().c_str()).Write();
      dir->cd();
    }
    for(int ihist = 0; ihist < kMaxHists; ++ihist) {
      if(sys_hists_[ihist]) {
        const char* folder = Form("sys_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookSystematicHist(sys_hists_[ihist], folder);
        dir->cd();
        sys_dirs_[ihist] = subdir;
      }
    }
  }

  //------------------------------------------------------------------------------------
  // Fill the systematic histograms
  void ConvAna::FillSystematicHist(SysHist_t* Hist) {
    if(!Hist) {
      throw std::runtime_error(Form("ConvAna::%s: Attempting to fill histograms in a null SysHist_t\n", __func__));
    }
    if(!track_) return;
    const float obs_o(track_->PFront()), w_o(evt_.weight_);
    for(const int isys : systematics_.Defined()) {
      float obs(obs_o), w(w_o);
      const bool is_up = systematics_.IsUp(isys);
      switch(systematics_.GetType(isys)) {
      case Systematics::kRMCPower:
        if(dataset_ == kRMCE0 || dataset_ == kRMCI0) {
          const float energy = evt_.rmc_energy_;
          if(energy <= 0.) {
            printf("ConvAna::%s: %4i %6i %6i : No RMC energy!\n", __func__,
                   evt_.run_, evt_.subrun_, evt_.event_);

          } else {
            constexpr float kmax = 101.866;
            const double x = energy / kmax;
            const double shift = (is_up) ? 0.5 : -0.5; // rough gauge for a shift in the power-law
            const double nominal = (x < 1.) ? (2.       + 1.)*(2.       + 2.)/kmax*x*std::pow(1.-x, 2      ) : 0.;
            const double shifted = (x < 1.) ? (2.+shift + 1.)*(2.+shift + 2.)/kmax*x*std::pow(1.-x, 2+shift) : 0.;
            const double cdf_nom = phase_space_cdf(97., kmax, 2.); // normalize in the high tail region
            const double cdf_sys = phase_space_cdf(97., kmax, 2.+shift);
            w *= (nominal > 0. && cdf_nom > 0. && cdf_sys > 0.) ? (shifted/cdf_sys) / (nominal / cdf_nom) : 0.;
          }
        }
        break;
      case Systematics::kRMCEndpoint:
        if(dataset_ == kRMCE0 || dataset_ == kRMCI0) {
          const float energy = evt_.rmc_energy_;
          if(energy <= 0.) {
            printf("ConvAna::%s: %4i %6i %6i : No RMC energy!\n", __func__,
                   evt_.run_, evt_.subrun_, evt_.event_);

          } else {
            constexpr float kmax = 101.866;
            const double shift = (is_up) ? 0. : -0.5; // rough gauge for a shift in the endpoint, can't move any higher
            const double x_0 = energy / (kmax);
            const double x   = energy / (kmax + shift);
            const double nominal = (x_0 < 1.) ? 1./kmax        *x_0*std::pow(1.-x_0, 2) : 0.;
            const double shifted = (x   < 1.) ? 1./(kmax+shift)*x  *std::pow(1.-x  , 2) : 0.;
            const double cdf_nom = phase_space_cdf(97., kmax      , 2.); // normalize in the high tail region
            const double cdf_sys = phase_space_cdf(97., kmax+shift, 2.);
            w *= (nominal > 0. && cdf_nom > 0. && cdf_sys > 0.) ? (shifted/cdf_sys) / (nominal / cdf_nom) : 0.;
          }
        }
        break;
      default: break;
      }

      Hist->fObs[isys]->Fill(obs, w);
      if(fill_verbose_sys_) {
        Hist->fDeltaObs   [isys]->Fill(obs - obs_o, w);
        Hist->fWeight     [isys]->Fill(w);
        Hist->fDeltaWeight[isys]->Fill(w-w_o);
      }
    }
  }

  //------------------------------------------------------------------------------------
  // Fill the standard histograms
  void ConvAna::FillAllHistograms(const int index) {
    if(evt_hists_[index]) FillEventHist(evt_hists_[index]);
    if(trk_hists_[index]) FillTrackHist(trk_hists_[index], track_);
    // if(cls_hists_[index]) FillCaloClusterHist(cls_hists_[index], cluster_);
    if(sys_hists_[index]) FillSystematicHist(sys_hists_[index]);
    if(fill_trees_ && trs_hists_[index]) FillTree(trs_hists_[index], track_, nullptr, nullptr);
  }

  //------------------------------------------------------------------------------------
  // Initialize the input ntuple information
  int ConvAna::InitializeInput() {
    Mu2eEvtAna::InitializeInput();
    InitDataset();
    // Pion survival weight of non-Physical RPC samples (none for Physical ones, decided from the input file names, an
    // error if they can't tell): required, an ntuple without it is an error
    InitRPCWeight(dataset_ == kRPCE || dataset_ == kRPCI, kRPCWeightLeaf, true);
    return 0;
  }

  //------------------------------------------------------------------------------------
  // Determine the input sample type from the analysis name
  void ConvAna::InitDataset() {
    // short dataset tags (see scripts/datasets.C), e.g. "ConvAna.rmce0b1s5r0100.m0"
    // and the full dataset names, e.g. "nts.mu2e.RMCPhaseSpace0NExternalMix1BB..."
    struct Match_t { const char* tag; const char* full; Dataset_t dataset; };
    const Match_t matches[] = {
      {"rmce0", "RMCPhaseSpace0NExternal", kRMCE0      },
      {"rmce1", "RMCPhaseSpace1NExternal", kRMCE1      },
      {"rmci0", "RMCPhaseSpace0NInternal", kRMCI0      },
      {"rmci1", "RMCPhaseSpace1NInternal", kRMCI1      },
      {"rpce" , "RPCExternal"            , kRPCE       },
      {"rpci" , "RPCInternal"            , kRPCI       },
      {"cele" , "CeMLeadingLog"          , kCeMinus    },
      {"cpos" , "CePLeadingLog"          , kCePlus     },
      {"cry4a", "CosmicSignal"           , kCosmic     },
      {"dio00", "DIOtail"                , kDIO        },
      {"pbar" , "PbarResampling"         , kPbar       },
      {"fele" , "FlateMinus"             , kFlatMinus  },
      {"fpos" , "FlatePlus"              , kFlatPlus   },
      {"fmum" , "FlatMuMinus"            , kFlatMuMinus},
      {"fmup" , "FlatMuPlus"             , kFlatMuPlus },
      {"fgam" , "FlatGamma"              , kFlatGamma  },
      {"mnbs" , "NoPrimary"              , kNoPrimary  },
      {"mds"  , "ensembleMDS"            , kEnsemble   }
    };
    dataset_ = kUnknown;
    for(const auto& match : matches) {
      if(name_.Contains(match.tag) || name_.Contains(match.full)) {
        dataset_ = match.dataset;
        break;
      }
    }
    is_offspill_ = name_.Contains("bns5");
    // candidate tracks from the primary only, for simulated samples with a primary
    const bool has_track_mc = event_ && event_->trkmcsim;
    // Not for cosmics: the tracks of a cosmic-ray shower are not related to the recorded event primary (prirel is
    // none for ~99% of the cosmic tracks above 90 MeV/c), so the check would drop nearly all of them
    require_primary_ = has_track_mc && dataset_ != kNoPrimary && dataset_ != kEnsemble && dataset_ != kCosmic;
    if(verbose_ > 0 || dataset_ == kUnknown)
      printf("[ConvAna::%s] Name %s --> dataset %s\n", __func__, name_.Data(), DatasetName(dataset_));
    printf("[ConvAna::%s] Candidate tracks %s\n", __func__,
           (require_primary_) ? "must come from the event primary" :
           (!has_track_mc) ? "are not checked for a primary (no track MC info)" :
           "are not checked for a primary (pileup-only, cosmic, or ensemble sample)");
    if(is_offspill_) printf("[ConvAna::%s] Off-spill sample: no upper t0 edge in any selection\n", __func__);
  }

  //------------------------------------------------------------------------------------
  const char* ConvAna::DatasetName(Dataset_t dataset) {
    switch(dataset) {
      case kCeMinus : return "CeMinus";
      case kCePlus  : return "CePlus";
      case kCosmic  : return "Cosmic";
      case kDIO     : return "DIO";
      case kRMCE0   : return "RMCExternal0N";
      case kRMCE1   : return "RMCExternal1N";
      case kRMCI0   : return "RMCInternal0N";
      case kRMCI1   : return "RMCInternal1N";
      case kRPCE    : return "RPCExternal";
      case kRPCI    : return "RPCInternal";
      case kPbar    : return "Pbar";
      case kFlatMinus  : return "FlatMinus";
      case kFlatPlus   : return "FlatPlus";
      case kFlatMuMinus: return "FlatMuMinus";
      case kFlatMuPlus : return "FlatMuPlus";
      case kFlatGamma  : return "FlatGamma";
      case kNoPrimary  : return "NoPrimary";
      case kEnsemble   : return "Ensemble";
      default       : return "Unknown";
    }
  }

  //------------------------------------------------------------------------------------
  // Initialize the output ntuple information
  int ConvAna::InitializeOutput() {
    Mu2eEvtAna::InitializeOutput();
    return 0;
  }

  //------------------------------------------------------------------------------------
  // Initialize event information
  void ConvAna::InitializeEvent() {
    Mu2eEvtAna::InitializeEvent();
    track_ = nullptr;
    calo_cluster_ = nullptr;
    crv_cluster_ = nullptr;
  }

  //------------------------------------------------------------------------------------
  // Initialize track information
  void ConvAna::InitTrack(const rooutil::Track* track, Track_t& trk_par) {
    Mu2eEvtAna::InitTrack(track, trk_par);
    if(!trk_par.IsGood()) return;

    // Initialize MVA scores
    if(evaluate_mvas_) {
      track_ = &trk_par;
      InitTreeData();
      bool good_trkqual(true), good_pid(true), good_trkpid(true), good_cosmic(true);
      good_trkqual &= ValidateVariable(tree_.trkqual_nactive, "TrkQual_nactive");
      good_trkqual &= ValidateVariable(tree_.trkqual_activehitsfraction, "TrkQual_activehitsfraction");
      good_trkqual &= ValidateVariable(tree_.trkqual_nullhitsfraction, "TrkQual_nullhitsfraction");
      good_trkqual &= ValidateVariable(tree_.trkqual_activematsitesfraction, "TrkQual_activematsitesfraction");
      good_trkqual &= ValidateVariable(tree_.trkqual_fitcons, "TrkQual_fitcons");
      good_trkqual &= ValidateVariable(tree_.trkqual_momerr, "TrkQual_momerr");
      good_trkqual &= ValidateVariable(tree_.trkqual_t0err, "TrkQual_t0err");
      good_pid     &= ValidateVariable(tree_.trk_ep, "TrkEP");
      good_pid     &= ValidateVariable(tree_.trk_dt, "TrkDt");
      good_trkpid  &= ValidateVariable(tree_.trk_fitcon, "TrkFitCon");
      good_trkpid  &= ValidateVariable(tree_.trk_logfitcon, "TrkLogFitCon");
      good_trkpid  &= ValidateVariable(tree_.trk_active_ratio, "TrkActiveRatio");
      good_trkpid  &= ValidateVariable(tree_.trk_null_ratio, "TrkNullRatio");
      good_trkpid  &= ValidateVariable(tree_.trk_tzslope, "TrkTZSlope");
      good_trkpid  &= ValidateVariable(tree_.trk_tzslope_sig, "TrkTZSlopeSig");
      good_trkpid  &= ValidateVariable(tree_.trk_tzslope_ratio, "TrkTZSlopeRatio");
      good_cosmic  &= ValidateVariable(tree_.trk_d0, "TrkD0");
      good_cosmic  &= ValidateVariable(tree_.trk_tandip, "TrkTanDip");
      good_cosmic  &= ValidateVariable(tree_.trk_cos, "TrkCosTheta");
      good_cosmic  &= ValidateVariable(tree_.trk_rmax, "TrkRMax");
      if(evaluate_mvas_ > 0) {
        watch_->SetTime("MVAs");
        trk_par.trkqual_   = (good_trkqual && trkqual_  ) ? trkqual_  ->EvaluateMVA("TrkQual")  : -999.f;
        trk_par.pid_       = (good_pid     && pid_      ) ? pid_      ->EvaluateMVA("PID")      : -999.f;
        trk_par.trkpid_    = (good_trkpid  && trkpid_   ) ? trkpid_   ->EvaluateMVA("TrkPID")   : -999.f;
        trk_par.cosmic_id_ = (good_cosmic  && cosmic_id_) ? cosmic_id_->EvaluateMVA("CosmicID") : -999.f;
        watch_->StopTime("MVAs");
      }
      // Reset the main ID with the new MVA scores
      SetTrackIDs(&trk_par);
    }

    // Standard Run 1A selection set
    const auto ID = Run1ATrackID(&trk_par);
    trk_par.SetID(ID, 2);
  }

  //------------------------------------------------------------------------------------
  // Initialize the tree structure with selected object info
  void ConvAna::InitTreeData() {
    tree_.Reset();

    if(track_) {
      tree_.trk_p = track_->PFront();
      tree_.trk_t0 = track_->TFront();
      tree_.trk_d0 = track_->D0Front();
      tree_.trk_tandip = track_->TanDipFront();
      tree_.trk_cos = track_->CosThetaFront();
      tree_.trk_fitcon = track_->FitCon();
      tree_.trk_logfitcon = (track_->FitCon() > 0.) ? log10(track_->FitCon()) : -100.f;
      tree_.trk_rmax = track_->RMaxFront();
      tree_.trk_cluster = track_->ECluster();
      tree_.trk_ep = track_->EPFront();
      tree_.trk_dt = track_->Dt();
      tree_.trk_active_ratio = track_->NActive() * 1.f / track_->NHits();
      tree_.trk_null_ratio = track_->NNull() * 1.f / track_->NHits();
      tree_.trk_tzslope = track_->TZSlope();
      tree_.trk_tzslope_sig = track_->TZSlopeSig();
      tree_.trk_tzslope_ratio = track_->TZSlopeRatio();
      tree_.trk_pexit_diff = track_->PFront() - track_->PBack();
      tree_.trk_qual = track_->TrkQual();
      tree_.trk_pid = track_->PID();
      tree_.trk_trkonlypid = track_->TrkPID();
      tree_.trk_cosmicid = track_->CosmicID();
      tree_.trk_charge = track_->Charge();
      tree_.trk_mc_dp = track_->MCDeltaPFront();
      tree_.trk_mc_pdg = track_->MCPDG();

      // For TrkQual
      tree_.trkqual_nactive = track_->NActive();
      tree_.trkqual_activehitsfraction = tree_.trk_active_ratio;
      tree_.trkqual_nullhitsfraction = tree_.trk_null_ratio;
      tree_.trkqual_activematsitesfraction = track_->NMatActive() * 1.f / track_->NActive();
      tree_.trkqual_fitcons = tree_.trk_fitcon;
      tree_.trkqual_momerr = track_->MomErrFront();
      tree_.trkqual_t0err = track_->TErrFront();
    }

    // if(crv_cluster_) {
    //   tree_.crv_z = fTrkPar.fCRVStubPar->fZ;
    //   tree_.crv_deltat = fTrkPar.fCRVStubPar->fCorrTime - fTrack->fT0;
    //   tree_.crv_npulses = fTrkPar.fCRVStubPar->fCluster->NPulses();
    //   tree_.crv_npe = fTrkPar.fCRVStubPar->fCluster->NPe();
    //   tree_.crv_npepp = fTrkPar.fCRVStubPar->fNPePP;
    // } else {
    //   tree_.crv_z = 0.f;
    //   tree_.crv_deltat = 0.f;
    //   tree_.crv_npulses = 0.f;
    //   tree_.crv_npe = 0.f;
    //   tree_.crv_npepp = 0.f;
    // }

    tree_.weight = evt_.weight_;

    // // FIXME: For now just doing 50% splitting by ID
    // const int event = GetEvent()->fEventNumber;
    // tree_.train = (event % 2 == 0) ? 1.f : -1.f;

  }

  //------------------------------------------------------------------------------------
  // Track selection
  CutID ConvAna::Run1ATrackID(Track_t* track) {
    if(!track || !track->track_) return 0;
    CutID ID;
    const float pmin = (track->Charge() < 0) ? 100.f :  87.f;
    const float pmax = (track->Charge() < 0) ? 110.f : 110.f;
    if(track->PFront() <= pmin || track->PFront() >= pmax)        ID.SetBit(kP);        // Loose momentum window
    if(track->OPAInter() != 0)                                    ID.SetBit(kOPA);      // Cosmic rejection
    if(track->TSDAInter() != 0)                                   ID.SetBit(kTSDA);     // Cosmic rejection
    if(std::abs(track->FitPDG()) != 11 || track->PZFront() < 0.f) ID.SetBit(kFitHyp);   // Downstream electron fit
    if(track->TrkQual() <= 0.145)                                 ID.SetBit(kTrkQual);  // Track quality
    if(track->TErrMiddle() >= 0.81)                               ID.SetBit(kT0Err);    //
    if(track->NActive() < 17)                                     ID.SetBit(kNActive);  //
    if(!is_offspill_ && (track->TFront() <= 475. || track->TFront() >= 1650.)) ID.SetBit(kT0); // shape-based time
    if(!track->STBoundary())                                      ID.SetBit(kSTBoundary);// Consistent with stopping target
    if(track->NSTInter() <= 0)                                    ID.SetBit(kSTInter);  // Consistent with stopping target
    if(track->TanDipFront() <= 0.56)                              ID.SetBit(kTDip);     // Tan(dip) = pz / pt here
    if(track->TanDipFront() >= 0.8787)                            ID.SetBit(kTDip);     // Tan(dip) = pz / pt here
    if(track->D0Front() <= -60. || track->D0Front() >= 94.)       ID.SetBit(kD0);       // Cosmic rejection
    if(!is_offspill_ && (track->TFront() <= 475. || track->TFront() >= 1650.)) ID.SetBit(kT0Loose); // shape-based time
    if(track->ECluster() <= 0.)                                   ID.SetBit(kClusterE); // Require a cluster
    else if(track->PID() <= 0.574)                                ID.SetBit(kPID);      // PID requirement

    // CRV rejection
    bool fail_crv = false;
    // Look for an assoicated CRV cluster
    for(int icrv = 0; icrv < evt_.ncrv_clusters_; ++icrv) {
      CRVCluster_t* stub = &crv_clusters_[icrv];
      const float deltat_crv    = track->TFront() - stub->Time();
      if(deltat_crv > 0.f && deltat_crv < 150.f) {
        fail_crv = true;
        break;
      }
    }
    if(fail_crv)                                                  ID.SetBit(kCRV);

    return ID;
  }

  //------------------------------------------------------------------------------------
  // Register the ID bits for the N-1 efficiency tables (names match the cut-flow steps)
  void ConvAna::InitNMinusOne() {
    for(auto* nm1 : {&nm1_em_, &nm1_ep_}) {
      nm1->AddCut(kUpstream  , "upstream_veto");
      nm1->AddCut(kMultiTrk  , "multi_track");
      nm1->AddCut(kFitHyp    , "fit_hypothesis");
      nm1->AddCut(kTZSlope   , "tz_slope");
      nm1->AddCut(kPID       , "good_pid");
      nm1->AddCut(kTrkPID    , "good_trkpid");
      nm1->AddCut(kClusterE  , "good_cluster");
      nm1->AddCut(kTrkQual   , "good_trkqual");
      nm1->AddCut(kFitCon    , "fitcon");
      nm1->AddCut(kNActive   , "active_hits");
      nm1->AddCut(kT0Err     , "t0_err");
      nm1->AddCut(kSTBoundary, "st_boundary");
      nm1->AddCut(kSTInter   , "st_inter");
      nm1->AddCut(kOPA       , "no_opa");
      nm1->AddCut(kTSDA      , "no_tsda");
      nm1->AddCut(kCRV       , "no_crv_veto");
      nm1->AddCut(kTDip      , "pz_over_pt");
      nm1->AddCut(kCosTheta  , "cos_theta");
      nm1->AddCut(kRMax      , "rmax");
      nm1->AddCut(kD0        , "d0");
      nm1->AddCut(kCosmicID  , "cosmic_id");
      nm1->AddCut(kTrigger   , "trigger");
      nm1->AddCut(kP         , "loose_mom_region");
      // kT0Loose (control-region flag) is not registered: kT0 is tighter, so with both registered
      // removing kT0 alone would still fail kT0Loose and the time-cut N-1 row would be empty
      nm1->AddCut(kT0        , "final_time_region");
    }
    nm1_run1a_.AddCut(kTrigger   , "trigger");
    nm1_run1a_.AddCut(kUpstream  , "upstream_reflection");
    nm1_run1a_.AddCut(kMultiTrk  , "multi_trk");
    nm1_run1a_.AddCut(kClusterE  , "cluster_energy");
    nm1_run1a_.AddCut(kPID       , "PID");
    nm1_run1a_.AddCut(kTDip      , "tan_dip");
    nm1_run1a_.AddCut(kD0        , "d0");
    nm1_run1a_.AddCut(kSTBoundary, "st_boundary");
    nm1_run1a_.AddCut(kSTInter   , "st_inter");
    nm1_run1a_.AddCut(kOPA       , "opa_inter");
    nm1_run1a_.AddCut(kTSDA      , "tsda_inter");
    nm1_run1a_.AddCut(kTrkQual   , "trkqual");
    nm1_run1a_.AddCut(kNActive   , "nactive");
    nm1_run1a_.AddCut(kT0Err     , "t0_err");
    nm1_run1a_.AddCut(kCRV       , "crv_veto");
    nm1_run1a_.AddCut(kT0Tight   , "t_540"); // t_475 (kT0) is part of the preselection
  }

  //------------------------------------------------------------------------------------
  // Copy of a track ID for the N-1 tables, with the event-level trigger bit added
  CutID ConvAna::NMinusOneID(const CutID& ID) {
    CutID nm1_id = ID;
    if(!trigger_.FiredAPR(base_trigger_) && !trigger_.FiredCPR(base_trigger_)) nm1_id.SetBit(kTrigger);
    return nm1_id;
  }

  //------------------------------------------------------------------------------------
  // Evaluate a cut-flow
  bool ConvAna::SetCutFlow(const CutID& ID, CutFlow& cut_flow, bool eminus, NMinusOne* nm1) {
    if(!track_) return false;
    // N-1 tracking: candidates passing the non-ID requirements of this selection
    // The trigger and t_540 are N-1 cuts, set on a copy of the ID so the stored ID is unchanged
    const CutID nm1_id = NMinusOneID(ID);
    if(nm1 && track_->IsGood() && track_->PFront() > 0.f && std::abs(track_->FitPDG()) == 11
       && track_->PZFront() > 0.f && !(track_->Charge() > 0)
       && !(track_->PFront() <= 100.f || track_->PFront() >= 110.f)
       && !nm1_id.CheckBit(kT0)) { // t_475 window (475 - 1650 ns; no upper edge off-spill)
      CutID run1a_id = nm1_id;
      if(!is_offspill_ && track_->TFront() <= 540.f) run1a_id.SetBit(kT0Tight);
      nm1->Fill(run1a_id);
    }
    cut_flow.Increment("a_track");
    if(!track_->IsGood()) return false;
    cut_flow.Increment("a_converged_track");
    if(track_->PFront() <= 0.) return false;
    cut_flow.Increment("has_front_seg");
    if(std::abs(track_->FitPDG()) != 11) return false;
    cut_flow.Increment("is_electron");
    if(track_->PZFront() <= 0.f) return false;
    cut_flow.Increment("is_downstream");
    if(track_->Charge() > 0) return false;
    cut_flow.Increment("charge");
    if(!trigger_.FiredAPR(base_trigger_) && !trigger_.FiredCPR(base_trigger_)) return false;
    cut_flow.Increment("trigger");
    if(ID.CheckBit(kUpstream)) return false;
    cut_flow.Increment("upstream_reflection");
    if(ID.CheckBit(kMultiTrk)) return false;
    cut_flow.Increment("multi_trk");
    if(ID.CheckBit(kClusterE)) return false;
    cut_flow.Increment("cluster_energy");
    if(ID.CheckBit(kPID)) return false;
    cut_flow.Increment("PID");
    if(ID.CheckBit(kTDip)) return false;
    cut_flow.Increment("tan_dip");
    if(ID.CheckBit(kD0)) return false;
    cut_flow.Increment("d0");
    if(ID.CheckBit(kSTBoundary)) return false;
    cut_flow.Increment("st_boundary");
    if(ID.CheckBit(kSTInter)) return false;
    cut_flow.Increment("st_inter");
    if(ID.CheckBit(kOPA)) return false;
    cut_flow.Increment("opa_inter");
    if(ID.CheckBit(kTSDA)) return false;
    cut_flow.Increment("tsda_inter");
    if(ID.CheckBit(kTrkQual)) return false;
    cut_flow.Increment("trkqual");
    if(ID.CheckBit(kNActive)) return false;
    cut_flow.Increment("nactive");
    if(ID.CheckBit(kT0Err)) return false;
    cut_flow.Increment("t0_err");
    if(ID.CheckBit(kCRV)) return false;
    cut_flow.Increment("crv_veto");
    if(track_->PFront() <= 100.f || track_->PFront() >= 110.f) return false;
    cut_flow.Increment("momentum");
    if(ID.CheckBit(kT0)) return false;
    cut_flow.Increment("t_475");
    if(is_offspill_ || track_->TFront() > 540.f) {
      cut_flow.Increment("t_540");
      if(is_offspill_ || track_->TFront() > 640.f) {
        cut_flow.Increment("t_640");
        if(track_->PFront() > 103.34f && track_->PFront() < 104.74f) {
          cut_flow.Increment("sr_momentum");
        }
      }
    }
    if(ID != 0) {
      std::cout << "[ConvAna::" << __func__ << "] "
                << evt_.run_ << ":" << evt_.subrun_ << ":" << evt_.event_
                << " Event passes cuts but fails ID = "
                << std::hex << ID.ID() << std::dec
                << std::endl;
    }

    return true;
  }

  //------------------------------------------------------------------------------------
  // Evaluate the standard selection cut-flow
  bool ConvAna::StandardCutFlow(const bool eminus) {
    if(!track_) return false;

    const auto ID = track_->ID((eminus) ? 0 : 1);
    auto& cut_flow = (eminus) ? cut_flow_em_ : cut_flow_ep_;
    const int event_id = (
                          2*(!trigger_.FiredAPR(base_trigger_) && !trigger_.FiredCPR(base_trigger_))
                          );

    // N-1 tracking: candidates passing the non-ID requirements of this selection
    if(!ID.CheckBit(kMC) && track_->PFront() > 0.f && std::abs(track_->FitPDG()) == 11
       && !(eminus && track_->Charge() > 0) && !(!eminus && track_->Charge() < 0)
       && track_->PZFront() > 0.f && (event_id & 1) == 0) { // no final (tight) momentum window; kP is the loose one
      (eminus ? nm1_em_ : nm1_ep_).Fill(NMinusOneID(ID)); // copy with the trigger bit, off-spill time window
    }

    if((ID.CheckBit(kMC))) return false;
    cut_flow.Increment("mc_cut");
    if(track_->PFront() <= 0.f) return false;
    cut_flow.Increment("has_front_seg");

    if(std::abs(track_->FitPDG()) != 11) return false;
    cut_flow.Increment("is_reco_electron");
    // printf("[ConvAna::%s] PDG = %i Charge = %i pz = %.2f\n",
    //        __func__, track_->FitPDG(), track_->Charge(), track_->PZFront());
    if(eminus && (track_->Charge() > 0))   return false;
    if(!eminus && (track_->Charge() < 0))   return false;
    cut_flow.Increment("charge_cut");

    // Downstream electron sets
    if(track_->PZFront() <= 0.f) return false;
    cut_flow.Increment("has_downstream");

    if((ID.CheckBit(kUpstream))) return false;
    cut_flow.Increment("upstream_veto");
    if((ID.CheckBit(kMultiTrk))) return false;
    cut_flow.Increment("multi_track");
    if((ID.CheckBit(kFitHyp))) return false;
    cut_flow.Increment("fit_hypothesis");
    if((ID.CheckBit(kTZSlope))) return false;
    cut_flow.Increment("tz_slope");
    if((ID.CheckBit(kPID))) return false;
    cut_flow.Increment("good_pid");
    if((ID.CheckBit(kTrkPID))) return false;
    cut_flow.Increment("good_trkpid");
    if((ID.CheckBit(kClusterE))) return false;
    cut_flow.Increment("good_cluster");
    if((ID.CheckBit(kTrkQual))) return false;
    cut_flow.Increment("good_trkqual");
    if((ID.CheckBit(kFitCon))) return false;
    cut_flow.Increment("fitcon");
    if((ID.CheckBit(kNActive))) return false;
    cut_flow.Increment("active_hits");
    if((ID.CheckBit(kT0Err))) return false;
    cut_flow.Increment("t0_err");
    if((ID.CheckBit(kSTBoundary))) return false;
    cut_flow.Increment("st_boundary");
    if((ID.CheckBit(kSTInter))) return false;
    cut_flow.Increment("st_inter");
    if((ID.CheckBit(kOPA))) return false;
    cut_flow.Increment("no_opa");
    if((ID.CheckBit(kTSDA))) return false;
    cut_flow.Increment("no_tsda");
    if((ID.CheckBit(kCRV))) return false;
    cut_flow.Increment("no_crv_quality");
    cut_flow.Increment("no_crv_timewindow");
    cut_flow.Increment("no_crv_veto");
    if((ID.CheckBit(kTDip))) return false;
    cut_flow.Increment("pz_over_pt");
    if((ID.CheckBit(kCosTheta))) return false;
    cut_flow.Increment("cos_theta");
    if((ID.CheckBit(kRMax))) return false;
    cut_flow.Increment("rmax");
    if((ID.CheckBit(kD0))) return false;
    cut_flow.Increment("d0");
    if((ID.CheckBit(kCosmicID)) != 0) return false;
    cut_flow.Increment("cosmic_id");
    if((event_id & (2)) != 0) return false;
    cut_flow.Increment("trigger");
    if((ID.CheckBit(kP))) return false;
    cut_flow.Increment("loose_mom_region");
    if(eminus && (track_->PFront() < 103.5 || track_->PFront() > 105.)) return false;
    if(!eminus && (track_->PFront() < 90. || track_->PFront() > 92.5)) return false;
    cut_flow.Increment("final_mom_region");
    if((ID.CheckBit(kT0Loose))) return false;
    cut_flow.Increment("loose_time_region");
    if((ID.CheckBit(kT0))) return false;
    cut_flow.Increment("final_time_region");
    if((event_id & 1) != 0) return false;
    cut_flow.Increment("de_track_count");

    if(!ID.Passes() || event_id != 0) {
      std::cout << "[ConvAna::" << __func__ << "] "
                << evt_.run_ << ":" << evt_.subrun_ << ":" << evt_.event_
                << " Event passes cuts but fails ID = "
                << std::hex << ID.ID() << std::dec
                << " or event_id = " << event_id
                << std::endl;
    }
    return true;
  }

  //------------------------------------------------------------------------------------
  // Main event-by-event processing
  //------------------------------------------------------------------------------------
  // Apply per-event sample weights
  void ConvAna::SetEventWeight() {
    ApplyRPCWeight(); // pion survival probability for RPC samples
    for(int isimp = 0; isimp < evt_.nsimps_; ++isimp) {
      auto& simp = simps_[isimp];
      // Antiproton reweighting
      if(simp.pdg_ == -2212 && simp.start_code_ == mu2e::ProcessCode::mu2eAntiproton) { // antiproton sim
        const float x = simp.pos_start_.x(); // tracker system
        const float y = simp.pos_start_.y();
        const float z = simp.pos_start_.z() + 8540. + 3270./2.; // move to Mu2e z
        const float t = simp.pos_start_.t();
        const float r = std::sqrt(std::pow(x,2) + y*y);
        const float w = PBarWeight(z,t,r);;
        evt_.weight_ *= w;
        if(verbose_ > 1) printf("[ConvAna::%s] Event %5i:%6i:%8i : Antiproton: (x,y,z,t) = (%.1f, %.1f, %.1f, %.1f) --> weight = %.3g\n",
                                __func__, evt_.run_, evt_.subrun_, evt_.event_,
                                x,y,z,t,w
                                );
      }
      // Flat RMC photon reweighting
      if(simp.start_code_ == mu2e::ProcessCode::mu2eFlatPhoton) {
        const float gen_energy = simp.mom_start_.r();
        if(gen_energy > 50.f) { // ignore pileup flat photons
          constexpr    double k_0        = 101.866;
          constexpr    double k_1        = 95.449;
          constexpr    double br_0n      = 0.099; // defined for E_photon > 57 MeV
          constexpr    double br_1n      = 0.901;
          constexpr    double ref_energy = 57.;
          const static double frac_ref_0 = PlestidIntegral(ref_energy, k_0, k_0, 0); // fraction above 57 MeV
          const static double frac_ref_1 = PlestidIntegral(ref_energy, k_1, k_1, 1);
          // Normalize the spectra from 57 - kmax, then use branching fraction weights
          const        double w_0        = PlestidSpectrum(gen_energy, k_0, 0) / frac_ref_0;
          const        double w_1        = PlestidSpectrum(gen_energy, k_1, 1) / frac_ref_1;
          const        double weight     = br_0n*w_0 + br_1n*w_1;
          evt_.weight_ *= weight;
          if(verbose_ > 1) printf("[ConvAna::%s] Event %5i:%6i:%8i : Flat RMC: E = %.1f, w_0 = %.2g, w_1 = %.2g --> weight = %.3g\n",
                                  __func__, evt_.run_, evt_.subrun_, evt_.event_,
                                  gen_energy, w_0, w_1, weight
                                  );

        }
      }
    }
  }

  //------------------------------------------------------------------------------------
  // Main event-by-event processing
  bool ConvAna::ProcessEvent() {
    ValidateTracks();

    SetEventWeight();

    // const float nominal_weight = evt_.weight_;

    FillEventHist(evt_hists_[0]); //all events with well defined inputs

    if(verbose_ > 3) printf("[ConvAna::%s] Event %5i:%6i:%8i\n",
                            __func__, evt_.run_, evt_.subrun_, evt_.event_);

    // Identify the input sample, useful for some cases
    const bool is_dio     = dataset_ == kDIO || dataset_ == kFlatMinus;
    const bool is_mds     = dataset_ == kEnsemble;
    const bool is_cosmics = dataset_ == kCosmic;

    // all events
    cut_flow_em_.ResetEvent();
    cut_flow_em_.Increment("All");
    cut_flow_ep_.ResetEvent();
    cut_flow_ep_.Increment("All");
    run1a_cut_flow_.ResetEvent();
    run1a_cut_flow_.Increment("All");
    dev_cut_flow_.ResetEvent();
    dev_cut_flow_.Increment("All");
    nm1_em_.ResetEvent();
    nm1_ep_.ResetEvent();
    nm1_run1a_.ResetEvent();

    // Event-level requirements
    const bool triggered = trigger_.FiredAPR(base_trigger_) || trigger_.FiredCPR(base_trigger_);
    const int event_id = (
                          // 1*(evt_.nde_tracks_ != 1) +
                          2*(!triggered)
                          );

    // Loop through the track collection
    for(int itrk = 0; itrk < evt_.ntracks_; ++itrk) {
      track_ = &tracks_[itrk];
      cut_flow_ep_.Increment("a_track");
      cut_flow_ep_.Increment("a_track");
      run1a_cut_flow_.Increment("a_track");
      dev_cut_flow_.Increment("a_track");
      if(!track_->IsGood()) continue; // if not a properly fit track, skip it
      if(require_primary_ && !track_->IsPrimaryAssociated()) { // e.g. a pileup track in a primary sample
        ++n_nonprimary_tracks_;
        continue;
      }
      dev_cut_flow_.Increment("a_converged_track");
      run1a_cut_flow_.Increment("a_converged_track");
      if(track_->PFront() <= 0.) continue;
      dev_cut_flow_.Increment("has_front_seg");
      run1a_cut_flow_.Increment("has_front_seg");
      StandardCutFlow(true);
      StandardCutFlow(false);
      if(std::abs(track_->FitPDG()) != 11) continue; // skip muon fits for now due to rooutil bug
      dev_cut_flow_.Increment("is_electron");
      run1a_cut_flow_.Increment("is_electron");

      // Downstream electron sets
      if(std::abs(track_->FitPDG()) == 11 && track_->PZFront() > 0.f) {
        dev_cut_flow_.Increment("is_downstream");
        run1a_cut_flow_.Increment("is_downstream");
        // All high momentum electron tracks
        if(track_->PFront() > 95.f && track_->Charge() < 0) FillAllHistograms(4);

        // Standard IDs
        const auto ID_n    = track_->ID(0);
        const auto ID_p    = track_->ID(1);
        auto       Run1AID = track_->ID(2);

        // Cosmic multiplicity/reflection vetos
        bool multi_trk(true), upstream_veto(true);
        for(int i = 0; i < evt_.ntracks_; ++i) {
          if(i == itrk) continue; // skip this track
          const auto alt_trk = &tracks_[i];
          if(!alt_trk->IsGood()) continue; // if not a properly fit track, skip it

          // Check for an upstream partner track
          if(alt_trk->PZFront() < 0.f) {
            const float dt = track_->TFront() - alt_trk->TFront();
            upstream_veto &= dt < 40.f || dt > 110.f; // veto events that are reflection candidates
          }

          // Check for other tracks in-time with this track (skipping alternate fits of the same track)
          bool alt_ele = std::abs(alt_trk->FitPDG()) == 11 && alt_trk->PZFront() > 0.f;  // downstream electron/positron track
          bool other_hel = false && (track_->Charge()*track_->PZFront())*(alt_trk->Charge()*alt_trk->PZFront()) < 0; // opposite helicity track
          if(alt_ele || other_hel) {
            const float dt = track_->TFront() - alt_trk->TFront();
            multi_trk &= std::fabs(dt) > 150.; // veto events with tracks coincident with the main track
          }
        }

        if(!multi_trk)     Run1AID.SetBit(kMultiTrk);
        if(!upstream_veto) Run1AID.SetBit(kUpstream);
        SetCutFlow(Run1AID, run1a_cut_flow_, true, &nm1_run1a_);

        // Selection sets and regions defined in a JSON config
        if(use_selection_config_) FillConfiguredSets();

        // Offset to control regions
        int neg_set_offset(0), pos_set_offset(0);
        if(ID_n.CheckBit(kCRV)) neg_set_offset += kCRVVetoOffset;
        if(ID_n.CheckBit(kT0))  neg_set_offset += kTimeCutOffset;
        if(ID_p.CheckBit(kCRV)) pos_set_offset += kCRVVetoOffset;
        if(ID_p.CheckBit(kT0))  pos_set_offset += kTimeCutOffset;
        const int id_n_no_crv      = ID_n.ID(~(1 << kCRV)); // ID without the CRV coincidence cluster considered
        const int id_p_no_crv      = ID_p.ID(~(1 << kCRV));
        const int id_n_no_time     = ID_n.ID(~(1 << kT0)); // ID with a looser timing cut
        const int id_p_no_time     = ID_p.ID(~(1 << kT0));
        const int id_n_no_crv_time = id_n_no_crv & id_n_no_time;
        const int id_p_no_crv_time = id_p_no_crv & id_p_no_time;

        // Accounting for the different charge selections
        if(track_->Charge() > 0) neg_set_offset += kChargeOffset;
        if(track_->Charge() < 0) pos_set_offset += kChargeOffset;

        if(event_id == 0 && upstream_veto && multi_trk && id_n_no_crv_time == 0) {
          FillTrackHist(trk_hists_[10 + neg_set_offset], track_);
          // Negative charge selection base
          if(track_->PFront() > 100.f && track_->PFront() < 110.f) {
            FillAllHistograms(20 + neg_set_offset);
            if(track_->PFront() > 103.6f && track_->PFront() < 104.9f) {
              FillAllHistograms(21 + neg_set_offset);
            }
            // alternate ID set on top of standard ID (~75% signal eff)
            const bool alt_id = (track_->CosThetaFront() > 0.5 && track_->CosThetaFront() < 0.646805 &&
                                 (is_offspill_ || track_->TFront() > 594.049) &&
                                 track_->RMaxFront() > 482.031 &&
                                 track_->EPFront() < 0.960571 &&
                                 track_->AltPID() > 0.140625);
            if(alt_id) FillAllHistograms(24 + neg_set_offset);
            else       FillAllHistograms(25 + neg_set_offset);
          }
        }

        // Standard selection set
        // Offset to control regions
        int run1a_set_offset(0);
        if(Run1AID.CheckBit(kCRV)) run1a_set_offset += kCRVVetoOffset;
        if(Run1AID.CheckBit(kT0))  run1a_set_offset += kTimeCutOffset;
        if(track_->Charge() > 0)   run1a_set_offset += kChargeOffset;
        const int run1a_id_no_crv = Run1AID.ID(~(1 << kCRV)); // ID without the CRV coincidence cluster considered
        const int run1a_id_no_time = Run1AID.ID(~(1 << kT0)); // ID with a looser timing cut
        const int run1a_id_no_crv_time = run1a_id_no_crv & run1a_id_no_time;

        if(event_id == 0 && run1a_id_no_crv_time == 0) {
          if(is_offspill_ || track_->TFront() > 640.) { // nominal timing window for 1D fit
            if(evt_.nde_tracks_ == 1) FillAllHistograms(60 + run1a_set_offset);
            if(upstream_veto && multi_trk) {
              FillAllHistograms(62 + run1a_set_offset);

              // No timing window applied --> 2D fit selection
              FillTrackHist(trk_hists_[65 + run1a_set_offset], track_);
              if(track_->PFront() > 103.34 && track_->PFront() < 104.74
                 && (is_offspill_ || (track_->TFront() > 640. && track_->TFront() < 1650.))) { // FIXME: Timing selection not given for cut-and-count
                FillAllHistograms(66 + run1a_set_offset);
              }
            }
          }
        }

        // no cosmic ID optimized selection
        const bool no_csm_opt_id = (triggered
                                    && track_->Charge() < 0
                                    && track_->PFront() > 100. && track_->PFront() < 110.
                                    && track_->STBoundary()
                                    && track_->AltPID() > 0.5f && track_->ECluster() > 0.
                                    && upstream_veto
                                    && multi_trk
                                    && track_->CosThetaFront() > 0.525 && track_->CosThetaFront() < 0.649 // start optimized cuts
                                    && track_->RMaxFront() > 482. && track_->RMaxFront() < 642.6
                                    && (is_offspill_ || (track_->TFront() > 540. && track_->TFront() < 1650.))
                                    && track_->AltTrkQual() > 0.235352
                                    && track_->TrkPID() > 0.078125);
        if(no_csm_opt_id) {
          int cut_opt_offset = 0;
          if(ID_n.CheckBit(kCRV)) cut_opt_offset += kCRVVetoOffset;
          FillAllHistograms(73 + cut_opt_offset);
        }

        // Version for other EventNtuple users
        const bool evt_opt_id = (triggered
                                 && track_->Charge() < 0
                                 && track_->PFront() > 100. && track_->PFront() < 110.
                                 && track_->STBoundary()
                                 && track_->PID() > 0.5f && track_->ECluster() > 0.
                                 && upstream_veto
                                 && multi_trk
                                 && track_->CosThetaFront() > 0.525 && track_->CosThetaFront() < 0.649 // start optimized cuts
                                 && track_->RMaxFront() > 482. && track_->RMaxFront() < 642.6
                                 && (is_offspill_ || (track_->TFront() > 540. && track_->TFront() < 1650.))
                                 && track_->TrkQual() > 0.2);
        if(evt_opt_id) {
          int cut_opt_offset = 0;
          if(ID_n.CheckBit(kCRV)) cut_opt_offset += kCRVVetoOffset;
          FillAllHistograms(74 + cut_opt_offset);
        }

        // For optimization studies
        if(track_->PFront() > 100.f && track_->Charge() < 0) FillAllHistograms(81);

        // Version provided by Natalie from detailed selection optimization
        bool prv_opt_id = true;
        bool charge_cut = track_->Charge() < 0;
        if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("charge");
        prv_opt_id &= (triggered); if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("trigger");
        prv_opt_id &= upstream_veto; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("upstream_reflection");
        prv_opt_id &= multi_trk; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("multi_trk");
        prv_opt_id &= track_->PID() > 0.54f && track_->ECluster() > 0.; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("PID");
        prv_opt_id &= track_->TanDipFront() > 0.575f && track_->TanDipFront() < 0.85f; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("tan_dip");
        prv_opt_id &= track_->STBoundary() > 0; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("st_boundary");
        prv_opt_id &= track_->NSTInter() > 0; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("st_inter");
        prv_opt_id &= track_->OPAInter() == 0; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("opa_inter");
        prv_opt_id &= track_->TSDAInter() == 0; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("tsda_inter");
        prv_opt_id &= track_->TrkQual() > 0.155f; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("trkqual");
        prv_opt_id &= track_->NActive() >= 20; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("nactive");
        prv_opt_id &= track_->TErrMiddle() < 0.85f; if(prv_opt_id && charge_cut) dev_cut_flow_.Increment("t0_err");

        // For the cut-flow, don't apply momentum, time, charge, or CRV cuts yet
        if(prv_opt_id && !Run1AID.CheckBit(kCRV) && charge_cut) {
          dev_cut_flow_.Increment("crv_veto");
          if(track_->PFront() > 100.f && track_->PFront() < 110.f) {
            dev_cut_flow_.Increment("momentum");
            if(is_offspill_ || (track_->TFront() > 475.f && track_->TFront() < 1650.f)) {
              dev_cut_flow_.Increment("t_475");
              if(prv_opt_id && (is_offspill_ || track_->TFront() > 540.f)) {
                dev_cut_flow_.Increment("t_540");
                if(prv_opt_id && (is_offspill_ || track_->TFront() > 640.f)) {
                  dev_cut_flow_.Increment("t_640");
                  if(track_->PFront() > 103.34f && track_->PFront() < 104.74f) {
                    dev_cut_flow_.Increment("sr_momentum");
                    if(verbose_ > 1) printf("CE: %4i %6i %6i : p = %f t = %f\n",
                                            evt_.run_, evt_.subrun_, evt_.event_,
                                            track_->PFront(), track_->TFront());
                  }
                }
              }
            }
          }
        }

        const double pmin = (is_dio || is_mds) ? 97. : 90.;
        const double pmax = 110.;
        if(prv_opt_id && track_->PFront() > pmin && track_->PFront() < pmax) {
          int cut_opt_offset = 0;
          if(Run1AID.CheckBit(kCRV)) cut_opt_offset += kCRVVetoOffset;
          if(!charge_cut) cut_opt_offset += kChargeOffset;
          int offset_1d = cut_opt_offset; // for 1D selections with a timing cut
          if(!is_offspill_ && track_->TFront() <= 540.f) offset_1d += kTimeCutOffset;

          // nominal 1D selection
          FillAllHistograms(75 + offset_1d);
          // Test splitting on N(ST foil intersections)
          if(track_->NSTInter() > 3) FillAllHistograms(77 + offset_1d);
          else                       FillAllHistograms(78 + offset_1d);

          // Print cosmics that pass all cuts
          if(offset_1d == 0 && is_cosmics) {
            printf("[ConvAna::%s] Event %5i:%6i:%8i passes Run 1A selection\n",
                   __func__, evt_.run_, evt_.subrun_, evt_.event_);
            track_->Print("banner");
            for(int i = 0; i < evt_.ntracks_; ++i) {
              if(i == itrk) continue; // skip this track
              tracks_[i].Print();
            }
            printf("CRV clusters:\n");
            for(int istub = 0; istub < evt_.ncrv_clusters_; ++istub) {
              const auto& stub = crv_clusters_[istub];
              stub.Print((istub == 0) ? "banner" : "");
            }
            printf("Calo clusters:\n");
            for(int icls = 0; icls < evt_.ncalo_clusters_; ++icls) {
              const auto& cls = calo_clusters_[icls];
              cls.Print((icls == 0) ? "banner" : "");
            }
          }

          // nominal 2D selection
          if(is_offspill_ || track_->TFront() > 475.f) FillAllHistograms(80 + cut_opt_offset);
        }

        bool base_test_id = true; // As of 2026-10-08 from Natalie
        // base_test_id &= track_->Charge() < 0;
        base_test_id &= triggered;
        base_test_id &= upstream_veto;
        base_test_id &= multi_trk;
        base_test_id &= track_->STBoundary();
        base_test_id &= track_->NSTInter() > 0;
        base_test_id &= track_->OPAInter() == 0;
        base_test_id &= track_->TSDAInter() == 0;
        if(base_test_id) { // base for all test selections
          // trkquality > 0.145 ; trkpid_score > 0.574 ; t0err < 0.81 ; lh_tandip in (0.56,0.8787) ; nactive >= 17 ; lh_d0 in (-60,94) ; NOPA == 0 ; NST > 0 ; TSDA == 0 ; st_boundary > 0
          {
            bool test_id = true;
            test_id &= track_->TrkQual() > 0.145;
            test_id &= track_->PID() > 0.574 && track_->ECluster() > 0.;
            test_id &= track_->TErrMiddle() < 0.81;
            test_id &= track_->TanDipFront() > 0.56 && track_->TanDipFront() < 0.8787;
            test_id &= track_->D0Front() > -60.;
            test_id &= track_->D0Front() <  94.;
            test_id &= track_->NActive() >= 17;
            test_id &= track_->PFront() > pmin && track_->PFront() < pmax;
            test_id &= is_offspill_ || (track_->TFront() > 540. && track_->TFront() < 1650.);
            if(test_id) {
              int cut_opt_offset = 0;
              if(Run1AID.CheckBit(kCRV))                     cut_opt_offset += kCRVVetoOffset; // +1000
              if(!is_offspill_ && track_->TFront() <= 540.f) cut_opt_offset += kTimeCutOffset; // +2000
              if(track_->Charge() > 0)                       cut_opt_offset += kChargeOffset;  // +4000
              FillAllHistograms(79 + cut_opt_offset);
            }
          }

          { // Rank 1 from Natalie's test on 11-17-2026
            bool test_id = true;
            test_id &= track_->TrkQual() > 0.156263;
            test_id &= track_->PID() > 0.556937 && track_->ECluster() > 0.;
            test_id &= track_->TErrMiddle() < 0.794113;
            test_id &= track_->TanDipFront() > 0.622565 && track_->TanDipFront() < 0.894688;
            test_id &= track_->D0Front() > -51.77949;
            test_id &= track_->D0Front() <  94.06077;
            test_id &= track_->NActive() >= 17;
            test_id &= track_->PFront() > 100. && track_->PFront() < 110.;
            test_id &= is_offspill_ || (track_->TFront() > 540. && track_->TFront() < 1650.);
            if(test_id) {
              int cut_opt_offset = 0;
              if(Run1AID.CheckBit(kCRV))    cut_opt_offset += kCRVVetoOffset;
              if(!is_offspill_ && track_->TFront() <= 540.f) cut_opt_offset += kTimeCutOffset;
              if(track_->Charge() > 0)      cut_opt_offset += kChargeOffset;
              FillAllHistograms(82 + cut_opt_offset);
            }
          }
        }

        { // Optimization set c1 (12-14-2026)
          // (trig_apr_TrkDe_75m70p_D0200 || trig_cpr_TrkDe_75m70p_D0200) && trk_opa == 0 && trk_ntsda == 0 && trk_t0 > 500. && trk_cos > 0.50251234 && trk_cos < 0.67082778 && trk_t0 > 537.83273 && trk_t0 < 1626.2097 && trk_rmax > 400 && trk_rmax < 628.83881 && (trk_cluster <= 0. || (trk_ep > 0 && trk_ep < 1.2)) && trk_qual > 0.12703994 && (trk_cluster <= 0. || (trk_pid > 0.51202303)) && (trk_cluster > 0. || (trk_trkonlypid > 0.75822204)) && (trk_nst_down + trk_nst_up) > 0.5 && trk_d0 > -59.077881 && trk_d0 < 86.665375 && trk_t0err < 2 && trk_nactive > 14.5 && (trk_upstream_dt < -100 || trk_upstream_dt > 199.2435) && (trk_multitrk_dt < -198.69531 || trk_multitrk_dt > 198.58209)
          bool test_id = true;
          test_id &= triggered;
          test_id &= track_->STBoundary();
          test_id &= track_->NSTInter() > 0;
          test_id &= track_->OPAInter() == 0;
          test_id &= track_->TSDAInter() == 0;
          test_id &= is_offspill_ || track_->TFront() > 475.; // well defined region of data
          // test_id &= is_offspill_ || track_->TFront() > 540.; // This is applied in the control region line
          test_id &= is_offspill_ || track_->TFront() < 1625.;
          test_id &= track_->CosThetaFront() > 0.5 && track_->CosThetaFront() < 0.67;
          test_id &= track_->RMaxFront() > 400. && track_->RMaxFront() < 630.;
          test_id &= track_->ECluster() <= 0. || track_->EPFront() < 1.2;
          test_id &= track_->TrkQual() > 0.127;
          test_id &= track_->PID() > 0.512 || track_->ECluster() <= 0.;
          test_id &= track_->TrkPID() > 0.758 || track_->ECluster() > 0.;
          test_id &= track_->D0Front() > -59. && track_->D0Front() <  86.665;
          test_id &= track_->TErrMiddle() < 2.;
          test_id &= track_->NActive() >= 15;
          test_id &= (track_->min_upstream_dt_ < -100. || track_->min_upstream_dt_ > 200.);
          test_id &= (track_->min_multitrk_dt_ < -200. || track_->min_multitrk_dt_ > 200.);
          test_id &= track_->PFront() > 100. && track_->PFront() < 110.;
          if(test_id) {
            int cut_opt_offset = 0;
            if(Run1AID.CheckBit(kCRV))                     cut_opt_offset += kCRVVetoOffset;
            if(!is_offspill_ && track_->TFront() <= 540.f) cut_opt_offset += kTimeCutOffset;
            if(track_->Charge() > 0)                       cut_opt_offset += kChargeOffset;
            FillAllHistograms(83 + cut_opt_offset);
          }
        }

        // Selections for the alternate target studies: optimize_selection_fast.C on set 81 without the ST intersection
        // cuts (2026-11-01), the refined start with the best expected limit for each target. The CRV veto is the
        // Run 1A one (any cluster in 0 - 150 ns; the optimization used the closest cluster). The control regions are
        // fixed: t0 <= 500 ns fills the time control region, so the lower t0 edges apply above 500 ns
        {
          bool base_test_id = true;
          base_test_id &= triggered;
          base_test_id &= upstream_veto;
          base_test_id &= multi_trk;
          base_test_id &= track_->OPAInter() == 0;
          base_test_id &= track_->TSDAInter() == 0;
          base_test_id &= track_->ECluster() > 0.f;
          base_test_id &= track_->PFront() > 100.f && track_->PFront() < 110.f;

          // Use fixed control region definitions
          int cut_opt_offset = 0;
          if(Run1AID.CheckBit(kCRV))   cut_opt_offset += kCRVVetoOffset;
          if(!is_offspill_ && track_->TFront() <= 500.) cut_opt_offset += kTimeCutOffset;
          if(track_->Charge() > 0)     cut_opt_offset += kChargeOffset;

          // Nominal target (random3: eff 0.745, S/sqrt(B) 2.92, 1/limit 2.49 relative to set 81)
          if(base_test_id) {
            bool test_id = true;
            test_id &= track_->CosThetaFront() > 0.51988223 && track_->CosThetaFront() < 0.9;
            test_id &= is_offspill_ || track_->TFront() < 1586.7247;
            test_id &= is_offspill_ || track_->TFront() <= 500. || track_->TFront() > 531.83835; // t0 <= 500 ns: time control region
            test_id &= track_->RMaxFront() > 400. && track_->RMaxFront() < 638.35034;
            test_id &= track_->EPFront() > 0. && track_->EPFront() < 1.2;
            test_id &= track_->Dt() > -4. && track_->Dt() < 4.;
            test_id &= track_->TrkQual() > 0.14283796;
            test_id &= track_->PID() > 0.51987913;
            test_id &= track_->D0Front() > -76.180862 && track_->D0Front() < 91.515656;
            if(test_id) FillAllHistograms(85 + cut_opt_offset);
          }

          // st37plus6up6dn target (random0: eff 0.709, S/sqrt(B) 2.68, 1/limit 2.31)
          if(base_test_id) {
            bool test_id = true;
            test_id &= track_->CosThetaFront() > 0.48123671 && track_->CosThetaFront() < 0.9;
            test_id &= is_offspill_ || track_->TFront() < 1584.9767;
            test_id &= is_offspill_ || track_->TFront() <= 500. || track_->TFront() > 531.64117; // t0 <= 500 ns: time control region
            test_id &= track_->RMaxFront() > 400. && track_->RMaxFront() < 635.83456;
            test_id &= track_->Dt() > -4. && track_->Dt() < 4.;
            test_id &= track_->FitCon() > 1.7032742e-17;
            test_id &= track_->TrkQual() > 0.063158721;
            test_id &= track_->PID() > 0.49281611;
            test_id &= track_->D0Front() > -72.405319 && track_->D0Front() < 91.531616;
            if(test_id) FillAllHistograms(86 + cut_opt_offset);
          }

          // st49hole1to5 target (random1: eff 0.703, S/sqrt(B) 2.65, 1/limit 2.28)
          if(base_test_id) {
            bool test_id = true;
            test_id &= track_->CosThetaFront() > 0.50493616 && track_->CosThetaFront() < 0.9;
            test_id &= is_offspill_ || track_->TFront() < 1585.7396;
            test_id &= is_offspill_ || track_->TFront() <= 500. || track_->TFront() > 525.83432; // t0 <= 500 ns: time control region
            test_id &= track_->RMaxFront() > 400. && track_->RMaxFront() < 637.04733;
            test_id &= track_->Dt() > -4. && track_->Dt() < 4.;
            test_id &= track_->TrkQual() > 0.064945206;
            test_id &= track_->PID() > 0.47100802;
            test_id &= track_->D0Front() > -72.721451 && track_->D0Front() < 93.907013;
            if(test_id) FillAllHistograms(87 + cut_opt_offset);
          }

          // st49hole9to41 target (random1: eff 0.717, S/sqrt(B) 2.62, 1/limit 2.27)
          if(base_test_id) {
            bool test_id = true;
            test_id &= track_->CosThetaFront() > 0.51990423 && track_->CosThetaFront() < 0.9;
            test_id &= is_offspill_ || track_->TFront() < 1583.8349;
            test_id &= is_offspill_ || track_->TFront() <= 500. || track_->TFront() > 524.92834; // t0 <= 500 ns: time control region
            test_id &= track_->RMaxFront() > 400. && track_->RMaxFront() < 636.84894;
            test_id &= track_->EPFront() > 0. && track_->EPFront() < 0.90899929;
            test_id &= track_->Dt() > -4. && track_->Dt() < 4.;
            test_id &= track_->TrkQual() > 0.058784336;
            test_id &= track_->PID() > 0.49291524;
            test_id &= track_->D0Front() > -91.441452 && track_->D0Front() < 106.97356;
            if(test_id) FillAllHistograms(88 + cut_opt_offset);
          }

          // Common selection for all targets: the median of the four target selections above, rounded
          if(base_test_id) {
            bool test_id = true;
            test_id &= track_->CosThetaFront() > 0.51 && track_->CosThetaFront() < 0.9;
            test_id &= is_offspill_ || track_->TFront() < 1585.;
            test_id &= is_offspill_ || track_->TFront() <= 500. || track_->TFront() > 530.; // t0 <= 500 ns: time control region
            test_id &= track_->RMaxFront() > 400. && track_->RMaxFront() < 637.;
            test_id &= track_->EPFront() > 0. && track_->EPFront() < 1.2;
            test_id &= track_->Dt() > -4. && track_->Dt() < 4.;
            test_id &= track_->TrkQual() > 0.065;
            test_id &= track_->PID() > 0.49;
            test_id &= track_->D0Front() > -75. && track_->D0Front() < 93.;
            if(test_id) FillAllHistograms(89 + cut_opt_offset);
          }
        }

        //------------------------------------
        // Positron selections
        //------------------------------------

        // inclusive selection
        if(track_->PFront() > 75.f && track_->Charge() > 0) FillAllHistograms(5);

        // loose selection for optimization
        if(track_->Charge() > 0 && triggered &&
           track_->PFront() > 87.f && track_->PFront() < 97.f &&
           (is_offspill_ || (track_->TFront() > 475.f && track_->TFront() < 1650.f)) &&
           track_->STBoundary()) {
          FillAllHistograms(45);
        }

        if(id_p_no_crv_time == 0 && triggered) {
          if(track_->PFront() > 80.f && track_->PFront() < 100.f) {
            FillAllHistograms(40 + pos_set_offset);
            // narrow momentum window
            if(track_->PFront() > 90.f && track_->PFront() < 93.f) FillAllHistograms(41 + pos_set_offset);
          }
          FillAllHistograms(42 + pos_set_offset); // broad momentum window

          // splitting based on the calo cluster
          if(track_->ECluster() > 0.f) FillAllHistograms(46 + pos_set_offset);
          else                         FillAllHistograms(47 + pos_set_offset);
        }

        // Full window without the CRV, upstream, and multi-track vetoes, to study them
        const int id_p_no_veto = ID_p.ID(~((1 << kCRV) | (1 << kUpstream)));
        if(id_p_no_veto == 0 && triggered && track_->Charge() > 0 &&
           track_->PFront() > 80.f && track_->PFront() < 100.f) FillAllHistograms(43);

        // Cross-check the Stntuple-based cut-and-count analysis selection
        {
          bool crv_veto = false;
          for(int icrv = 0; icrv < evt_.ncrv_clusters_; ++icrv) {
            CRVCluster_t* stub = &crv_clusters_[icrv];
            const double dt = track_->TFront() - stub->Time();
            if(-25.f > dt && dt < 155.f) {
              crv_veto = true;
              break;
            }
          }
          bool test_id = track_->PFront() > 87.f && track_->PFront() < 97.f;
          test_id &= triggered;
          test_id &= is_offspill_ || track_->TFront() < 1650.f;
          test_id &= track_->D0Front() >= -80.f && track_->D0Front() <= 100.f;
          test_id &= track_->RMaxFront() >= 400.f && track_->RMaxFront() <= 620.f;
          test_id &= track_->TanDipFront() >= 0.55f && track_->TanDipFront() <= 1.65f;
          test_id &= track_->NActive() >= 10;
          test_id &= track_->TErrFront() <= 10.f;
          test_id &= track_->AltTrkQual() > 0.25f; // FIXME: Update the MVA
          test_id &= track_->TZSlope() >= -0.002 || std::fabs(track_->TZSlopeSig()) <= 2.f;

          if(test_id) {
            int test_cut_offset = 0;
            if(crv_veto)                                  test_cut_offset += kCRVVetoOffset;
            if(!is_offspill_ && track_->TFront() <= 450.) test_cut_offset += kTimeCutOffset;
            if(track_->Charge() < 0)                      test_cut_offset += kChargeOffset;
            FillAllHistograms(55 + test_cut_offset);
          }
        }

        // Test sets
        const bool base_id = (track_->PFront() > 87.f && track_->PFront() < 97.f
                              && track_->STBoundary()
                              && triggered
                              && (is_offspill_ || track_->TFront() < 1650.f)
                              && (is_offspill_ || track_->TFront() >  475.f)
                              );
        if(base_id) {
          //  trk_cos > 0.49761352 && trk_cos < 0.9 && trk_rmax > 400 && trk_rmax < 700 && trk_ep > 0.054228988 && trk_ep < 1.2 && trk_qual > 0.013558507 && trk_pid > 0.13727944 && trk_trkonlypid > -1
          bool test_id = true;
          test_id &= track_->CosThetaFront() > 0.5 && track_->CosThetaFront() < 0.8;
          test_id &= track_->RMaxFront() > 400. && track_->RMaxFront() < 700.;
          test_id &= track_->EPFront() > 0.054 && track_->EPFront() < 1.2;
          test_id &= track_->TrkQual() > 0.014;
          test_id &= track_->PID() > 0.137;
          if(test_id) {
            int test_cut_offset = 0;
            if(ID_p.CheckBit(kCRV))                       test_cut_offset += kCRVVetoOffset;
            if(!is_offspill_ && track_->TFront() <= 475.) test_cut_offset += kTimeCutOffset;
            if(track_->Charge() < 0)                      test_cut_offset += kChargeOffset;
            FillAllHistograms(51 + test_cut_offset);
          }
        }
        if(base_id) {
          // 2026-12-14: trk_qual > 0.01818046 && (trk_cluster <= 0. || (trk_pid > 0.12466573)) && (trk_cluster > 0. || (trk_trkonlypid > 0.22187894))
          bool test_id = true;
          test_id &= is_offspill_ || track_->TFront() >=  475.;
          test_id &= track_->TrkQual() > 0.01818046;
          if(track_->ECluster() > 0.) { // has a calo cluster for PID
            test_id &= track_->PID() > 0.12466573;
          } else { // no calo cluster for PID
            test_id &= track_->TrkPID() > 0.22187894;
          }
          if(test_id) {
            int test_cut_offset = 0;
            if(ID_p.CheckBit(kCRV))                       test_cut_offset += kCRVVetoOffset;
            if(!is_offspill_ && track_->TFront() <= 475.) test_cut_offset += kTimeCutOffset;
            if(track_->Charge() < 0)                      test_cut_offset += kChargeOffset;
            FillAllHistograms(52 + test_cut_offset);
          }
        }

      } // end De selection

    }

    if(evt_.nde_tracks_ != 1) return false; //exactly one positron or electron
    FillEventHist(evt_hists_[1]);
    return true;
  }


  void ConvAna::EndJob() {
    printf("ConvAna::%s\n", __func__);
    if(require_primary_)
      printf("Candidate tracks not from the event primary (skipped): %lld\n", n_nonprimary_tracks_);
    printf("Nominal e- cut-flow:\n");
    cut_flow_em_.Print();
    printf("Nominal e+ cut-flow:\n");
    cut_flow_ep_.Print();
    printf("Run 1A cut-flow:\n");
    run1a_cut_flow_.Print();
    printf("Test cut-flow:\n");
    dev_cut_flow_.Print();
    printf("N-1 legend: per event, unweighted; N-1 eff = N(all)/N(all but this cut); acc = fraction of the selection's preselected candidates\n");
    printf("Nominal e- N-1 efficiencies:\n");
    nm1_em_.Print();
    printf("Nominal e+ N-1 efficiencies:\n");
    nm1_ep_.Print();
    printf("Run 1A N-1 efficiencies:\n");
    nm1_run1a_.Print();
  }
}
