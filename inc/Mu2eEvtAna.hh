//
// Mu2eEvtAna: ntuple and analysis package
// Michael MacKenzie (2025)

#ifndef MU2EEVTANA_MU2EEVTANA_HH
#define MU2EEVTANA_MU2EEVTANA_HH

// standard includes
#include <vector>
#include <utility>
#include <set>
#include <fstream>
#include <iostream>
#include <bitset>

// ROOT includes
#include "Rtypes.h"
#include "TTree.h"
#include "TChain.h"
#include "TFile.h"
#include "TDirectory.h"
#include "TSystem.h"
#include "TString.h"
#include "TH1.h"
#include "TH2.h"
#include "TLorentzVector.h"

#if not defined(__CINT__) || defined(__MAKECINT__)
// needs to be included when makecint runs (ACLIC)
#include "TMVA/DataLoader.h"
#include "TMVA/Factory.h"
#include "TMVA/Reader.h"
#include "TMVA/Tools.h"
#endif

// Mu2e Offline includes
#include "Offline/Mu2eUtilities/inc/StopWatch.hh"

// Mu2e EventNtuple includes
#include "EventNtuple/inc/HitCount.hh"
#include "EventNtuple/inc/TrkCount.hh"
#include "EventNtuple/inc/EventInfo.hh"
#include "EventNtuple/inc/EventInfoMC.hh"
#include "EventNtuple/inc/TrkInfo.hh"
#include "EventNtuple/inc/TrkCaloHitInfo.hh"
#include "EventNtuple/inc/MVAResultInfo.hh"

// Mu2e EventNtuple RooUtil includes
#include "EventNtuple/rooutil/inc/Event.hh"
#include "EventNtuple/rooutil/inc/Track.hh"
#include "EventNtuple/rooutil/inc/Trigger.hh"
#include "EventNtuple/rooutil/inc/RooUtil.hh"

// local includes
#include "Mu2eEvtAna/inc/GlobalConstants.h"
#include "Mu2eEvtAna/inc/CutID.hh"
#include "Mu2eEvtAna/inc/Norm_t.hh"
#include "Mu2eEvtAna/inc/Event_t.hh"
#include "Mu2eEvtAna/inc/Track_t.hh"
#include "Mu2eEvtAna/inc/LineSeed_t.hh"
#include "Mu2eEvtAna/inc/TimeCluster_t.hh"
#include "Mu2eEvtAna/inc/CRVCluster_t.hh"
#include "Mu2eEvtAna/inc/CaloCluster_t.hh"
#include "Mu2eEvtAna/inc/SimParticle_t.hh"
#include "Mu2eEvtAna/inc/Trigger_t.hh"
#include "Mu2eEvtAna/inc/EventHist_t.hh"
#include "Mu2eEvtAna/inc/TrackHist_t.hh"
#include "Mu2eEvtAna/inc/LineSeedHist_t.hh"
#include "Mu2eEvtAna/inc/TimeClusterHist_t.hh"
#include "Mu2eEvtAna/inc/CaloClusterHist_t.hh"
#include "Mu2eEvtAna/inc/CRVHist_t.hh"
#include "Mu2eEvtAna/inc/Tree_t.hh"
#include "Mu2eEvtAna/inc/PhysicsWeights.hh"

using namespace mu2e;
namespace Mu2eEvtAna {
  class Mu2eEvtAna {
  public:

    Mu2eEvtAna(int verbose = 0);
    virtual ~Mu2eEvtAna() {};

    int Process(Long64_t nentries = -1, Long64_t first = 0);
    virtual void InitHistSelections();
    virtual void BookHistograms(TDirectory* dir);

    int  AddFile(TString file_name, Long64_t max_entries = -1, Long64_t first_entry = 0);
    // Add the counts in a file's EventNtuple/subrunNtuple (N(gen), N(processed), cosmic livetime) to the normalization
    void AddSubRunCounts(TFile* file, Long64_t file_entries);
    void SetInput(TChain* tree) { ntuple_ = tree; }
    void SetName(TString name) { name_ = name; }
    // Load JSON selection sets (see SelectionConfig); returns false (after printing why) if the file is invalid or the
    // analyzer doesn't support configured selections. Call before Process().
    virtual bool SetSelectionConfig(const char* path) {
      printf("Mu2eEvtAna::%s: This analyzer does not support configured selection sets (%s)\n", __func__, path);
      return false;
    }

    virtual bool ProcessEvent();
    virtual void InitializeEvent();
    virtual void InitEvent(Event_t& evt);
    virtual void InitTrack(const rooutil::Track* track, Track_t& track_par);
    virtual void InitCaloCluster(const rooutil::CaloCluster* calo, CaloCluster_t& cls_par);
    virtual void InitCRVCluster(const rooutil::CrvCoinc* stub, CRVCluster_t& stub_par);
    virtual void FillOutput();

    // Generated momentum of the event primary with the given |PDG| ID, or -1 if not found. Uses the primary branch when
    // the ntuple has it, else the calo/track sim particle entries that are the primary (prirel == same).
    float PrimaryMomentum(int pdg) const;
    virtual void EndJob();

    virtual int InitializeInput();
    void InitializeBeamWeight(); // called by InitializeInput()
    virtual int InitializeOutput();
    virtual void AddOutputBranches(TTree* t);
    virtual void BookEventHist(EventHist_t* Hist, const char* Folder);
    virtual void BookTrackHist(TrackHist_t* Hist, const char* Folder);
    virtual void BookTimeClusterHist(TimeClusterHist_t* Hist, const char* Folder);
    virtual void BookLineSeedHist(LineSeedHist_t* Hist, const char* Folder);
    virtual void BookCaloClusterHist(CaloClusterHist_t* Hist, const char* Folder);
    virtual void BookCRVHist(CRVHist_t* Hist, const char* Folder);
    virtual void BookTree(Tree_t* Tree, const char* Folder);
    virtual void FillEventHist(EventHist_t* Hist);
    virtual void FillTrackHist(TrackHist_t* Hist, Track_t* Track);
    virtual void FillTimeClusterHist(TimeClusterHist_t* Hist, const TimeCluster_t* Cluster);
    virtual void FillLineSeedHist(LineSeedHist_t* Hist, const LineSeed_t* Seed);
    virtual void FillCaloClusterHist(CaloClusterHist_t* Hist, CaloCluster_t* Cluster);
    virtual void FillCRVHist(CRVHist_t* Hist, CRVCluster_t* Stub);
    virtual void FillTree(Tree_t* Tree, Track_t* Track, CaloCluster_t* Cluster, CRVCluster_t* Stub);

    virtual void SetTrackIDs(Track_t* track);
    static TString TrackIDBitName(const int bit) {
      switch(bit) {
      case kP: return "P";
      case kRMax: return "R(max)";
      case kTrkQual: return "TrkQual";
      case kT0: return "T_case 0}";
      case kFitCon: return "p(#chi^2)";
      case kClusterE: return "E_case CL}";
      case kD0: return "D_case 0}";
      case kTDip: return "tan(dip)";
      case kT0Loose: return "T_case 0} (loose)";
      case kUpstream: return "Upstream";
      case kPID: return "PID";
      case kFitHyp: return "Fit hyp.";
      case kCosmicID: return "Cosmic ID";
      case kCRV: return "CRV";
      case kMultiTrk: return "Multi-track";
      case kTrkPID: return "Trk-PID";
      case kOPA: return "OPA";
      case kTSDA: return "TSDA";
      case kSTBoundary: return "ST boundary";
      case kSTInter: return "ST inter";
      case kT0Err: return "#sigma_{t}";
      case kNActive: return "N(hits)";
      case kTrigger: return "Trigger";
      case kT0Tight: return "T_{0} (tight)";
      case kCosTheta: return "cos(#theta)";
      case kTZSlope: return "TZ slope";
      case kMC: return "MC";
      }
      return Form("Unknown-%i", bit);
    }

    // Legacy work-area root; only the last fallback of DataFilePath (see DataFilePath.hh)
    virtual TString MVAFilePath() {
      if(!gSystem) return "."; // default to working dir
      TString muse_dir = gSystem->Getenv("MUSE_WORK_DIR");
      if(muse_dir == "") return "."; // default to working dir
      return muse_dir;
    }

    virtual TString OutputFileName() { return "EvtAna." + name_ + ".root"; }

    void ValidateTracks() {
      const auto& tracks = event_->GetTracks();
      if(evt_.ntracks_ != int(tracks.size())) {
        throw std::runtime_error(Form("Track size changed from %i to %zu!", evt_.ntracks_, tracks.size()));
      }
      for(int itrk = 0; itrk < evt_.ntracks_; ++itrk) {
        if(&tracks[itrk] != tracks_[itrk].track_) {
          throw std::runtime_error(Form("Track %i pointer changed from %p to %p!", itrk, (void*) tracks_[itrk].track_, (void*) &tracks[itrk]));
        }
      }
    }

    double PBarWeight(float z, float time, float r) {
      // FIXME: Initial corrections
      const float z_wt = (z < 5520.) ? 0.689113 : 57.4314;
      const float t_wt = (time < 850.) ? 5.49869 * std::exp(-0.5 * std::pow((time - 636.651) / 98.3452, 2)) : std::max(0., 0.906741 - 0.00422318 * time);
      const float r_wt = (r < 25.f) ? std::exp(6.5611 - 0.279425 * r) : (r < 65.f) ? 0.472027 + 0.00398991 * r : (r < 75.f) ? std::exp(-15.0391 + 0.223124 * r) : 0.f;
      return z_wt * t_wt * r_wt;
    }

    // Integral from k_1 to k_2 of the Plestid phase-space approximation spectrum shape
    double PlestidIntegral(double K_1, double K_2, double KMax, int knockout) {
      if(KMax <= 0.) return 0.;
      if(knockout < 0) return 0.;
      K_1 = std::max(0., std::min(KMax, K_1));
      K_2 = std::max(0., std::min(KMax, K_2));
      if(K_1 >= K_2) return 0.;
      const double power = 2. + 1.5*knockout;
      const double x_1 = K_1 / KMax;
      const double x_2 = K_2 / KMax;
      const double val_1 = (x_1 - 1.)*std::pow(1-x_1, power)*(power*x_1+x_1+1.);
      const double val_2 = (x_2 - 1.)*std::pow(1-x_2, power)*(power*x_2+x_2+1.);
      const double integral = val_2 - val_1;
      return integral;
    }

    // Plestid spectra
    double PlestidSpectrum(const double energy, const double kmax, const int knockout) {
      if(energy <= 0. || energy >= kmax) return 0.;

      const double power = 2. + 1.5*knockout;
      const double norm = (power + 1.) * (power + 2.) / kmax;
      const double x = energy / kmax;
      const double p = norm * x * pow(1.-x, power);
      return p;
    }

    // Closure approximation integral from k_1 to k_2 given kmax
    double ClosureIntegral(double K_1, double K_2, double KMax) {
      if(KMax <= 0.) return 0.;
      const double x_1 = std::max(0., std::min(KMax, K_1))/KMax;
      const double x_2 = std::max(0., std::min(KMax, K_2))/KMax;
      if(x_1 >= x_2) return 0.;
      const double val_1 = -1./3.*x_1*x_1*(-20.*pow(x_1,4)+72.*pow(x_1,3) -105.*x_1*x_1 + 80.*x_1 - 30.);
      const double val_2 = -1./3.*x_2*x_2*(-20.*pow(x_2,4)+72.*pow(x_2,3) -105.*x_2*x_2 + 80.*x_2 - 30.);
      const double integral = (val_2 - val_1);
      return integral;
    }

    rooutil::Event*  event_ ; //input TChain wrapper
    TChain* ntuple_; //input ntuple
    TTree*  tree_  = nullptr; //current tree in the TChain

    TFile* fout_; //output file
    TTree* tout_; //output ntuple
    TTree* tnorm_; //output normalization information
    Norm_t norm_; //normalization info
    TDirectory*        top_dir_;
    TDirectory*        hist_dir_;
    TDirectory*        data_dir_;
    TDirectory*        evt_dirs_  [kMaxHists];
    TDirectory*        trk_dirs_  [kMaxHists];
    TDirectory*        lns_dirs_  [kMaxHists];
    TDirectory*        tcs_dirs_  [kMaxHists];
    TDirectory*        cls_dirs_  [kMaxHists];
    TDirectory*        crv_dirs_  [kMaxHists];
    TDirectory*        trs_dirs_  [kMaxHists];
    EventHist_t*       evt_hists_ [kMaxHists];
    TrackHist_t*       trk_hists_ [kMaxHists];
    TimeClusterHist_t* tcs_hists_ [kMaxHists];
    LineSeedHist_t*    lns_hists_ [kMaxHists];
    CaloClusterHist_t* cls_hists_ [kMaxHists];
    CRVHist_t*         crv_hists_ [kMaxHists];
    Tree_t*            trs_hists_ [kMaxHists];

    TString name_; //name for output file
    bool is_offspill_ = false; // off-spill sample: no upper t0 edge (e.g. t0 < 1650 ns) in any selection
    bool require_calo_prirel_ = false; //stop if a veto needs calomcsim prirel and the ntuple doesn't fill it

    // Beam intensity re-weighting of MC with N(POT) per microbunch (evtinfomc), applied to evt_.weight_ in InitEvent().
    // The simulated intensity comes from the dataset tag in name_ (see NominalBeamIntensity()), and the target is
    // beam_mu_goal_, set before Process(): <= 0 turns the re-weighting off (the default; Run1BAna uses 6.14e6).
    // Cosmic-ray and no-primary samples follow a log-normal intensity, all others x * log-normal (BeamRateScalesWithPOT()).
    double              beam_mu_goal_         = 0.  ;
    BeamIntensityWeight beam_weight_                ; // set by InitializeBeamWeight()
    bool                beam_scales_with_pot_ = true;

    Long64_t report_rate_; //reporting rate for events processed
    Int_t verbose_; //verbose level

    // useful fields during processing
    Event_t evt_; //event information
    SimParticle_t simps_ [kMaxSimps ]; //Relevant sim particles
    Track_t tracks_      [kMaxTracks]; //tracks identified
    Track_t* de_tracks_  [kMaxTracks]; //Downstream electrons
    Track_t* ue_tracks_  [kMaxTracks]; //Upstream electrons
    Track_t* dmu_tracks_ [kMaxTracks]; //Downstream muons
    Track_t* umu_tracks_ [kMaxTracks]; //Upstream muons
    Trigger_t trigger_; //trigger information
    std::string base_trigger_ = "TrkDe_75m70p_D0200";

    CRVCluster_t crv_clusters_[kMaxCRVClusters]; //CRV coincidence clusters
    CaloCluster_t calo_clusters_[kMaxCaloClusters]; //Calo clusters
    Long64_t entry_; //current entry

    Long64_t        cache_size_   = 200000000U; //200MB cache by default
    Bool_t          load_baskets_ = true;
    Bool_t          use_xrootd_   = true;
    Bool_t          fill_trees_   = true;
    Int_t           hist_track_id_ = 0; // Track_t ID index shown in the track ID bit histograms
    // Optional TCut on the input ntuple. When non-empty, Process() builds a TEntryList of the entries in the requested
    // range that pass it and reads only those. Norm::nseen still counts every entry in the range, so the downstream
    // N(seen) normalization is unchanged; Norm::npresel counts the entries passing the cut. Histograms only see the
    // preselected events, so the cut must not remove events any filled selection needs.
    TString         preselection_ = "";

    Long64_t        tree_entries_ = 0;
    std::set<std::pair<int,int>> subruns_seen_; //(run, subrun) already counted, to catch a subrun repeated across files
    // Running subrun counts over the files added (see AddSubRunCounts); the flags start true and only go false
    Long64_t        sub_ngen_ = 0;
    Long64_t        sub_nproc_ = 0;
    Double_t        sub_live_ = 0.;
    Long64_t        sub_entries_ = 0; //ntuple entries of the files added
    int             sub_nfiles_ = 0;
    bool            sub_ngen_ok_ = true;
    bool            sub_proc_ok_ = true;
    bool            sub_live_ok_ = true;

    // The cosmic livetime is as stored in the ntuples: samples resampled before Offline v13_36_00 (e.g.
    // dts.mu2e.CosmicSignal.MDC2025ap and its descendants) under-report it by a factor 1.2891, a correction
    // applied by the user, not here.

    // evtwt branch buffer, laid out as EventNtuple's EventWeightInfo (the count, then one float per EventWeight module).
    // The leaf names follow the input's EventWeight module labels, so leaves are looked up by name in each input tree.
    struct EvtWt_t {
      static const int kMaxWeights = 50;
      Int_t   nwts = 0;
      Float_t weights[kMaxWeights] = {};
    };
    static constexpr const char* kEvtWtBranch = "evtwt.";
    static int FindEvtWtLeaf(TTree* tree, const char* leaf); // index into evtwt_.weights, or -1
    EvtWt_t evtwt_;

    // Pion survival weight of NON-Physical RPC samples (RPCGun with the pion decay off, e.g. RPCExternalMix1BB-KL): the
    // weight is exp(-pion proper time), in [0, 1], in the evtwt leaf `leaf` ("generate"). Physical RPC samples
    // (RPC{External,Internal}Physical*: stops accepted/rejected on the pion lifetime, generator decay on) already have the
    // survival in the event selection and get NO per-event weight (their stored StopSelector weight is informational).
    // The analysis calls InitRPCWeight() in InitializeInput() for RPC samples and ApplyRPCWeight() in ProcessEvent().
    // Physical or not is read from the input file names; if they say neither and `strict`, it is an error.
    // A missing branch/leaf or an invalid value is an error: no average weight is ever substituted.
    // Only the histogram fill weight changes: the Norm tree counts (ngen, nseen) stay unweighted.
    bool        rpc_weight_      = false  ;
    const char* rpc_weight_leaf_ = nullptr;
    TTree*      wt_tree_         = nullptr; // input tree wt_index_ was found for
    int         wt_index_        = -1     ; // index of rpc_weight_leaf_ in evtwt_.weights
    void InitRPCWeight(bool is_rpc, const char* leaf, bool strict);
    void ApplyRPCWeight();

    // FamilySplitSource weight (leaf "FamilySplit"): required for cosmic samples made with it, and can be negative.
    // Applied to evt_.weight_ in InitEvent() when the input has it.
    static constexpr const char* kFamilySplitLeaf = "FamilySplit";
    bool   family_split_weight_ = false;
    TTree* family_split_tree_   = nullptr; // input tree family_split_index_ was found for
    int    family_split_index_  = -1;

    // Branches turned off/on by InitializeInput() before the rooutil::Event is constructed.
    // disabled_branches_ starts with the same set Mu2eEvtAna has always disabled by default;
    // a derived class can erase entries from it (e.g. to keep trksegpars_kl) or add to
    // enabled_branches_ (applied after) without touching the base list.
    std::vector<TString> disabled_branches_ = {
      // "trkhits",
      "trkhitscalibs", "trkhitsmc", "trkmats", "trksegpars_ch", "trksegpars_kl",
      "calohits", "calohitsmc", "calodigis", "calorecodigis", "crvcoincmcplane",
      "helicesde", "helicesue", "helicesdmu", "helicesumu",
      "trigaprhelices", "trigcalhelicesde"
    };
    std::vector<TString> enabled_branches_; //applied after disabled_branches_

    mu2e::StopWatch* watch_; // track processing times
  };
}

#endif
