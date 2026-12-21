#include <cmath>
#include "Mu2eEvtAna/inc/Mu2eEvtAna.hh"

#include "TEnv.h"
#include "TEntryList.h"
#include "TNamed.h"
#include <stdlib.h>


using namespace mu2e;
namespace Mu2eEvtAna {

  //------------------------------------------------------------------------------------
  // Constructor
  Mu2eEvtAna::Mu2eEvtAna(int verbose) : ntuple_(nullptr),
                                        fout_(nullptr), tout_(nullptr), tnorm_(nullptr), name_("test"),
                                        report_rate_(1000), verbose_(verbose) {
    //initialize the arrays to null
    for(int ihist = 0; ihist < kMaxHists; ++ihist) {
      evt_hists_[ihist] = nullptr;
      trk_hists_[ihist] = nullptr;
      lns_hists_[ihist] = nullptr;
      tcs_hists_[ihist] = nullptr;
      cls_hists_[ihist] = nullptr;
      crv_hists_[ihist] = nullptr;
      trs_hists_[ihist] = nullptr;
    }

    // create a stopwatch for processing time monitoring
    watch_ = new mu2e::StopWatch();
    watch_->Calibrate();
  }

  //------------------------------------------------------------------------------------
  // Define the histogram selections
  void Mu2eEvtAna::InitHistSelections() {
    //Default histogram selections
    evt_hists_[0] = new EventHist_t;
    trk_hists_[0] = new TrackHist_t;
    cls_hists_[0] = new CaloClusterHist_t;
    crv_hists_[0] = new CRVHist_t;

    trk_hists_[1] = new TrackHist_t; // good electron tracks
    trk_hists_[2] = new TrackHist_t; // electron tracks + track ID
    trk_hists_[3] = new TrackHist_t; // electron tracks + track ID without CRV ID
    trk_hists_[4] = new TrackHist_t; // electron tracks + track ID without upstream ID
    trk_hists_[5] = new TrackHist_t; // electron tracks + track ID without CRV or upstream ID
  }

  //------------------------------------------------------------------------------------
  // Retrieve the input ntuple from the given file/file list
  int Mu2eEvtAna::AddFile(TString file_name, Long64_t max_entries, Long64_t first_entry) {
    if(!ntuple_) ntuple_ = new TChain("EventNtuple/ntuple");
    // Check if the given filename contains .root at the end
    if (file_name.EndsWith(".root")) { // assume it's a single file FIXME: Allow for wildcards
      ntuple_->Add(file_name.Data());
      tree_entries_ = ntuple_->GetEntries();
      if(TFile* f = TFile::Open(file_name, "READ")) {
        TTree* t = (TTree*) f->Get("EventNtuple/ntuple");
        AddSubRunCounts(f, (t) ? t->GetEntriesFast() : 0);
        f->Close();
      }
    } else { // assume it's a file list
      std::ifstream filelist(file_name.Data());
      if (filelist.is_open()) {
        // Count the number of input files in the text file
        const int nfiles = std::count(std::istreambuf_iterator<char>(filelist),
                                      std::istreambuf_iterator<char>(), '\n');
        // Clear any error flags and reset to the beginning
        filelist.clear();
        filelist.seekg(0, std::ios::beg);

        // Timeout for opening a file via XRootD (in seconds)
        setenv("XRD_REQUESTTIMEOUT", "10", 1);
        setenv("XRD_STREAMTIMEOUT", "10", 1);
        setenv("XRD_CONNECTIONTIMEOUT", "10", 1);

        // Add each file to the TChain
        if(verbose_ > -1) printf("%s: Loading file list %s with %i files\n", __func__, file_name.Data(), nfiles);
        std::string line;
        int ifile = 0;
        Long64_t accumulated_entries = 0;
        while (std::getline(filelist, line)) {
          ++ifile;
          TString line_t(line);
          if(use_xrootd_ && line_t.BeginsWith("/pnfs/")) line_t.ReplaceAll("/pnfs/", "root://fndcadoor.fnal.gov//pnfs/fnal.gov/usr/");
          if(verbose_ > -1 && ((ifile) % 10 == 0 || ifile >= nfiles-1)) {printf("\r%s: Loading file %3i (%5.1f%%)", __func__, ifile, ifile*100./nfiles); fflush(stdout);}
          ntuple_->Add(line_t.Data());
          TFile* f = TFile::Open(line_t, "READ");
          if(f) {
            TTree* t = (TTree*) f->Get("EventNtuple/ntuple");
            if(t) {
              accumulated_entries += t->GetEntriesFast();
              AddSubRunCounts(f, t->GetEntriesFast());
            } else {
              printf("%s: Error! Unable to retrieve the ntuple from %s\n", __func__, line_t.Data());
            }
            f->Close();
          } else {
            printf("%s: Error! Unable to open file %s\n", __func__, line_t.Data());
          }
          if(max_entries > 0 && accumulated_entries > max_entries + first_entry) {
            if(verbose_ > -1) printf("\r%s: Loaded %i files of %i with %llu entries", __func__, ifile, nfiles, accumulated_entries);
            break;
          }
        }
        tree_entries_ = accumulated_entries;
        filelist.close();
      } else {
        printf("%s: Error! Unable to read input file list %s\n", __func__, file_name.Data());
        return 1;
      }
    }
    if(verbose_ > -1) printf("\n");
    return 0;
  }

  //------------------------------------------------------------------------------------
  //------------------------------------------------------------------------------------
  // Index into evtwt_.weights of the named EventWeight leaf in the tree, or -1 if the tree doesn't have it
  int Mu2eEvtAna::FindEvtWtLeaf(TTree* tree, const char* leaf) {
    TBranch* branch = (tree) ? tree->GetBranch(kEvtWtBranch) : nullptr;
    TObjArray* leaves = (branch) ? branch->GetListOfLeaves() : nullptr;
    for(int ileaf = 1; leaves && ileaf < leaves->GetEntries(); ++ileaf) { // leaf 0 is the weight count
      if(TString(leaves->At(ileaf)->GetName()) == leaf) {
        const int index = ileaf - 1;
        return (index < EvtWt_t::kMaxWeights) ? index : -1;
      }
    }
    return -1;
  }

  // Enable the pion survival weight (evtwt leaf `leaf`) for a non-Physical RPC sample. Physical RPC samples (decided from
  // the input file names) and non-RPC samples get none.
  void Mu2eEvtAna::InitRPCWeight(bool is_rpc, const char* leaf, bool strict) {
    rpc_weight_      = false;
    rpc_weight_leaf_ = leaf;
    wt_tree_         = nullptr;
    wt_index_        = -1;
    if(!is_rpc) return;
    int n_physical = 0, n_nonphysical = 0, n_unknown = 0;
    TObjArray* files = ntuple_->GetListOfFiles();
    for(int i = 0; files && i < files->GetEntries(); ++i) {
      const TString f = files->At(i)->GetTitle();
      if(f.Contains("Physical")) ++n_physical;
      else if(f.Contains("RPCExternal") || f.Contains("RPCInternal")) ++n_nonphysical;
      else ++n_unknown;
    }
    if(n_physical > 0 && (n_nonphysical > 0 || n_unknown > 0))
      throw std::runtime_error(Form("Mu2eEvtAna::%s: %s mixes Physical and non-Physical/unidentified RPC input files", __func__, name_.Data()));
    if(n_physical > 0) {
      printf("Mu2eEvtAna::%s: %s is a Physical RPC sample: survival is in the stop selection, no per-event pion survival weight\n", __func__, name_.Data());
      return;
    }
    if(n_unknown > 0 && strict)
      throw std::runtime_error(Form("Mu2eEvtAna::%s: Can't tell whether %s is a Physical RPC sample from its input file names "
                                    "(expected RPCExternal/RPCInternal[Physical] in the names)", __func__, name_.Data()));
    rpc_weight_ = true;
    if(!ntuple_->FindBranch(kEvtWtBranch))
      throw std::runtime_error(Form("Mu2eEvtAna::%s: %s needs the pion survival weight, but the ntuple has no %s branch",
                                    __func__, name_.Data(), kEvtWtBranch));
    ntuple_->SetBranchAddress(kEvtWtBranch, &evtwt_); // same buffer as the FamilySplit weight
    printf("Mu2eEvtAna::%s: %s is a non-Physical RPC sample: weighting by the pion survival probability (%s%s)\n", __func__, name_.Data(), kEvtWtBranch, rpc_weight_leaf_);
  }

  // Multiply the event weight by the pion survival probability of the RPC sample
  void Mu2eEvtAna::ApplyRPCWeight() {
    if(!rpc_weight_) return;
    // The evtwt leaves follow the input's EventWeight module labels, so find the leaf in each input tree
    TTree* tree = ntuple_->GetTree();
    if(tree != wt_tree_) {
      wt_tree_  = tree;
      wt_index_ = FindEvtWtLeaf(tree, rpc_weight_leaf_);
      if(wt_index_ < 0 || wt_index_ >= EvtWt_t::kMaxWeights)
        throw std::runtime_error(Form("Mu2eEvtAna::%s: No %s%s weight in %s", __func__, kEvtWtBranch, rpc_weight_leaf_,
                                      (ntuple_->GetCurrentFile()) ? ntuple_->GetCurrentFile()->GetName() : "the input"));
    }
    // The weight is exp(-pion proper time), in [0, 1]. Anything else (-1 for an event without weights, inf, or stale
    // values from EventNtuple versions that filled evtwt from the previous event's handles) can't be used.
    const float w = evtwt_.weights[wt_index_];
    if(!std::isfinite(w) || w < 0.f || w > 1.f)
      throw std::runtime_error(Form("Mu2eEvtAna::%s: Invalid pion survival weight %g in event %i:%i:%i -- this EventNtuple "
                                    "version may fill evtwt from the previous event (fixed in EventNtupleMaker)",
                                    __func__, w, evt_.run_, evt_.subrun_, evt_.event_));
    evt_.weight_ *= w;
  }

  // Add the counts in a file's subrun tree to the normalization information. Nothing is guessed: a missing tree or
  // branch, a negative count (the ntuple maker's "not available" value), or a (run, subrun) seen in more than one file
  // (whose counts may be shared between the files, so summing could double count) turns that quantity's flag off.
  void Mu2eEvtAna::AddSubRunCounts(TFile* file, Long64_t file_entries) {
    ++sub_nfiles_;
    sub_entries_ += file_entries;
    TTree* t = (TTree*) file->Get("EventNtuple/subrunNtuple");
    if(!t) { // an ntuple made before the subrun tree existed
      sub_ngen_ok_ = sub_proc_ok_ = sub_live_ok_ = false;
      return;
    }
    Int_t run = -1, subrun = -1;
    Long_t ngen = -1, nproc = -1;
    Float_t live = -1.;
    const bool has_ids  = t->SetBranchAddress("run", &run) >= 0 && t->SetBranchAddress("subrun", &subrun) >= 0;
    const bool has_gen  = t->GetBranch("genEventCount")  && t->SetBranchAddress("genEventCount" , &ngen ) >= 0;
    const bool has_proc = t->GetBranch("procEventCount") && t->SetBranchAddress("procEventCount", &nproc) >= 0;
    const bool has_live = t->GetBranch("cosmicLivetime") && t->SetBranchAddress("cosmicLivetime", &live ) >= 0;
    if(!has_gen ) sub_ngen_ok_ = false;
    if(!has_proc) sub_proc_ok_ = false;
    if(!has_live) sub_live_ok_ = false;
    Long64_t file_nproc = 0;
    for(Long64_t i = 0; i < t->GetEntries(); ++i) {
      t->GetEntry(i);
      const bool repeated = !has_ids || !subruns_seen_.insert({run, subrun}).second;
      if(has_proc) file_nproc += nproc; // events in this file, so always additive
      if(has_gen) { if(ngen < 0 || repeated) sub_ngen_ok_ = false; else sub_ngen_ += ngen; }
      if(has_live) { if(live < 0. || repeated) sub_live_ok_ = false; else sub_live_ += live; }
    }
    sub_nproc_ += file_nproc;
    if(has_proc && file_nproc != file_entries) {
      sub_proc_ok_ = false;
      printf("Mu2eEvtAna::%s: Warning! %s has %lld events but the subrun tree counts %lld processed: events may be missing\n",
             __func__, file->GetName(), file_entries, file_nproc);
    }
  }

  //------------------------------------------------------------------------------------
  // Initialize the input ntuple information
  int Mu2eEvtAna::InitializeInput() {
    if(verbose_ > 1) printf("Mu2eEvtAna::%s: Adding input information\n", __func__);
    if(!ntuple_) {
      if(verbose_ > -2) printf("Mu2eEvtAna::%s: No ntuple is defined to configure!\n", __func__);
      return -1;
    }

    // Turn off branches not used by default (before Event object is created)
    for(const auto& branch : disabled_branches_) {
      if(ntuple_->GetBranch(branch)) ntuple_->SetBranchStatus(branch, 0);
    }
    for(const auto& branch : enabled_branches_) {
      if(ntuple_->GetBranch(branch)) ntuple_->SetBranchStatus(branch, 1);
    }

    event_ = new rooutil::Event(ntuple_);
    if(load_baskets_) {
      ntuple_->LoadBaskets(cache_size_);
    }
    ntuple_->SetCacheSize(30*1024*1024); // cache to improve processing speeds over the network
    ntuple_->SetCacheLearnEntries(100);
    ntuple_->AddBranchToCache("*", true);
    gEnv->SetValue("TFile.ControlCache", 1);
    gEnv->SetValue("TFile.AsyncOpenTimeout", 20);


    trigger_.trig_ = &(event_->trigger);

    // FamilySplit weight of cosmic samples made with FamilySplitSource: it can be negative, and those events are kept
    family_split_weight_ = false;
    family_split_tree_   = nullptr;
    family_split_index_  = -1;
    if(ntuple_->LoadTree(0) >= 0 && FindEvtWtLeaf(ntuple_->GetTree(), kFamilySplitLeaf) >= 0) {
      ntuple_->SetBranchAddress(kEvtWtBranch, &evtwt_);
      family_split_weight_ = true;
      printf("Mu2eEvtAna::%s: Applying the %s%s weight (can be negative) to %s\n", __func__, kEvtWtBranch, kFamilySplitLeaf, name_.Data());
    }

    InitializeBeamWeight();

    if(verbose_ > 1) printf("Mu2eEvtAna::%s: Initialized input data\n", __func__);
    return 0;
  }

  //------------------------------------------------------------------------------------
  // Beam intensity re-weighting: simulated intensity and N(POT) dependence from the dataset tag in name_
  void Mu2eEvtAna::InitializeBeamWeight() {
    beam_weight_          = BeamIntensityWeight();
    beam_scales_with_pot_ = true;
    if(beam_mu_goal_ <= 0. || !ntuple_->FindBranch("evtinfomc")) return; // off, or no MC N(POT)
    DatasetTag_t tag;
    if(!ParseDatasetTag(name_.Data(), tag)) {
      printf("Mu2eEvtAna::%s: WARNING: no dataset tag in \"%s\", so the simulated beam intensity is unknown: "
             "the beam intensity is NOT re-weighted\n", __func__, name_.Data());
      return;
    }
    if(!NominalBeamIntensity(tag, beam_weight_.mu_nominal, beam_weight_.max)) {
      printf("Mu2eEvtAna::%s: No simulated beam intensity for %s (b%i, r%04i): the beam intensity is not re-weighted\n",
             __func__, name_.Data(), tag.batches, tag.version);
      return;
    }
    beam_weight_.mu_goal  = beam_mu_goal_;
    beam_scales_with_pot_ = BeamRateScalesWithPOT(tag);
    if(beam_weight_.Active()) {
      printf("Mu2eEvtAna::%s: Re-weighting the beam intensity from <N(POT)> = %.3g (SDF %.2f, cut-off %.3g) to %.3g (SDF %.2f), %s\n",
             __func__, beam_weight_.mu_nominal, beam_weight_.sdf_nominal, beam_weight_.max, beam_weight_.mu_goal, beam_weight_.sdf_goal,
             (beam_scales_with_pot_) ? "x * log-normal (rate proportional to N(POT))" : "log-normal (rate independent of N(POT))");
    }
  }

  //------------------------------------------------------------------------------------
  // Initialize the histograms for an event selection
  void Mu2eEvtAna::BookEventHist(EventHist_t* Hist, const char* Folder) {
    if(!Hist) {
      throw std::runtime_error("Attempting to book histograms in a null EventHist_t\n");
    }

    Hist->fInstLumi         = new TH1F("inst_lumi"        ,Form("%s: POT",Folder), 300,  0.0, 1.5e8);
    Hist->fInstLumiApr      = new TH1F("inst_lumi_apr"    ,Form("%s: POT",Folder), 300,  0.0, 1.5e8);
    Hist->fInstLumiCpr      = new TH1F("inst_lumi_cpr"    ,Form("%s: POT",Folder), 300,  0.0, 1.5e8);
    Hist->fInstLumiAprCpr   = new TH1F("inst_lumi_apr_cpr",Form("%s: POT",Folder), 300,  0.0, 1.5e8);
    Hist->fEventWeight[0]   = new TH1F("event_weight"     ,Form("%s: Event weight",Folder), 100, 0., 2.);
    Hist->fEventWeight[1]   = new TH1F("event_weight_log" ,Form("%s: log10(Event weight)",Folder), 100, -20., 1.);
    Hist->fNAprTracks       = new TH1F("nTracksApr"       ,Form("%s: nTracksApr",Folder), 50, 0.0, 50.0);
    Hist->fNCprTracks       = new TH1F("nTracksCpr"       ,Form("%s: nTracksCpr",Folder), 50, 0.0, 50.0);
    Hist->fNTracks          = new TH1F("nTracks"          ,Form("%s: nTracks",Folder), 50, 0.0, 50.0);
    Hist->fNDeTracks        = new TH1F("nDeTracks"        ,Form("%s: nDeTracks",Folder), 50, 0.0, 50.0);
    Hist->fNUeTracks        = new TH1F("nUeTracks"        ,Form("%s: nUeTracks",Folder), 50, 0.0, 50.0);
    Hist->fNDmuTracks       = new TH1F("nDmuTracks"       ,Form("%s: nUmuTracks",Folder), 50, 0.0, 50.0);
    Hist->fNUmuTracks       = new TH1F("nUmuTracks"       ,Form("%s: nUmuTracks",Folder), 50, 0.0, 50.0);
    Hist->fNGoodTrks        = new TH1D("ngoodtrks"        ,Form("%s: N(good tracks)"    , Folder),  10, 0,  10);
    Hist->fNIDTrks          = new TH1D("nidtrks"          ,Form("%s: N(accepted tracks)", Folder),  10, 0,  10);
    Hist->fNAprHelices      = new TH1F("nHelicesApr"      ,Form("%s: nHelicesApr",Folder), 50, 0.0, 50.0);
    Hist->fNCprHelices      = new TH1F("nHelicesCpr"      ,Form("%s: nHelicesCpr",Folder), 50, 0.0, 50.0);
    Hist->fNHelices         = new TH1F("nHelices"         ,Form("%s: nHelices",Folder), 50, 0.0, 50.0);
    Hist->fNCRVClusters     = new TH1F("nCRVClusters"     ,Form("%s: N(CRV clusters)",Folder), 50, 0.0, 50.0);
    Hist->fNGoodCRVClusters = new TH1F("nGoodCRVClusters" ,Form("%s: N(Good CRV clusters)",Folder), 50, 0.0, 50.0);
    Hist->fNonCRVVetoID     = new TH1F("nonCRVVetoID"     ,Form("%s: Non-CRV Veto ID",Folder), 30, 0., 30.);
    Hist->fNDigis           = new TH1D("ndigis"           ,Form("%s: N(digis)"   ,Folder), 200, 0, 200);
    Hist->fNClusters        = new TH1D("nclusters"        ,Form("%s: N(clusters)",Folder),  10, 0,  10);
    Hist->fTrackerHits      = new TH1F("tracker_hits"     ,Form("%s: N(tracker) hits",Folder), 100, 0., 12000.);
    Hist->fCaloHits         = new TH1F("calo_hits"        ,Form("%s: N(calo) hits",Folder), 100, 0., 4000.);

    Hist->fTrigBits[0]      = new TH1F("trig_bits"        ,Form("%s: Trigger bits",Folder), 300, 100, 400);
    Hist->fTrigPaths[0]     = new TH1F("trig_paths"       ,Form("%s: Trigger paths",Folder), 150, 0, 150);
    Hist->fTrigOverlap[0]   = new TH2F("trig_overlap"     ,Form("%s: Trigger overlap: N(X and Y) / N(X)",Folder), 70, 0, 70, 70, 0, 70);
    Hist->fTrigBits[1]      = new TH1F("trig_bits_ps"     ,Form("%s: Trigger bits",Folder), 300, 100, 400);
    Hist->fTrigPaths[1]     = new TH1F("trig_paths_ps"    ,Form("%s: Trigger paths",Folder), 150, 0, 150);
    Hist->fNTriggerable     = new TH1F("ntriggerable"     ,Form("%s: N(triggerable sims)",Folder), 5, -0.5, 4.5);
    Hist->fTriggered        = new TH1D("triggered"        ,Form("%s: Triggered",Folder), 2, -0.5, 1.5);

    Hist->fPrimaryCode      = new TH1F("primary_code"     ,Form("%s: Primary process code",Folder), 200, -0.5, 199.5);
    Hist->fPrimaryType      = new TH1F("primary_type"     ,Form("%s: Primary process type",Folder), 50, 0., 50.);
    Hist->fPrimaryGenE      = new TH1F("primary_gene"     ,Form("%s: Primary gen energy",Folder), 500, 50., 150.);
    Hist->fRMCEnergy        = new TH1F("rmc_energy"       ,Form("%s: RMC photon energy",Folder), 440, 0., 110.);

  }

  //------------------------------------------------------------------------------------
  // Initialize the histograms for a track selection
  void Mu2eEvtAna::BookTrackHist(TrackHist_t* Hist, const char* Folder) {
    if(!Hist) {
      throw std::runtime_error("Attempting to book histograms in a null TrackHist_t\n");
    }
    Hist->fP[0]          = new TH1F("p"           ,Form("%s: Track momentum"                       ,Folder),  300,    0.,  150.);
    Hist->fP[1]          = new TH1F("p_2"         ,Form("%s: Track momentum"                       ,Folder),  600,   80.,  110.);
    Hist->fPWide         = new TH1F("p_wide"      ,Form("%s: Track momentum"                       ,Folder),  300,    0.,  300.);
    Hist->fObs           = new TH1F("obs"         ,Form("%s: Track momentum"                       ,Folder),  300,   80.,  110.); // fit histogram
    Hist->fPt            = new TH1F("pt"          ,Form("%s: track transverse momentum"            ,Folder),  300,    0.,  300.);
    Hist->fPCorr         = new TH1F("p_corr"      ,Form("%s: corrected track momentum"             ,Folder),  600,   80.,  110.);
    Hist->fPCenter[0]    = new TH1F("pCenter"     ,Form("%s: track momentum at tracker center"     ,Folder),  600, -300.,  300.);
    Hist->fPCenter[1]    = new TH1F("pCenter_2"   ,Form("%s: track momentum at tracker center"     ,Folder),  600,   80.,  110.);
    Hist->fPTrkFront     = new TH1F("p_trk_front" ,Form("%s: track momentum at Tracker Front"      ,Folder),  300,    0.,  150.);
    Hist->fPExit         = new TH1F("pExit"       ,Form("%s: track momentum at tracker exit"       ,Folder),  300,    0.,  300.);
    Hist->fPST[0]        = new TH1F("pST"         ,Form("%s: track momentum at ST exit"            ,Folder),  300,    0.,  300.);
    Hist->fPST[1]        = new TH1F("pST_2"       ,Form("%s: track momentum at ST exit"            ,Folder),  300,   80.,  110.);
    Hist->fPSTDiff       = new TH1F("pST_diff"    ,Form("%s: track p(ST) - p(Front)"               ,Folder),  400,   -1.,    9.);
    Hist->fPSTApproxDiff = new TH1F("p_approx_ST_diff",Form("%s: track p(ST) - p(Front)"           ,Folder),  400,   -1.,    9.);
    Hist->fPExitDiff     = new TH1F("pExit_diff"  ,Form("%s: track p(Front) - p(Exit)"             ,Folder),  400,   -1.,    4.);
    Hist->fT0            = new TH1F("t0"          ,Form("%s: track t_{0}"                          ,Folder),  400,    0., 2000.);
    Hist->fT0Err         = new TH1F("t0err"       ,Form("%s: track t_{0} uncertainty"              ,Folder),  100,    0.,    2.);
    Hist->fD0            = new TH1F("d0"          ,Form("%s: track d0"                             ,Folder),  200, -200.,  200.);
    Hist->fDP            = new TH1F("dP"          ,Form("%s: track p_reco - p_mc"                  ,Folder),  400,  -20.,   20.);
    Hist->fDPvsP         = new TH2F("dPvsP"       ,Form("%s: track p_reco - p_mc"                  ,Folder),  20,   80., 120., 100, -5., 5.);
    Hist->fDPvsNH        = new TH2F("dPvsNH"      ,Form("%s: track p_reco - p_mc"                  ,Folder),  20,   10.,  70., 100, -5., 5.);
    Hist->fDPCorr        = new TH1F("dPCorr"      ,Form("%s: track p_reco - p_mc"                  ,Folder),  400,  -20.,   20.);
    Hist->fDPCenter      = new TH1F("dPCenter"    ,Form("%s: track p_reco - p_mc"                  ,Folder),  400,  -20.,   20.);
    Hist->fChi2NDof      = new TH1F("chi2NDof"    ,Form("%s: track chi2/ndof"                      ,Folder),  200,    0.,   10.);
    Hist->fFitCons[0]    = new TH1F("fitCons"     ,Form("%s: track p(chi2,ndof)"                   ,Folder),  200,    0.,    1.);
    Hist->fFitCons[1]    = new TH1F("fitCons_log" ,Form("%s: track log10(p(chi2,ndof))"            ,Folder),  200,  -10.,    0.);
    Hist->fFitMomErr     = new TH1F("fitMomErr"   ,Form("%s: track momentum uncertainty"           ,Folder),  200,    0.,    5.);
    Hist->fTanDip        = new TH1F("tanDip"      ,Form("%s: track tanDip"                         ,Folder),  200,    0.,    2.);
    Hist->fTanDipWide    = new TH1F("tanDip_wide" ,Form("%s: track tanDip"                         ,Folder),  300,    0.,    6.);
    Hist->fCosTheta      = new TH1F("cosTheta"    ,Form("%s: track cos(#theta)"                    ,Folder),  200,   -1.,    1.);
    Hist->fRadius        = new TH1F("radius"      ,Form("%s: track radius"                         ,Folder), 1000,    0., 1000.);
    Hist->fRMax          = new TH1F("rMax"        ,Form("%s: track rMax"                           ,Folder), 2000,    0., 2000.);
    Hist->fNActive       = new TH1F("nActive"     ,Form("%s: nHits used in fit"                    ,Folder),  150,    0.,  150.);
    Hist->fNActiveFrac   = new TH1F("nActiveFrac" ,Form("%s: nHits used in fit/nHits"              ,Folder),  100,    0.,    1.);
    Hist->fTrkQual[0]    = new TH1F("trkQual"     ,Form("%s: track MVA score"                      ,Folder),  200,   -1.,    1.);
    Hist->fTrkQual[1]    = new TH1F("trkQual_1"   ,Form("%s: track MVA score"                      ,Folder),  200,   -1.,    1.);
    Hist->fPID[0]        = new TH1F("pid"         ,Form("%s: PID MVA score"                        ,Folder),  200,   -1.,    1.);
    Hist->fPID[1]        = new TH1F("pid_1"       ,Form("%s: PID MVA score"                        ,Folder),  200,   -1.,    1.);
    Hist->fPID[2]        = new TH1F("trkpid"      ,Form("%s: TrkPID MVA score"                     ,Folder),  200,   -1.,    1.);
    Hist->fPID[3]        = new TH1F("alttrkpid"   ,Form("%s: Local AltTrkPID MVA score"            ,Folder),  200,   -1.,    1.);
    Hist->fCosmicID      = new TH1F("cosmic_id"   ,Form("%s: Cosmic MVA score"                     ,Folder),  200,   -1.,    1.);
    Hist->fClusterE      = new TH1F("clusterE"    ,Form("%s: track's cluster energy"               ,Folder),  600,    0.,  300.);
    Hist->fClusterDisk   = new TH1D("clusterDisk" ,Form("%s: track's cluster energy"               ,Folder),   3,   -1.,    2.);
    Hist->fDt            = new TH1F("dt"          ,Form("%s: track - cluster time"                 ,Folder),  200,  -10.,   10.);
    Hist->fEp            = new TH1F("ep"          ,Form("%s: cluster E / track P"                  ,Folder),  200,    0.,    2.);
    Hist->fTZSlope       = new TH1F("tzslope"     ,Form("%s: TZ slope"                             ,Folder),  200,  -0.1,   0.1);
    Hist->fTZSlopeSig    = new TH1F("tzslopesig"  ,Form("%s: TZ slope significance"                ,Folder),  200, -10.,   10.);
    Hist->fTTSlope       = new TH1F("ttslope"     ,Form("%s: dt_{hit} vs dt_{trk} slope"           ,Folder),  150,  -2.,    4.);
    Hist->fTZSlopeRatio  = new TH1F("tzsloperatio",Form("%s: TZ slope / expected slope"            ,Folder),  200, -10.,   10.);
    Hist->fBestAlg       = new TH1F("bestAlg"     ,Form("%s: Best fit algorithm"                   ,Folder),   10,    0.,   10.);
    Hist->fAlgMask       = new TH1F("algMask"     ,Form("%s: Algorithm mask"                       ,Folder),   10,    0.,   10.);
    Hist->fSTBoundary    = new TH1F("st_boundary" ,Form("%s: Stopping target boundary"             ,Folder),   2,    0.,    2.);
    Hist->fSTInters      = new TH1F("st_inters"   ,Form("%s: Stopping target intersections"        ,Folder),  30,    0.,   30.);
    Hist->fIPAInters     = new TH1F("ipa_inters"  ,Form("%s: IPA intersections"                    ,Folder),  10,    0.,   10.);
    Hist->fOPAInters     = new TH1F("opa_inters"  ,Form("%s: OPA intersections"                    ,Folder),  10,    0.,   10.);
    Hist->fTSDARadius    = new TH1F("tsda_r"      ,Form("%s: TSDA intersection radius (-1: none)"  ,Folder),  82,  -20.,  800.);
    Hist->fTSDAP         = new TH1F("tsda_p"      ,Form("%s: p at the TSDA plane"                  ,Folder), 150,    0.,  300.);
    Hist->fTSDAPT        = new TH1F("tsda_pt"     ,Form("%s: p_{T} at the TSDA plane"              ,Folder), 150,    0.,  150.);
    Hist->fTSDACos       = new TH1F("tsda_cos"    ,Form("%s: cos(#theta) at the TSDA plane"        ,Folder), 100,   -1.,    1.);
    Hist->fTSDAPR        = new TH1F("tsda_pr"     ,Form("%s: radial p at the TSDA plane"           ,Folder), 120, -120.,  120.);
    Hist->fTSDADt        = new TH1F("tsda_dt"     ,Form("%s: t(TSDA) - t(tracker front)"           ,Folder), 100, -100.,    0.);
    Hist->fTSDADp        = new TH1F("tsda_dp"     ,Form("%s: p(TSDA) - p(tracker front)"           ,Folder), 100,  -10.,   10.);
    Hist->fTSDAInBounds  = new TH1F("tsda_inbounds",Form("%s: TSDA intersection in the TSdA bounds",Folder),   2,    0.,    2.);
    Hist->fTSDARvsCos    = new TH2F("tsda_r_vs_cos",Form("%s: TSDA radius vs cos(#theta) at the TSDA plane",Folder), 50, -1., 1., 40, 0., 800.);
    Hist->fTSDARvsPR     = new TH2F("tsda_r_vs_pr",Form("%s: TSDA radius vs radial p at the TSDA plane",Folder), 60, -120., 120., 40, 0., 800.);
    Hist->fTrackID       = new TH1F("track_id"    ,Form("%s: Track ID bits"                        ,Folder),   35,    0.,   35.);
    Hist->fExlTrackID    = new TH1F("track_exl_id",Form("%s: Track ID bits for exclusive rejection",Folder),   35,    0.,   35.);

    // Initialize bin labels for the Track ID histograms
    Hist->fTrackID   ->GetXaxis()->SetBinLabel(1, "Passed");
    Hist->fExlTrackID->GetXaxis()->SetBinLabel(1, "Passed");
    int current_bin = 2;
    for(int bit = 0; bit <= Hist->fTrackID->GetNbinsX(); ++bit) {
      TString name(TrackIDBitName(bit));
      if(name.BeginsWith("Unknown")) continue;
      Hist->fTrackID   ->GetXaxis()->SetBinLabel(current_bin, name.Data());
      Hist->fExlTrackID->GetXaxis()->SetBinLabel(current_bin, name.Data());
      ++current_bin;
    }

    // Matched CRV cluster info
    Hist->fCRVDeltaT       = new TH1F("crv_deltat"       ,Form("%s: Track t_{0} - CRV t_{0}"                     ,Folder), 200, -250., 250.);
    Hist->fCRVDeltaTCRV    = new TH1F("crv_deltat_crv"   ,Form("%s: Track t_{0} - CRV t_{0}"                     ,Folder), 200, -250., 500.);
    Hist->fCRVDeltaTST     = new TH1F("crv_deltat_st"    ,Form("%s: Track t_{0} - CRV through ST t_{0}"          ,Folder), 200, -250., 250.);
    Hist->fCRVDeltaTCalo   = new TH1F("crv_deltat_calo"  ,Form("%s: Track t_{0} - CRV through Calo t_{0}"        ,Folder), 200, -250., 250.);
    Hist->fCRVDeltaTExtrap = new TH1F("crv_deltat_extrap",Form("%s: Track t_{0} - CRV through Extrapolated t_{0}",Folder), 200, -250., 250.);
    Hist->fCRVMinDeltaT    = new TH1F("crv_min_deltat"   ,Form("%s: Min #Deltat_{0} for ST and Calo paths"       ,Folder), 200, -250., 250.);
    Hist->fCRVXZ           = new TH2F("crv_x_vs_z"       ,Form("%s: CRV X vs Z"                                  ,Folder), 250, -5000, 20000, 200, -10000, 10000);
    Hist->fCRVYZ           = new TH2F("crv_y_vs_z"       ,Form("%s: CRV Y vs Z"                                  ,Folder), 250, -5000, 20000, 200,      0,  4000);
    Hist->fCRVdTZ          = new TH2F("crv_dt_vs_z"      ,Form("%s: #Deltat vs CRV Z"                            ,Folder), 250, -5000, 20000, 200,   -200,   200);
    Hist->fCRVdTZCRV       = new TH2F("crv_dtcrv_vs_z"   ,Form("%s: #Deltat(CRV) vs CRV Z"                       ,Folder), 250, -5000, 20000, 200,   -200,   200);
    Hist->fCRVdTZExtrap    = new TH2F("crv_dtextrap_vs_z",Form("%s: #Deltat(Extrapolation) vs CRV Z"             ,Folder), 250, -5000, 20000, 200,   -200,   200);
    Hist->fCRVExtrapZ      = new TH1F("crv_extrap_z"     ,Form("%s: Extrapolation Z"                             ,Folder), 200,    0., 15000.);

    // Matched upstream track info
    Hist->fUpstreamDt      = new TH1F("us_dt"    ,Form("%s: Upstream track #Deltat_{0}"          ,Folder), 150,  -50.,  250.);
    Hist->fUpstreamDp      = new TH1F("us_dp"    ,Form("%s: Upstream track #Deltap"              ,Folder), 100,  -10.,    5.);
    Hist->fUpstreamMCDp    = new TH1F("us_MC_dp" ,Form("%s: Upstream MC #Deltap"                 ,Folder), 100,  -10.,    5.);
    Hist->fUpstreamMCDt    = new TH1F("us_MC_dt" ,Form("%s: Upstream MC #Deltat_{0}"             ,Folder), 100,  -50.,  250.);
    Hist->fUpstreamMCTraj  = new TH1F("us_MC_dir",Form("%s: Upstream MC trajectory"              ,Folder), 3,    -1.5,   1.5);

    // MC truth
    Hist->fMCPFront      = new TH1F("MC_PFront",Form("%s: MC track P(tracker front)"         ,Folder), 600, -300.,  300.);
    Hist->fMCPStOut      = new TH1F("MC_PSTOut",Form("%s: MC track P(ST exit)"               ,Folder), 600, -300.,  300.);
    Hist->fMCGenE        = new TH1F("MC_GenE"  ,Form("%s: MC generated energy"               ,Folder), 400,    0.,  200.);
    Hist->fMCPSig        = new TH1F("MC_PSig"  ,Form("%s: MC P(front) error / uncertainty"   ,Folder), 400,  -20.,   20.);
    Hist->fMCPdg[0]      = new TH1F("MC_PDG_0",Form("%s: MC Particle PDG code"               ,Folder),  40,  -20.,   20.);
    Hist->fMCPdg[1]      = new TH1F("MC_PDG_1",Form("%s: MC Particle |PDG code|"             ,Folder), 220,    0., 2200.);
    Hist->fMCStrawHits   = new TH1F("MC_strawhits",Form("%s: MC Particle N(straw hits)"      ,Folder), 100,    0.,  100.);
    Hist->fMCGoodHits    = new TH1F("MC_goodhits",Form("%s: MC Particle N(good hits)"        ,Folder), 100,    0.,  100.);
    Hist->fMCTrajectory  = new TH1F("MC_trajectory",Form("%s: MC track p_{z} trajectory"     ,Folder),   3,  -1.5,   1.5);
    Hist->fMCSimProc     = new TH1F("MC_simProc",Form("%s: MC Sim process code"              ,Folder), 200,  -0.5, 199.5);
    Hist->fMCPCenterDiff = new TH1F("MC_PCenterDiff",Form("%s: MC track P(tracker center) - P(tracker front)",Folder), 400, -20., 20.);
    Hist->fMCPStDiff     = new TH1F("MC_PSTDiff",Form("%s: MC track P(ST exit) - P(tracker front)",Folder), 400, -20., 20.);
    Hist->fMCPStDiffDiff = new TH1F("MC_PSTDiffDiff",Form("%s: Reco - MC track (P(ST exit) - P(Tracker front))",Folder), 100, -5., 5.);
    Hist->fMCApproxPStDiffDiff = new TH1F("MC_ApproxPSTDiffDiff",Form("%s: Reco - MC track (P(ST exit) - P(Tracker front))",Folder), 100, -5., 5.);
    Hist->fMCPGenEDiff   = new TH1F("MC_PGenEDiff",Form("%s: P(front of tracker) - Gen(energy)",Folder), 500, -10., 5.);
  }


  //------------------------------------------------------------------------------------
  // Book the time cluster histograms
  void Mu2eEvtAna::BookTimeClusterHist(TimeClusterHist_t* Hist, const char* Folder) {
    if(!Hist) throw std::runtime_error("Attempting to book histograms in a null TimeClusterHist_t\n");
    Hist->fNHits      = new TH1F("nhits"     , Form("%s: N(combo hits)"    , Folder), 100,    0.,  200.);
    Hist->fNStrawHits = new TH1F("nstrawhits", Form("%s: N(straw hits)"    , Folder), 100,    0.,  200.);
    Hist->fT0         = new TH1F("t0"        , Form("%s: T0 (ns)"          , Folder), 200,    0., 2000.);
    Hist->fX          = new TH1F("x"         , Form("%s: x (mm)"           , Folder), 100,-1000., 1000.);
    Hist->fY          = new TH1F("y"         , Form("%s: y (mm)"           , Folder), 100,-1000., 1000.);
    Hist->fZ          = new TH1F("z"         , Form("%s: z (mm)"           , Folder), 100,-5000., 5000.);
    Hist->fR          = new TH1F("r"         , Form("%s: r (mm)"           , Folder), 100,    0., 1000.);
    Hist->fAvgEDep    = new TH1F("avgedep"   , Form("%s: Average hit E(dep)",Folder), 100,    0., 0.005);
    Hist->fECalo      = new TH1F("ecalo"     , Form("%s: E(calo) (MeV)"    , Folder), 100,    0.,  200.);
    Hist->fTCalo      = new TH1F("tcalo"     , Form("%s: T(calo) (ns)"     , Folder), 200,    0., 2000.);
    Hist->fHasCalo    = new TH1F("hascalo"   , Form("%s: Has calo cluster?", Folder),   2,    0.,    2.);
    // Combo hit information: only filled if the job stored this collection's hit list
    Hist->fHasHits     = new TH1F("hashits"    , Form("%s: Hit list stored?"  , Folder),   2,    0.,    2.);
    Hist->fNComboHits  = new TH1F("ncombohits" , Form("%s: N(stored combo hits)", Folder),100,   0.,  200.);
    Hist->fNHitsAboveZ = new TH1F("nhitsabovez", Form("%s: N(hits above z threshold)", Folder), 50, 0., 50.);
    Hist->fHitZ        = new TH1F("hitz"       , Form("%s: Hit z (mm)"        , Folder), 100,-2000., 2000.);
    Hist->fHitR        = new TH1F("hitr"       , Form("%s: Hit r (mm)"        , Folder), 100,    0., 1000.);
    Hist->fHitTime     = new TH1F("hittime"    , Form("%s: Hit time (ns)"     , Folder), 200,    0., 2000.);
    Hist->fHitEDep     = new TH1F("hitedep"    , Form("%s: Hit E(dep) (MeV)"  , Folder), 100,    0.,    0.01);
  }

  //------------------------------------------------------------------------------------
  // Book the line seed histograms
  void Mu2eEvtAna::BookLineSeedHist(LineSeedHist_t* Hist, const char* Folder) {
    if(!Hist) throw std::runtime_error("Attempting to book histograms in a null LineSeedHist_t\n");
    Hist->fStatus         = new TH1F("status"        , Form("%s: TrkFitFlag status"  , Folder),  10,   -2.,    8.);
    Hist->fNHits          = new TH1F("nhits"         , Form("%s: N(combo hits)"      , Folder), 100,    0.,  200.);
    Hist->fNStrawHits     = new TH1F("nstrawhits"    , Form("%s: N(straw hits)"      , Folder), 100,    0.,  200.);
    Hist->fT0             = new TH1F("t0"            , Form("%s: T0 (ns)"            , Folder), 200,    0., 2000.);
    Hist->fEDep           = new TH1F("edep"          , Form("%s: E(dep) (MeV)"       , Folder), 100,    0.,    0.01);
    Hist->fD0             = new TH1F("d0"            , Form("%s: d_{0} (mm)"         , Folder), 100,-1000., 1000.);
    Hist->fPhi0           = new TH1F("phi0"          , Form("%s: #phi_{0}"           , Folder), 100,   -4.,    4.);
    Hist->fZ0             = new TH1F("z0"            , Form("%s: z_{0} (mm)"         , Folder), 100,-5000., 5000.);
    Hist->fCos            = new TH1F("cos"           , Form("%s: cos(#theta)"        , Folder), 100,   -1.,    1.);
    Hist->fA0             = new TH1F("A0"            , Form("%s: Fit parameter A0"   , Folder), 100,-2000., 2000.);
    Hist->fB0             = new TH1F("B0"            , Form("%s: Fit parameter B0"   , Folder), 100,-8000., 8000.);
    Hist->fA1             = new TH1F("A1"            , Form("%s: Fit parameter A1"   , Folder), 100,  -10.,   10.);
    Hist->fB1             = new TH1F("B1"            , Form("%s: Fit parameter B1"   , Folder), 100,  -60.,   60.);
    Hist->fECalo          = new TH1F("ecalo"         , Form("%s: E(calo) (MeV)"      , Folder), 100,    0.,  200.);
    Hist->fTCalo          = new TH1F("tcalo"         , Form("%s: T(calo) (ns)"       , Folder), 200,    0., 2000.);
    Hist->fHasCalo        = new TH1F("hascalo"       , Form("%s: Has calo cluster?"  , Folder),   2,    0.,    2.);
    Hist->fMatchedTrackDt = new TH1F("matchedtrackdt", Form("%s: T0(seed) - T0(track) (ns)", Folder), 200, -200., 200.);
    Hist->fMatchedTrackDD0= new TH1F("matchedtrackdd0",Form("%s: d0(seed) - d0(track) (mm)", Folder), 200, -200., 200.);
    Hist->fMatchedTCDt    = new TH1F("matchedtcdt"   , Form("%s: T0(seed) - T0(time cluster) (ns)", Folder), 200, -200., 200.);
    // Combo hit information: only filled if the job stored this collection's hit list
    Hist->fHasHits        = new TH1F("hashits"       , Form("%s: Hit list stored?"   , Folder),   2,    0.,    2.);
    Hist->fNComboHits     = new TH1F("ncombohits"    , Form("%s: N(stored combo hits)", Folder),100,    0.,  200.);
    Hist->fHitZ           = new TH1F("hitz"          , Form("%s: Hit z (mm)"         , Folder), 100,-2000., 2000.);
    Hist->fHitR           = new TH1F("hitr"          , Form("%s: Hit r (mm)"         , Folder), 100,    0., 1000.);
    Hist->fHitTime        = new TH1F("hittime"       , Form("%s: Hit time (ns)"      , Folder), 200,    0., 2000.);
    Hist->fHitEDep        = new TH1F("hitedep"       , Form("%s: Hit E(dep) (MeV)"   , Folder), 100,    0.,    0.01);
  }

  //-----------------------------------------------------------------------------
  void Mu2eEvtAna::BookCaloClusterHist(CaloClusterHist_t* Hist, const char* Folder) {
    Hist->fDiskID           = new TH1D("disk_id"       ,Form("%s: Disk ID"                       ,Folder), 2   , 0   , 2    );
    Hist->fEnergy           = new TH1F("energy"        ,Form("%s: Cluster Energy"                ,Folder), 500 , 0   , 250  );
    Hist->fT0               = new TH1F("t0"            ,Form("%s: cluster T0"                    ,Folder), 200 , 0   , 2000 );
    Hist->fX                = new TH1F("x"             ,Form("%s: cluster X"                     ,Folder), 200 ,-1000 , 1000 );
    Hist->fY                = new TH1F("y"             ,Form("%s: cluster Y"                     ,Folder), 200 ,-1000 , 1000 );
    Hist->fR                = new TH1F("r"             ,Form("%s: cluster Radius"                ,Folder), 100 , 300 , 800  );
    Hist->fNCr0             = new TH1F("ncr0"          ,Form("%s: cluster NCR[0]"                ,Folder), 100 , 0   , 100  );
    Hist->fFrE1             = new TH1F("fre1"          ,Form("%s: E1/Etot"                       ,Folder), 220 , 0   , 1.1  );
    Hist->fFrE2             = new TH1F("fre2"          ,Form("%s: (E1+E2)/Etot"                  ,Folder), 220 , 0   , 1.1  );
    Hist->fTVar             = new TH1F("time_var"      ,Form("%s: T(variance)"                   ,Folder), 200 , 0   , 10.  );
    Hist->fTMeanDiff        = new TH1F("time_mean_diff",Form("%s: T(mean) - T_{0}"               ,Folder), 200 , -5. , 5.   );
    Hist->fTVarWt           = new TH1F("time_var_wt"      ,Form("%s: weighted T(variance)"       ,Folder), 200 , 0   , 10.  );
    Hist->fTMeanDiffWt      = new TH1F("time_mean_diff_wt",Form("%s: weighted T(mean) - T_{0}"   ,Folder), 200 , -5. , 5.   );
    Hist->fMaxHitExtent     = new TH1F("max_hit_extent",Form("%s: Max hit extent"                ,Folder), 200 , 0.  , 400  );
    Hist->fMaxHitR          = new TH1F("max_hit_r"     ,Form("%s: Max hit R"                     ,Folder), 100 , 300 , 700  );
    Hist->fE9OverE          = new TH1F("e9_over_e"     ,Form("%s: E(3x3)/E"                      ,Folder), 220 , 0   , 1.1  );
    Hist->fE25OverE         = new TH1F("e25_over_e"    ,Form("%s: E(5x5)/E"                      ,Folder), 220 , 0   , 1.1  );
    Hist->fRingEOverE       = new TH1F("ring_e_over_e" ,Form("%s: E(ring)/E"                     ,Folder), 220 , 0   , 1.1  );
    Hist->fRingEOverE1      = new TH1F("ring_e_over_e1",Form("%s: E(ring)/E1"                    ,Folder), 200 , 0   , 3.0  );
    Hist->fOutRingE         = new TH1F("out_ring_e"    ,Form("%s: E(out ring)"                   ,Folder), 200 , 0   , 200  );
    Hist->fOutRingEOverE    = new TH1F("out_ring_e_over_e",Form("%s: E(out ring)/E"              ,Folder), 200 , 0   , 1.1  );
    Hist->fSecondMoment     = new TH1F("second_moment"  ,Form("%s: Second moment"                ,Folder), 200 , 0   , 1.e4 );
    Hist->fNCoreCrystals    = new TH1F("n_core_crystals",Form("%s: N(core crystals)"             ,Folder), 20  , 0.  , 20.  );
    Hist->fCoreEnergy       = new TH1F("core_energy"   ,Form("%s: Core Energy"                   ,Folder), 200 , 0.  , 150. );
    Hist->fCoreEnergyFrac   = new TH1F("core_energy_frac",Form("%s: Core Energy/Energy"          ,Folder), 200 , 0.  , 1.1  );
    Hist->fMCSimEDep        = new TH1F("MC_sim_edep"   ,Form("%s: MC Sim E(dep)"                 ,Folder), 250 , 0   , 250  );
    Hist->fMCSimMomIn       = new TH1F("MC_sim_mom_in" ,Form("%s: MC Sim mom(in)"                ,Folder), 250 , 0   , 250  );
    Hist->fMCSimEStart      = new TH1F("MC_sim_estart" ,Form("%s: MC Sim E(start)"               ,Folder), 250 , 0   , 250  );
    Hist->fMCSimPdg         = new TH1F("MC_sim_pdg"    ,Form("%s: MC Sim PDG ID"                 ,Folder), 200 ,-100 , 100  );
    Hist->fMCEDep           = new TH1F("MC_edep"       ,Form("%s: MC E(dep)"                     ,Folder), 250 , 0   , 250  );
    Hist->fMCTime           = new TH1F("MC_time"       ,Form("%s: MC time"                       ,Folder), 200 , 0   , 2000 );
    Hist->fMC_dE            = new TH1F("MC_dE"         ,Form("%s: MC #DeltaE"                    ,Folder), 200 ,-20  , 20   );
    Hist->fMC_dt            = new TH1F("MC_dt"         ,Form("%s: MC #Deltat"                    ,Folder), 200 ,-5   , 5    );
    Hist->fMC_dGenE         = new TH1F("MC_d_gen_e"    ,Form("%s: Reco E - Gen E"                ,Folder), 200 ,-40  , 20   );
    Hist->fMCGenE           = new TH1F("MC_gen_e"      ,Form("%s: Gen E"                         ,Folder), 200 , 0   , 200  );
    Hist->fMCEvsE           = new TH2F("MC_e_vs_e"     ,Form("%s: MC E vs. E;MC E;Reco E"        ,Folder), 150 , 0   , 150 , 150 , 0   , 150 );
    Hist->fMCGenEvsE        = new TH2F("MC_gen_e_vs_e" ,Form("%s: Gen E vs. E;Gen E;Reco E"      ,Folder), 150 , 0   , 150 , 150 , 0   , 150 );
    Hist->fMCSimPdgName     = new TH1F("MC_sim_pdg_name",Form("%s: MC Sim Name"                  ,Folder), 20  , 0   , 20   );

    // // Initialize the bin labels
    // vector<int> pdgs = {11, 13, 22, 2212, 2112, 211};
    // for(auto pdg : pdgs)
    //   Hist->fMCSimPdgName->Fill(NameFromPDG(pdg).Data(), 0.);
  }

  //------------------------------------------------------------------------------------
  // Initialize the histograms for a CRV cluster selection
  void Mu2eEvtAna::BookCRVHist(CRVHist_t* Hist, const char* Folder) {
    if(!Hist) {
      throw std::runtime_error("Attempting to book histograms in a null CRVHist_t\n");
    }

    Hist->fSector                  = new TH1F("sector"     ,Form("%s: CRV sector"      ,Folder),  30,   0,    30);
    Hist->fFirstBar                = new TH1F("fbar"       ,Form("%s: first pulse bar#",Folder), 600,   0,  6000);
    Hist->fNPulses                 = new TH1F("npulses"    ,Form("%s: N(pulses)"       ,Folder), 100,   0,   100);
    Hist->fNPe                     = new TH1F("npe"        ,Form("%s: N(PE)"           ,Folder), 500,   0,  5000);
    Hist->fNPePP                   = new TH1F("npepp"      ,Form("%s: N(PE) per pulse" ,Folder), 500,   0,   500);
    Hist->fStartTime               = new TH1F("tstart"     ,Form("%s: start time, ns"  ,Folder), 400,   0,  2000);
    Hist->fEndTime                 = new TH1F("tend"       ,Form("%s: end time, ns"    ,Folder), 400,   0,  2000);
    Hist->fWidth                   = new TH1F("wwidth"     ,Form("%s: width, ns"       ,Folder), 200,   0,  200);
    Hist->fXVsZ                    = new TH2F("x_vs_z"     ,Form("%s: X vs Z"          ,Folder), 250,   -5000,20000,200,-10000,10000);
    Hist->fYVsZ                    = new TH2F("y_vs_z"     ,Form("%s: Y vs Z"          ,Folder), 250,   -5000,20000,200,     0,4000);
    Hist->fCorrTime                = new TH1F("correctedtime",Form("%s: corrected time",Folder), 400,0,2000);
    Hist->fCorrTimeProp            = new TH1F("time_prop",Form("%s: time at CRV",Folder), 400,0,2000);
    Hist->fCorrTimeToF             = new TH1F("tof",Form("%s: time of flight from CRV",Folder), 100,0,200);
    Hist->fApproxTimeST            = new TH1F("apprx_t_st",Form("%s: time at ST center",Folder), 400,0,2000);
    Hist->fApproxTimeCalo          = new TH1F("apprx_t_calo",Form("%s: time at Calo center",Folder), 400,0,2000);
    Hist->fApproxTimeExtrap        = new TH1F("apprx_t_extrap",Form("%s: time at Extrapolation",Folder), 400,0,2000);
    Hist->fApproxTimeSTToFront     = new TH1F("apprx_t_st_front",Form("%s: time at Trk front from ST center",Folder), 400,0,2000);
    Hist->fApproxTimeCaloToFront   = new TH1F("apprx_t_calo_front",Form("%s: time at Trk front from Calo center",Folder), 400,0,2000);
    Hist->fApproxTimeExtrapToFront = new TH1F("apprx_t_extrap_front",Form("%s: time at Trk front from extrapolation",Folder), 400,0,2000);
    Hist->fBarsOneEnd              = new TH1F("barsoneend" ,Form("%s: one ended bars"  ,Folder),  20,    0,  20);
    Hist->fCrvPropdT               = new TH1F("crvpropdt"  ,Form("%s: dT between CorrPropTime and StartTime",Folder),200, -50, 50);
    Hist->fNSectors                = new TH1F("nsectors"   ,Form("%s: Number of sectors in a CRV Cluster",Folder),20, 0, 20);
    Hist->fNDiffLSectors           = new TH1F("ndifflsectors",Form("%s: Number of sectors in a CRV Cluster with different lengths",Folder),20, 0, 20);
    Hist->fBarsTwoEnd              = new TH1F("barstwoend" ,Form("%s: two ended bars"  ,Folder),  20,    0,  20);
    Hist->fStubSlope               = new TH1F("stub_slope" ,Form("%s: local stub slope"  ,Folder),  200,    -5,  5);
    Hist->fStubSlopeChi2           = new TH1F("stub_slope_chi2" ,Form("%s: stub slope chi2"  ,Folder),  200,    0,  20);
    Hist->fStubSlopeDelta          = new TH1F("stub_slope_delta",Form("%s: delta local stub slope - MC stub slope; slope_local - slope_MC"  ,Folder),  200,    -5,  5);
    Hist->fStubQN                  = new TH1F("stub_qn"    ,Form("%s: stub qn: # of points in localXY"  ,Folder),  10,    0,  10);
    Hist->fStubSlopeMCProduct      = new TH1F("stub_slope_prod",Form("%s: stub slope product: reco slope * MC slope"  ,Folder),  200,    -10,  10);
    Hist->fMCTime                  = new TH1F("MC_time",Form("%s: MC cluster time;time (ns)",Folder), 200, 0., 2000.);
    Hist->fMCdT[0]                 = new TH1F("MC_dt",Form("%s: Reco - MC cluster time;#Deltat (ns)",Folder), 200, -200., 200.);
    Hist->fMCdT[1]                 = new TH1F("MC_dtCorr",Form("%s: Corrected Reco - MC cluster time;#Deltat (ns)",Folder), 200, -200., 200.);
  }

  //------------------------------------------------------------------------------------
  // Initialize an output sparse tree
  void Mu2eEvtAna::BookTree(Tree_t* Tree, const char* Folder) {
    if(!Tree) {
      throw std::runtime_error("Attempting to book tree in a null Tree_t\n");
    }
    Tree->tree = new TTree("tree", "Mu2eEvtAna sparse tree");
    Tree->tree->Branch("run"                    , &Tree->run                     );
    Tree->tree->Branch("subrun"                 , &Tree->subrun                  );
    Tree->tree->Branch("event"                  , &Tree->event                   );
    Tree->tree->Branch("weight"                 , &Tree->weight                  );
    Tree->tree->Branch("train"                  , &Tree->train                   );
    Tree->tree->Branch("trk_p"                  , &Tree->trk_p                   );
    Tree->tree->Branch("trk_t0"                 , &Tree->trk_t0                  );
    Tree->tree->Branch("trk_d0"                 , &Tree->trk_d0                  );
    Tree->tree->Branch("trk_tandip"             , &Tree->trk_tandip              );
    Tree->tree->Branch("trk_cos"                , &Tree->trk_cos                 );
    Tree->tree->Branch("trk_cluster"            , &Tree->trk_cluster             );
    Tree->tree->Branch("trk_ep"                 , &Tree->trk_ep                  );
    Tree->tree->Branch("trk_dt"                 , &Tree->trk_dt                  );
    Tree->tree->Branch("trk_rmax"               , &Tree->trk_rmax                );
    Tree->tree->Branch("trk_nactive"            , &Tree->trk_nactive             );
    Tree->tree->Branch("trk_active_ratio"       , &Tree->trk_active_ratio        );
    Tree->tree->Branch("trk_null_ratio"         , &Tree->trk_null_ratio          );
    Tree->tree->Branch("trk_active_mat_ratio"   , &Tree->trk_active_mat_ratio    );
    Tree->tree->Branch("trk_fitcon"             , &Tree->trk_fitcon              );
    Tree->tree->Branch("trk_logfitcon"          , &Tree->trk_logfitcon           );
    Tree->tree->Branch("trk_momerr"             , &Tree->trk_momerr              );
    Tree->tree->Branch("trk_t0err"              , &Tree->trk_t0err               );
    Tree->tree->Branch("trk_tzslope"            , &Tree->trk_tzslope             );
    Tree->tree->Branch("trk_tzslope_sig"        , &Tree->trk_tzslope_sig         );
    Tree->tree->Branch("trk_tzslope_ratio"      , &Tree->trk_tzslope_ratio       );
    Tree->tree->Branch("trk_ttslope"            , &Tree->trk_ttslope             );
    Tree->tree->Branch("trk_ttslope_unc"        , &Tree->trk_ttslope_unc         );
    Tree->tree->Branch("trk_pexit_diff"         , &Tree->trk_pexit_diff          );
    Tree->tree->Branch("trk_qual"               , &Tree->trk_qual                );
    Tree->tree->Branch("trk_pid"                , &Tree->trk_pid                 );
    Tree->tree->Branch("trk_trkonlypid"         , &Tree->trk_trkonlypid          );
    Tree->tree->Branch("trk_altqual"            , &Tree->trk_altqual             );
    Tree->tree->Branch("trk_altpid"             , &Tree->trk_altpid              );
    Tree->tree->Branch("trk_cosmicid"           , &Tree->trk_cosmicid            );
    Tree->tree->Branch("trk_charge"             , &Tree->trk_charge              );
    Tree->tree->Branch("trk_nst_down"           , &Tree->trk_nst_down            );
    Tree->tree->Branch("trk_nst_up"             , &Tree->trk_nst_up              );
    Tree->tree->Branch("trk_stboundary"         , &Tree->trk_stboundary          );
    Tree->tree->Branch("trk_nipa"               , &Tree->trk_nipa                );
    Tree->tree->Branch("trk_opa"                , &Tree->trk_opa                 );
    Tree->tree->Branch("trk_ntsda"              , &Tree->trk_tsda                );
    Tree->tree->Branch("trk_tsda_r"             , &Tree->trk_tsda_r              );
    Tree->tree->Branch("trk_tsda_p"             , &Tree->trk_tsda_p              );
    Tree->tree->Branch("trk_tsda_pt"            , &Tree->trk_tsda_pt             );
    Tree->tree->Branch("trk_tsda_cos"           , &Tree->trk_tsda_cos            );
    Tree->tree->Branch("trk_tsda_pr"            , &Tree->trk_tsda_pr             );
    Tree->tree->Branch("trk_tsda_dt"            , &Tree->trk_tsda_dt             );
    Tree->tree->Branch("trk_tsda_dp"            , &Tree->trk_tsda_dp             );
    Tree->tree->Branch("trk_tsda_inbounds"      , &Tree->trk_tsda_inbounds       );
    Tree->tree->Branch("trk_mc_dp"              , &Tree->trk_mc_dp               );
    Tree->tree->Branch("trk_mc_pdg"             , &Tree->trk_mc_pdg              );
    Tree->tree->Branch("trk_id"                 , &Tree->trk_id                  );
    Tree->tree->Branch("trk_multitrk_dt"        , &Tree->trk_multitrk_dt         );
    Tree->tree->Branch("trk_upstream_dt"        , &Tree->trk_upstream_dt         );
    Tree->tree->Branch("trk_upstream_refl"      , &Tree->trk_upstream_refl       );
    Tree->tree->Branch("trk_crv_dt"             , &Tree->trk_crv_dt              );
    Tree->tree->Branch("trk_crv_raw_dt"         , &Tree->trk_crv_raw_dt          );
    Tree->tree->Branch("trk_crv_cal_dt"         , &Tree->trk_crv_cal_dt          );
    Tree->tree->Branch("trk_crv_st_dt"          , &Tree->trk_crv_st_dt           );
    Tree->tree->Branch("trk_crv_x"              , &Tree->trk_crv_x               );
    Tree->tree->Branch("trk_crv_y"              , &Tree->trk_crv_y               );
    Tree->tree->Branch("trk_crv_z"              , &Tree->trk_crv_z               );
    Tree->tree->Branch("trk_crv_sector"         , &Tree->trk_crv_sector          );
    Tree->tree->Branch("trk_crv_prior_dt"       , &Tree->trk_crv_prior_dt        );
    for(int i = 0; i < Tree_t::kNTrigPaths; ++i)
      Tree->tree->Branch((std::string("trig_") + Tree_t::kTrigPaths[i]).c_str(), &Tree->trig[i]);
  }

  //------------------------------------------------------------------------------------
  // Initialize the histogram sets
  void Mu2eEvtAna::BookHistograms(TDirectory* dir) {

    for(int ihist = 0; ihist < kMaxHists; ++ihist) {
      if(evt_hists_[ihist]) {
        const char* folder = Form("evt_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookEventHist(evt_hists_[ihist], folder);
        dir->cd();
        evt_dirs_[ihist] = subdir;
      }
      if(trk_hists_[ihist]) {
        const char* folder = Form("trk_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookTrackHist(trk_hists_[ihist], folder);
        dir->cd();
        trk_dirs_[ihist] = subdir;
      }
      if(lns_hists_[ihist]) {
        const char* folder = Form("lns_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookLineSeedHist(lns_hists_[ihist], folder);
        dir->cd();
        lns_dirs_[ihist] = subdir;
      }
      if(tcs_hists_[ihist]) {
        const char* folder = Form("tcs_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookTimeClusterHist(tcs_hists_[ihist], folder);
        dir->cd();
        tcs_dirs_[ihist] = subdir;
      }
      if(cls_hists_[ihist]) {
        const char* folder = Form("cls_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookCaloClusterHist(cls_hists_[ihist], folder);
        dir->cd();
        cls_dirs_[ihist] = subdir;
      }
      if(crv_hists_[ihist]) {
        const char* folder = Form("crv_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookCRVHist(crv_hists_[ihist], folder);
        dir->cd();
        crv_dirs_[ihist] = subdir;
      }
      if(fill_trees_ && trs_hists_[ihist]) {
        const char* folder = Form("trs_%i", ihist);
        auto subdir = dir->mkdir(folder);
        subdir->cd();
        BookTree(trs_hists_[ihist], folder);
        dir->cd();
        trs_dirs_[ihist] = subdir;
      }
    }

  }

  //------------------------------------------------------------------------------------
  // Fill the histograms for an event selection
  void Mu2eEvtAna::FillEventHist(EventHist_t* Hist) {
    if(!Hist) {
      throw std::runtime_error("Attempting to fill histograms in a null EventHist_t\n");
    }
    const double Weight(evt_.weight_);

    Hist->fNTracks   ->Fill(evt_.ntracks_   , Weight);
    Hist->fNGoodTrks ->Fill(evt_.ngoodtrks_ , Weight);
    Hist->fNDeTracks ->Fill(evt_.nde_tracks_, Weight);
    Hist->fNIDTrks   ->Fill(evt_.ntrks_id_  , Weight);
    Hist->fNDigis    ->Fill(evt_.ndigis_    , Weight);
    Hist->fNClusters ->Fill(evt_.nclusters_ , Weight);

    Hist->fInstLumi->Fill(evt_.inst_lum_, Weight);
    if (evt_.passed_apr_) { Hist->fInstLumiApr->Fill(evt_.inst_lum_, Weight); }
    if (evt_.passed_cpr_) { Hist->fInstLumiCpr->Fill(evt_.inst_lum_, Weight); }
    if (evt_.passed_apr_ || evt_.passed_cpr_) { Hist->fInstLumiAprCpr->Fill(evt_.inst_lum_, Weight); }
    Hist->fEventWeight[0]->Fill(Weight);
    Hist->fEventWeight[1]->Fill((Weight > 0.f) ? std::log10(Weight) : -1000.);
    Hist->fNAprTracks->Fill(evt_.napr_tracks_, Weight);
    Hist->fNCprTracks->Fill(evt_.ncpr_tracks_, Weight);
    Hist->fNUeTracks->Fill(evt_.nue_tracks_, Weight);
    Hist->fNDmuTracks->Fill(evt_.ndmu_tracks_, Weight);
    Hist->fNUmuTracks->Fill(evt_.numu_tracks_, Weight);
    Hist->fNAprHelices->Fill(evt_.napr_helices_, Weight);
    Hist->fNCprHelices->Fill(evt_.ncpr_helices_, Weight);
    Hist->fNHelices->Fill(evt_.noffline_helices_, Weight);
    Hist->fNCRVClusters->Fill(evt_.ncrv_clusters_, Weight);
    Hist->fNGoodCRVClusters->Fill(evt_.ngood_crvclusters_, Weight);
    // // for(int bit = 0; bit < 30; ++bit) {
    // //   if((evt_.noncrv_vetoid_ & (1 << bit)) != 0) Hist->fNonCRVVetoID->Fill(bit, Weight);
    // // }
    // // Hist->fPrimaryCode->Fill((fPrimary) ? fPrimary->CreationCode() : 0 , Weight);
    // // Hist->fPrimaryGenE->Fill((fPrimary) ? fPrimary->fStartMom.E()  : 0., Weight);
    Hist->fTrackerHits->Fill(0., Weight);
    Hist->fCaloHits->Fill(0., Weight);
    Hist->fPrimaryCode->Fill(0., Weight);
    Hist->fPrimaryGenE->Fill(0., Weight);

  }

  //------------------------------------------------------------------------------------
  // Fill the histograms for a track selection
  void Mu2eEvtAna::FillTrackHist(TrackHist_t* Hist, Track_t* Track) {
    if(!Hist) {
      throw std::runtime_error(Form("Mu2eEvtAna::%s: Attempting to fill histograms in a null TrackHist_t\n", __func__));
    }
    if(!Track) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling track histogram set with null track par\n", __func__);
      return;
    }
    auto trk = Track->track_;
    if(!trk) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling track histogram set with null track\n", __func__);
      return;
    }
    const float Weight(evt_.weight_);
    Hist->fP[0] ->Fill(Track->PFront(), Weight);
    Hist->fP[1] ->Fill(Track->PFront(), Weight);
    Hist->fPWide->Fill(Track->PFront(), Weight);
    Hist->fObs->Fill(Track->Obs(), Weight);
    Hist->fPt->Fill(Track->PTFront(), Weight);
    Hist->fPCenter[0]->Fill(Track->PMiddle()*Track->Charge(), Weight);
    Hist->fPCenter[1]->Fill(Track->PMiddle(), Weight);
    Hist->fPExit->Fill(Track->PBack(), Weight);
    Hist->fPST[0]->Fill(Track->PSTBack(), Weight);
    Hist->fPST[1]->Fill(Track->PSTBack(), Weight);
    Hist->fPSTDiff->Fill(Track->PSTBack()-Track->PFront(), Weight);
    Hist->fPExitDiff->Fill(Track->PFront()-Track->PBack(), Weight);
    Hist->fT0->Fill(Track->TFront(), Weight);
    Hist->fT0Err->Fill(Track->TErrFront(), Weight);
    Hist->fD0->Fill(Track->D0Front(), Weight);
    Hist->fDP->Fill(Track->MCDeltaPFront(), Weight);
    Hist->fChi2NDof->Fill(Track->Chi2Dof(), Weight);
    Hist->fFitCons[0]->Fill(Track->FitCon(), Weight);
    Hist->fFitCons[1]->Fill(std::log10(std::max(1.e-10f, Track->FitCon())), Weight);
    Hist->fFitMomErr->Fill(Track->MomErrFront(), Weight);
    Hist->fTanDip->Fill(Track->TanDipFront(), Weight);
    Hist->fTanDipWide->Fill(Track->TanDipFront(), Weight);
    Hist->fCosTheta->Fill(Track->CosThetaFront(), Weight);
    Hist->fRadius->Fill(Track->RadiusFront(), Weight);
    Hist->fRMax->Fill(Track->RMaxFront(), Weight);
    Hist->fNActive->Fill(Track->NActive(), Weight);
    Hist->fTrkQual[0]->Fill(Track->TrkQual(), Weight);
    Hist->fTrkQual[1]->Fill(Track->AltTrkQual(), Weight);
    Hist->fPID[0]->Fill(Track->PID(), Weight);
    Hist->fPID[1]->Fill(Track->AltPID(), Weight);
    Hist->fPID[2]->Fill(Track->TrkPID(), Weight);
    Hist->fPID[3]->Fill(Track->AltTrkPID(), Weight);
    Hist->fCosmicID->Fill(Track->CosmicID(), Weight);
    Hist->fClusterE->Fill(Track->ECluster(), Weight);
    Hist->fDt->Fill(Track->Dt(), Weight);
    Hist->fEp->Fill(Track->EPFront(), Weight);
    Hist->fTZSlope->Fill(Track->TZSlope(), Weight);
    Hist->fTZSlopeSig->Fill(Track->TZSlopeSig(), Weight);
    Hist->fTTSlope->Fill(Track->TTSlope(), Weight);
    Hist->fTZSlopeRatio->Fill(Track->TZSlopeRatio(), Weight);
    Hist->fSTBoundary->Fill(Track->STBoundary(), Weight);
    Hist->fSTInters->Fill(Track->NSTInter(), Weight);
    Hist->fOPAInters->Fill(Track->OPAInter(), Weight);
    Hist->fTSDARadius->Fill(Track->TSDARadius(), Weight);
    if(Track->TSDASeg()) {
      Hist->fTSDAP       ->Fill(Track->TSDAP()       , Weight);
      Hist->fTSDAPT      ->Fill(Track->TSDAPT()      , Weight);
      Hist->fTSDACos     ->Fill(Track->TSDACosTheta(), Weight);
      Hist->fTSDAPR      ->Fill(Track->TSDAPR()      , Weight);
      Hist->fTSDADt      ->Fill(Track->TSDADt()      , Weight);
      Hist->fTSDADp      ->Fill(Track->TSDADp()      , Weight);
      Hist->fTSDAInBounds->Fill(Track->TSDAInBounds(), Weight);
      Hist->fTSDARvsCos  ->Fill(Track->TSDACosTheta(), Track->TSDARadius(), Weight);
      Hist->fTSDARvsPR   ->Fill(Track->TSDAPR()      , Track->TSDARadius(), Weight);
    }
    Hist->fIPAInters->Fill(Track->NIPAInter(), Weight);
    // Hist->fBestAlg->Fill(Track->BestAlg(), Weight);
    // Hist->fAlgMask->Fill(Track->AlgMask(), Weight);
    const auto ID = Track->ID(hist_track_id_);
    if(ID == 0) {
      Hist->fTrackID   ->Fill("Passed", Weight);
      Hist->fExlTrackID->Fill("Passed", Weight);
    } else {
      for(int bit = 0; bit < 30; ++bit) {
        if(ID.CheckBit(bit)) {
          TString name = TrackIDBitName(bit);
          Hist->fTrackID->Fill(name.Data(), Weight);
          if(ID.CheckBitExclusive(bit)) Hist->fExlTrackID->Fill(name.Data(), Weight);
        }
      }
    }

    auto stub = Track->BestCRVStub(0);
    if(stub) {
      const float deltat_st     = Track->TFront() - stub->TimeViaSTBack();
      const float deltat_calo   = Track->TFront() - stub->TimeViaCaloFront();
      const float deltat_extrap = Track->TFront() - stub->TimeViaExtrapolation();
      const float deltat_crv    = Track->TFront() - stub->Time();
      const float min_deltat = (std::fabs(deltat_st) < std::fabs(deltat_calo)) ? deltat_st : deltat_calo;
      Hist->fCRVDeltaTCRV->Fill(deltat_crv, Weight);
      Hist->fCRVDeltaTST->Fill(deltat_st, Weight);
      Hist->fCRVDeltaTCalo->Fill(deltat_calo, Weight);
      Hist->fCRVDeltaTExtrap->Fill(deltat_extrap, Weight);
      Hist->fCRVMinDeltaT->Fill(min_deltat, Weight);
      const float x = stub->Position().x();
      const float y = stub->Position().y();
      const float z = stub->Position().z();
      Hist->fCRVXZ->Fill(z,x,Weight);
      Hist->fCRVYZ->Fill(z,y,Weight);
      const float dt = min_deltat;
      const float dt_crv = Track->TFront() - stub->Time();
      Hist->fCRVdTZ->Fill(z,dt,Weight);
      Hist->fCRVdTZCRV->Fill(z,dt_crv,Weight);
    }

    auto us_trk = Track->upstream_;
    if(us_trk) {
      Hist->fUpstreamDt->Fill(Track->TFront() - us_trk->TFront(), Weight);
      Hist->fUpstreamDp->Fill(Track->PFront() - us_trk->PFront(), Weight);
      Hist->fUpstreamMCDp->Fill(Track->MCPFront() - us_trk->MCPFront(), Weight);
      Hist->fUpstreamMCDt->Fill(Track->MCTFront() - us_trk->MCTFront(), Weight);
      Hist->fUpstreamMCTraj->Fill(us_trk->MCTrajectory(), Weight);
    }

    Hist->fMCPFront->Fill(Track->MCPFront(), Weight);
    Hist->fMCPStOut->Fill(Track->MCPSTBack(), Weight);
    Hist->fMCGenE->Fill(Track->MCGenE(), Weight);
    Hist->fMCPSig->Fill((Track->MomErrFront() > 0.) ? Track->MCDeltaPFront() / Track->MomErrFront() : -999., Weight);
    Hist->fMCPdg[0]->Fill(Track->MCPDG(), Weight);
    Hist->fMCPdg[1]->Fill(std::abs(Track->MCPDG()), Weight);
    Hist->fMCStrawHits->Fill(Track->MCHits(), Weight);
    Hist->fMCGoodHits->Fill(Track->MCActive(), Weight);
    Hist->fMCTrajectory->Fill(Track->MCTrajectory(), Weight);
    Hist->fMCSimProc->Fill(Track->MCProcess(), Weight);
  }

  //------------------------------------------------------------------------------------
  // Fill the time cluster histograms
  void Mu2eEvtAna::FillTimeClusterHist(TimeClusterHist_t* Hist, const TimeCluster_t* Cluster) {
    if(!Hist) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling time cluster histogram set with null hist par\n", __func__);
      return;
    }
    if(!Cluster || !Cluster->cluster_) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling time cluster histogram set with null time cluster\n", __func__);
      return;
    }
    Hist->fNHits     ->Fill(Cluster->NHits());
    Hist->fNStrawHits->Fill(Cluster->NStrawHits());
    Hist->fT0        ->Fill(Cluster->T0());
    Hist->fX         ->Fill(Cluster->X());
    Hist->fY         ->Fill(Cluster->Y());
    Hist->fZ         ->Fill(Cluster->Z());
    Hist->fR         ->Fill(Cluster->R());
    Hist->fAvgEDep   ->Fill(Cluster->AvgEDep());
    Hist->fECalo     ->Fill(Cluster->ECalo());
    if(Cluster->HasCalo()) Hist->fTCalo->Fill(Cluster->TCalo());
    Hist->fHasCalo   ->Fill(Cluster->HasCalo());

    // Hit-level information, only stored for some collections (timeclusters.fillHitsFor)
    Hist->fHasHits   ->Fill(Cluster->HasHits());
    if(Cluster->HasHits()) {
      Hist->fNComboHits ->Fill(Cluster->NComboHits());
      Hist->fNHitsAboveZ->Fill(Cluster->NHitsAboveZ());
      for(const auto& hit : *(Cluster->hits_)) {
        Hist->fHitZ   ->Fill(hit.pos.z());
        Hist->fHitR   ->Fill(std::sqrt(hit.pos.x()*hit.pos.x() + hit.pos.y()*hit.pos.y()));
        Hist->fHitTime->Fill(hit.time);
        Hist->fHitEDep->Fill(hit.edep);
      }
    }
  }

  //------------------------------------------------------------------------------------
  // Fill the line seed histograms
  void Mu2eEvtAna::FillLineSeedHist(LineSeedHist_t* Hist, const LineSeed_t* Seed) {
    if(!Hist) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling line seed histogram set with null hist par\n", __func__);
      return;
    }
    if(!Seed || !Seed->seed_) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling line seed histogram set with null line seed\n", __func__);
      return;
    }
    Hist->fStatus    ->Fill(Seed->Status());
    Hist->fNHits     ->Fill(Seed->NHits());
    Hist->fNStrawHits->Fill(Seed->NStrawHits());
    Hist->fT0        ->Fill(Seed->T0());
    Hist->fEDep      ->Fill(Seed->EDep());
    Hist->fD0        ->Fill(Seed->D0());
    Hist->fPhi0      ->Fill(Seed->Phi0());
    Hist->fZ0        ->Fill(Seed->Z0());
    Hist->fCos       ->Fill(Seed->Cos());
    Hist->fA0        ->Fill(Seed->A0());
    Hist->fB0        ->Fill(Seed->B0());
    Hist->fA1        ->Fill(Seed->A1());
    Hist->fB1        ->Fill(Seed->B1());
    Hist->fECalo     ->Fill(Seed->ECalo());
    if(Seed->HasCalo()) Hist->fTCalo->Fill(Seed->TCalo());
    Hist->fHasCalo   ->Fill(Seed->HasCalo());

    // Hit-level information, only stored for some collections (lineseeds.fillHitsFor)
    Hist->fHasHits   ->Fill(Seed->HasHits());
    if(Seed->HasHits()) {
      Hist->fNComboHits ->Fill(Seed->NComboHits());
      for(const auto& hit : *(Seed->hits_)) {
        Hist->fHitZ   ->Fill(hit.pos.z());
        Hist->fHitR   ->Fill(std::sqrt(hit.pos.x()*hit.pos.x() + hit.pos.y()*hit.pos.y()));
        Hist->fHitTime->Fill(hit.time);
        Hist->fHitEDep->Fill(hit.edep);
      }
    }
  }

  //-----------------------------------------------------------------------------
  void Mu2eEvtAna::FillCaloClusterHist(CaloClusterHist_t* Hist,
                                       CaloCluster_t* Cluster) {
    if(!Hist) {
      throw std::runtime_error(Form("Mu2eEvtAna::%s: Attempting to fill histograms in a null CaloClusterHist_t\n", __func__));
    }
    if(!Cluster) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling Calo cluster histogram set with null calo cluster par\n", __func__);
      return;
    }
    const auto cls = Cluster->cluster_;
    if(!cls) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling Calo cluster histogram set with null a reco cluster\n", __func__);
      return;
    }

    const float Weight(evt_.weight_);
    // const float core_energy = Par->core_energy();

    Hist->fDiskID->Fill(Cluster->DiskID(), Weight);
    Hist->fEnergy->Fill(Cluster->Energy(), Weight);
    Hist->fT0->Fill(Cluster->Time(), Weight);
    Hist->fX->Fill(Cluster->X(), Weight);
    Hist->fY->Fill(Cluster->Y(), Weight);
    Hist->fR->Fill(Cluster->R(), Weight);

    Hist->fNCr0->Fill(Cluster->NCrystals(), Weight);
    Hist->fFrE1->Fill(Cluster->E1() / Cluster->Energy(), Weight);
    Hist->fFrE2->Fill(Cluster->E2() / Cluster->Energy(), Weight);
    Hist->fTVar->Fill(Cluster->TVar(), Weight);
    Hist->fTMeanDiff->Fill(Cluster->TMean() - Cluster->Time(), Weight);
    Hist->fTVarWt->Fill(Cluster->TVar(true), Weight);
    Hist->fTMeanDiffWt->Fill(Cluster->TMean(true) - Cluster->Time(), Weight);
    Hist->fMaxHitExtent->Fill(Cluster->MaxHitExtent(), Weight);
    Hist->fMaxHitR->Fill(Cluster->MaxHitR(), Weight);
    Hist->fE9OverE->Fill(Cluster->E9() / Cluster->Energy(), Weight);
    Hist->fE25OverE->Fill(Cluster->E25() / Cluster->Energy(), Weight);
    Hist->fRingEOverE->Fill(Cluster->ERing() / Cluster->Energy(), Weight);
    Hist->fRingEOverE1->Fill(Cluster->ERing() / Cluster->E1(), Weight);
    Hist->fOutRingE->Fill(Cluster->EOutRing(), Weight);
    Hist->fOutRingEOverE->Fill(Cluster->EOutRing() / Cluster->Energy(), Weight);
    Hist->fSecondMoment->Fill(Cluster->SecondMoment(), Weight);
    // Hist->fNCoreCrystals->Fill(Par->n_core_crystals(), Weight);
    // Hist->fCoreEnergy->Fill(core_energy, Weight);
    // Hist->fCoreEnergyFrac->Fill(core_energy / energy, Weight);

    // // MC info
    const float mc_edep = Cluster->MCEDep();
    const float mc_time = Cluster->MCTime();
    // const auto sim = Par->fSim;
    // const float gen_energy = (sim) ? sim->fStartMom.E() : 0.;
    Hist->fMCSimEDep->Fill(Cluster->MCSimEDep(), Weight);
    // Hist->fMCSimMomIn->Fill(Cluster->fMCSimMomIn, Weight);
    Hist->fMCSimPdg->Fill(Cluster->MCPDG(), Weight);
    // Hist->fMCSimPdgName->Fill(NameFromPDG(Cluster->fMCSimPDG).Data(), Weight);
    // Hist->fMCSimEStart->Fill(gen_energy, Weight);
    Hist->fMCEDep->Fill(mc_edep, Weight);
    Hist->fMCTime->Fill(mc_time, Weight);
    // Hist->fMC_dE->Fill(energy - mc_edep, Weight);
    // Hist->fMC_dt->Fill(time - mc_time, Weight);
    // Hist->fMC_dGenE->Fill(energy - gen_energy, Weight);
    // Hist->fMCGenE->Fill(gen_energy, Weight);
    // Hist->fMCEvsE->Fill(mc_edep, energy, Weight);
    // Hist->fMCGenEvsE->Fill(gen_energy, energy, Weight);
  }

  //------------------------------------------------------------------------------------
  // Fill the histograms for a CRV selection
  void Mu2eEvtAna::FillCRVHist(CRVHist_t* Hist, CRVCluster_t* Stub) {
    if(!Hist) {
      throw std::runtime_error(Form("Mu2eEvtAna::%s: Attempting to fill histograms in a null CRVHist_t\n", __func__));
    }
    if(!Stub) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling CRV histogram set with null CRV cluster par\n", __func__);
      return;
    }
    auto hit = Stub->crvHit_;
    if(!hit) {
      if(verbose_ > 0) printf("Mu2eEvtAna::%s: Filling CRV cluster histogram set with null CRV hit\n", __func__);
      return;
    }
    const float Weight(evt_.weight_);
    const float x(Stub->Position().x()), y(Stub->Position().y()), z(Stub->Position().z());
    Hist->fSector                 ->Fill(Stub->SectorType()                                , Weight);
    // Hist->fFirstBar               ->Fill(Stub->fFirstBar                                   , Weight);
    // Hist->fNPulses                ->Fill(Stub->NPulses()                                   , Weight);
    Hist->fNPe                    ->Fill(Stub->PEs()                                       , Weight);
    // Hist->fNPePP                  ->Fill(Stub->fNPePP                                      , Weight);
    Hist->fStartTime              ->Fill(Stub->TimeStart()                                 , Weight);
    Hist->fEndTime                ->Fill(Stub->TimeEnd()                                   , Weight);
    // Hist->fWidth                  ->Fill(width                                                   , Weight);
    Hist->fXVsZ                   ->Fill(z,x                                                     , Weight);
    Hist->fYVsZ                   ->Fill(z,y                                                     , Weight);
    // Hist->fCorrTime               ->Fill(Stub->fCorrTime                                   , Weight);
    // Hist->fCorrTimeProp           ->Fill(Stub->fCorrTimeProp                               , Weight);
    // Hist->fCorrTimeToF            ->Fill(Stub->fCorrTimeTof                                , Weight);
    Hist->fApproxTimeST           ->Fill(Stub->TimeAtSTBack()                              , Weight);
    Hist->fApproxTimeCalo         ->Fill(Stub->TimeAtCaloFront()                           , Weight);
    Hist->fApproxTimeExtrap       ->Fill(Stub->TimeAtExtrapolation()                       , Weight);
    // Hist->fApproxTimeSTToFront    ->Fill(Stub->fApproxTimeSTToFront                        , Weight);
    // Hist->fApproxTimeCaloToFront  ->Fill(Stub->fApproxTimeCaloToFront                      , Weight);
    // Hist->fApproxTimeExtrapToFront->Fill(Stub->fApproxTimeExtrapToFront                    , Weight);
    // Hist->fBarsOneEnd             ->Fill(Stub->TotalBars-Stub[0].fTwoEndBars                , Weight);
    // Hist->fCrvPropdT              ->Fill(Stub->fCorrTimeProp - Stub->TimeStart()           , Weight);
    // Hist->fBarsTwoEnd             ->Fill(Stub->fTwoEndBars                                 , Weight);
    // Hist->fNSectors               ->Fill(Stub->fNSectors                                   , Weight);
    // Hist->fNDiffLSectors          ->Fill(Stub->fNDiffLSectors                              , Weight);
    Hist->fStubSlope              ->Fill(Stub->Slope()                                     , Weight);
    // Hist->fStubSlopeChi2          ->Fill(Stub->fStubSlopeChi2                              , Weight);
    // Hist->fStubSlopeDelta         ->Fill(Stub->fStubDYDZ - Stub[0].fStubDYDZMC             , Weight);
    // Hist->fStubQN                 ->Fill(Stub->fStubQN                                     , Weight);
    // Hist->fStubSlopeMCProduct     ->Fill(Stub->fStubSlopeMCProduct                         , Weight);
    Hist->fMCTime                 ->Fill(0., Weight);
    Hist->fMCdT[0]                ->Fill(0., Weight);
    Hist->fMCdT[1]                ->Fill(0., Weight);
  }

  //------------------------------------------------------------------------------------
  // Fill the sparse tree
  void Mu2eEvtAna::FillTree(Tree_t* Tree, Track_t* Track, CaloCluster_t* Cluster, CRVCluster_t* Stub) {
    if(!Tree || !Tree->tree) {
      throw std::runtime_error(Form("Mu2eEvtAna::%s: Attempting to fill the tree in a null CRVHist_t\n", __func__));
    }

    Tree->run = evt_.run_;
    Tree->subrun = evt_.subrun_;
    Tree->event = evt_.event_;
    Tree->weight = evt_.weight_;

    // Trigger paths (paths missing from the input are stored as not fired, with a warning on the first event)
    static bool warned_missing_trig = false;
    for(int i = 0; i < Tree_t::kNTrigPaths; ++i) {
      const char* path = Tree_t::kTrigPaths[i];
      const bool present = trigger_.trig_ && trigger_.trig_->NameToIndexMap().count(path) > 0;
      if(!present && !warned_missing_trig)
        printf("[Mu2eEvtAna::%s] Warning: trigger path %s not in the input, trig_%s is 0\n", __func__, path, path);
      Tree->trig[i] = (present && trigger_.Fired(std::string(path))) ? 1 : 0;
    }
    warned_missing_trig = true;

    if(Track) {
      Tree->trk_p = Track->PFront();
      Tree->trk_t0 = Track->TFront();
      Tree->trk_d0 = Track->D0Front();
      Tree->trk_tandip = Track->TanDipFront();
      Tree->trk_cos = Track->CosThetaFront();
      Tree->trk_fitcon = Track->FitCon();
      Tree->trk_logfitcon = (Track->FitCon() > 0.) ? log10(Track->FitCon()) : -100.f;
      Tree->trk_momerr = Track->MomErrFront();
      Tree->trk_t0err = Track->TErrMiddle();
      Tree->trk_rmax = Track->RMaxFront();
      Tree->trk_cluster = Track->ECluster();
      Tree->trk_ep = Track->EPFront();
      Tree->trk_dt = Track->Dt();
      Tree->trk_nactive = Track->NActive();
      Tree->trk_active_ratio = Track->NActive() * 1.f / Track->NHits();
      Tree->trk_null_ratio = Track->NNull() * 1.f / Track->NHits();
      Tree->trk_active_mat_ratio = Track->NMatActive() * 1.f / Track->NActive();
      Tree->trk_tzslope = Track->TZSlope();
      Tree->trk_tzslope_sig = Track->TZSlopeSig();
      Tree->trk_tzslope_ratio = Track->TZSlopeRatio();
      Tree->trk_ttslope = Track->TTSlope();
      Tree->trk_ttslope_unc = Track->TTSlopeUnc();
      Tree->trk_pexit_diff = Track->PFront() - Track->PBack();
      Tree->trk_qual = Track->TrkQual();
      Tree->trk_pid = Track->PID();
      Tree->trk_trkonlypid = Track->TrkPID();
      Tree->trk_altqual = Track->AltTrkQual();
      Tree->trk_altpid = Track->AltPID();
      Tree->trk_cosmicid = Track->CosmicID();
      Tree->trk_charge = Track->Charge();
      Tree->trk_nst_down = Track->NSTInterDown();
      Tree->trk_nst_up = Track->NSTInterUp();
      Tree->trk_stboundary = Track->STBoundary();
      Tree->trk_nipa = Track->NIPAInter();
      Tree->trk_opa = Track->OPAInter();
      Tree->trk_tsda = Track->TSDAInter();
      Tree->trk_tsda_r = Track->TSDARadius();
      Tree->trk_tsda_p = Track->TSDAP();
      Tree->trk_tsda_pt = Track->TSDAPT();
      Tree->trk_tsda_cos = Track->TSDACosTheta();
      Tree->trk_tsda_pr = Track->TSDAPR();
      Tree->trk_tsda_dt = Track->TSDADt();
      Tree->trk_tsda_dp = Track->TSDADp();
      Tree->trk_tsda_inbounds = Track->TSDAInBounds();
      Tree->trk_mc_dp = Track->MCDeltaPFront();
      Tree->trk_mc_pdg = Track->MCPDG();
      Tree->trk_id = Track->ID(hist_track_id_).ID(0xffffffff);

      // For CRV deadtime estimates
      float min_crv_time(-10000.f), min_crv_raw_time(-10000.f), min_crv_cal_time(-10000.f), min_crv_st_time(-10000.f);
      float min_crv_prior_time(-10000.f); // closest cluster before the track (raw time difference > 0)
      CRVCluster_t* raw_stub(nullptr); // cluster closest in raw time
      for(int icrv = 0; icrv < evt_.ncrv_clusters_; ++icrv) {
        CRVCluster_t* stub = &crv_clusters_[icrv];
        const float raw_dt = Track->TFront() - stub->Time();
        if(std::fabs(raw_dt) < std::fabs(min_crv_raw_time)) {
          min_crv_raw_time = raw_dt;
          raw_stub = stub;
        }
        if(raw_dt > 0.f && (min_crv_prior_time < 0.f || raw_dt < min_crv_prior_time)) min_crv_prior_time = raw_dt;
        const float dt_cal = Track->TFront() - stub->TimeViaCaloFront();
        const float dt_st  = Track->TFront() - stub->TimeViaSTBack();
        if(std::fabs(dt_cal) < std::fabs(min_crv_cal_time)) min_crv_cal_time = dt_cal; // each path hypothesis separately
        if(std::fabs(dt_st ) < std::fabs(min_crv_st_time )) min_crv_st_time  = dt_st;
        const float dt = (std::fabs(dt_cal) < std::fabs(dt_st)) ? dt_cal : dt_st;
        if(std::fabs(dt) < std::fabs(min_crv_time)) min_crv_time = dt;
      }
      Tree->trk_crv_raw_dt = min_crv_raw_time;
      Tree->trk_crv_prior_dt = min_crv_prior_time;
      Tree->trk_crv_dt = min_crv_time;
      Tree->trk_crv_cal_dt = min_crv_cal_time;
      Tree->trk_crv_st_dt = min_crv_st_time;
      Tree->trk_crv_x = (raw_stub) ? raw_stub->Position().x() : -10000.f;
      Tree->trk_crv_y = (raw_stub) ? raw_stub->Position().y() : -10000.f;
      Tree->trk_crv_z = (raw_stub) ? raw_stub->Position().z() : -10000.f;
      Tree->trk_crv_sector = (raw_stub) ? raw_stub->SectorType() : -1;

      // Upstream and Multi-track associations
      int n_upstream_refl = 0;
      for(int i = 0; i < evt_.ntracks_; ++i) {
        if(&tracks_[i] == &(*Track)) continue; // skip this track
        const auto alt_trk = &tracks_[i];
        if(!alt_trk->IsGood()) continue; // if not a properly fit track, skip it

        // Potential upstream partners
        if(alt_trk->PZFront() < 0.f) { // reflection candidates (ConvAna upstream veto window)
          const float dt = Track->TFront() - alt_trk->TFront();
          if(dt >= 40.f && dt <= 110.f) ++n_upstream_refl;
        }
      }
      Tree->trk_multitrk_dt = Track->min_multitrk_dt_;
      Tree->trk_upstream_dt = Track->min_upstream_dt_;
      Tree->trk_upstream_refl = n_upstream_refl;
    }

    Tree->tree->Fill();
  }

  //------------------------------------------------------------------------------------
  // Setup the output ntuple structure
  void Mu2eEvtAna::AddOutputBranches(TTree* t) {

    // Event branches

    // Cluster branches

    // Trk+calo hit branches

    // CRV branches

  }

  //------------------------------------------------------------------------------------
  // Initialize the input ntuple information
  int Mu2eEvtAna::InitializeOutput() {
    fout_ = new TFile(OutputFileName(), "RECREATE");
    top_dir_ = fout_->mkdir("Ana");
    hist_dir_ = top_dir_->mkdir("Hist");
    data_dir_ = top_dir_->mkdir("data");

    // Initialize the output ntuple
    data_dir_->cd();
    tout_ = new TTree("evtana", "Slim Mu2e event analysis tree");
    AddOutputBranches(tout_);

    // Initialize the normalization tree
    data_dir_->cd();
    tnorm_ = new TTree("Norm", "Normalization information");
    tnorm_->Branch("ngen"   , &norm_.ngen_   );
    tnorm_->Branch("nntuple", &norm_.nntuple_);
    tnorm_->Branch("nseen"  , &norm_.nseen_  );
    tnorm_->Branch("npresel", &norm_.npresel_);
    tnorm_->Branch("naccept", &norm_.naccept_);
    tnorm_->Branch("nneg"   , &norm_.nneg_   );
    tnorm_->Branch("nproc"   , &norm_.nproc_   );
    tnorm_->Branch("proc_ok" , &norm_.proc_ok_ );
    tnorm_->Branch("ngen_ok" , &norm_.ngen_ok_ );
    tnorm_->Branch("livetime", &norm_.livetime_);
    tnorm_->Branch("live_ok" , &norm_.live_ok_ );

    // Initialize histograms
    hist_dir_->cd();
    InitHistSelections();
    BookHistograms(hist_dir_);

    if(verbose_ > 1) printf("Mu2eEvtAna::%s: Created output file and trees/histograms\n", __func__);
    return 0;
  }

  //------------------------------------------------------------------------------------
  // Process output for an accepted event
  void Mu2eEvtAna::FillOutput() {
    tout_->Fill();
  }

  //------------------------------------------------------------------------------------
  // Generated momentum of the event primary with the given |PDG| ID
  float Mu2eEvtAna::PrimaryMomentum(int pdg) const {
    if(!event_) return -1.f;
    auto is_primary = [&](const mu2e::SimInfo& sim, const bool check_rel) {
      if(std::abs(sim.pdg) != std::abs(pdg)) return false;
      return !check_rel || (sim.prirel.relationship() == mu2e::MCRelationship::same && sim.prirel.removal() == 0);
    };
    if(event_->primary && !event_->primary->empty()) {
      for(const auto& sim : *event_->primary) if(is_primary(sim, false)) return sim.mom.R();
      return -1.f;
    }
    if(event_->calomcsim) {
      for(const auto& sim : *event_->calomcsim) if(is_primary(sim, true)) return sim.mom.R();
    }
    if(event_->trkmcsim) {
      for(const auto& sims : *event_->trkmcsim) {
        for(const auto& sim : sims) if(is_primary(sim, true)) return sim.mom.R();
      }
    }
    return -1.f;
  }

  //------------------------------------------------------------------------------------
  // Initialize event information
  void Mu2eEvtAna::InitializeEvent() {

    // Retrieve global event info
    InitEvent(evt_);

    // Reset the output trees
    for(int i = 0; i < kMaxHists; ++i) {
      if(trs_hists_[i]) trs_hists_[i]->Reset();
    }

    // Initialize the sim particle info (if available): the event primaries (primary branch, when the ntuple has it), so
    // they are known in every event, then the particles of each track's MC ancestry (in the track loop below). A
    // particle is stored once, by its SimParticle ID, which the primary and trkmcsim branches share.
    if(event_->primary) {
      for(auto& simp : *event_->primary) {
        bool found = false;
        for(int isimp = 0; isimp < evt_.nsimps_; ++isimp) {
          if(simp.id == simps_[isimp].id_) {
            found = true;
            break;
          }
        }
        if(found) continue;
        if(evt_.nsimps_ + 1 >= kMaxSimps) throw std::runtime_error("Exceeded the maximum number of sim particles!\n");
        if(verbose_ > 2) printf("%s: Adding primary Sim particle: ID = %2i, PDG = %5i, Start Code = %3i\n", __func__, simp.id, simp.pdg, simp.startCode);
        auto& simp_t = simps_[evt_.nsimps_];
        ++evt_.nsimps_;
        simp_t.Initialize(&simp);
        simp_t.mcrel_ = mu2e::MCRelationship::same; // a primary of the event
        if(simp_t.start_code_ == mu2e::ProcessCode::mu2eExternalRMC ||
           simp_t.start_code_ == mu2e::ProcessCode::mu2eInternalRMC) {
          evt_.rmc_energy_ += simp_t.mom_start_.e();
        }
      }
    }

    // Add Calo cluster information
    for(int i = 0; i < kMaxCaloClusters; ++i) calo_clusters_[i].Reset();
    const auto& calo_clusters = event_->GetCaloClusters();
    evt_.ncalo_clusters_ = calo_clusters.size();
    if(evt_.ncalo_clusters_ >= kMaxCaloClusters) throw std::runtime_error(Form("Exceeded the maximum number of allowed Calo clusters with %i!", evt_.ncalo_clusters_));
    for(int icls = 0; icls < evt_.ncalo_clusters_; ++icls) {
      InitCaloCluster(&calo_clusters[icls], calo_clusters_[icls]);
    }

    // Add CRV information
    for(int i = 0; i < kMaxCRVClusters; ++i) crv_clusters_[i].Reset();
    const auto& crv_stubs = event_->GetCrvCoincs();
    evt_.ncrv_clusters_ = crv_stubs.size();
    if(evt_.ncrv_clusters_ >= kMaxCRVClusters) throw std::runtime_error(Form("Exceeded the maximum number of allowed CRV clusters with %i!", evt_.ncrv_clusters_));
    for(int istub = 0; istub < evt_.ncrv_clusters_; ++istub) {
      InitCRVCluster(&crv_stubs[istub], crv_clusters_[istub]);
    }

    // Add track information

    // Loop through the tracks
    for(int itrk = 0; itrk < kMaxTracks; ++itrk) tracks_[itrk].Reset();
    const auto& tracks = event_->GetTracks();
    evt_.ntracks_ = tracks.size();
    if(evt_.ntracks_ >= kMaxTracks) throw std::runtime_error(Form("Exceeded the maximum number of allowed tracks with %i!", evt_.ntracks_));
    for(int itrk = 0; itrk < evt_.ntracks_; ++itrk) {
      // First initialize any new sim particle info
      if(tracks[itrk].trkmcsim) {
        for(size_t index = 0; index < tracks[itrk].trkmcsim->size(); ++index) {
          auto& simp = tracks[itrk].trkmcsim->at(index);
          // Check if this sim particle has already been seen
          bool found = false;
          for(int isimp = 0; isimp < evt_.nsimps_; ++isimp) {
            if(simp.id == simps_[isimp].id_) {
              found = true;
              break;
            }
          }
          if(!found) {
            if(evt_.nsimps_ + 1 >= kMaxSimps) throw std::runtime_error("Exceeded the maximum number of sim particles!\n");
            if(verbose_ > 2) printf("%s: Adding Sim particle: ID = %2i, PDG = %5i, Start Code = %3i\n", __func__, simp.id, simp.pdg, simp.startCode);
            auto& simp_t = simps_[evt_.nsimps_];
            ++evt_.nsimps_;
            simp_t.Initialize(&simp);
            if(simp_t.mcrel_ == 0) { // add the primary to the list
              if(simp_t.start_code_ == mu2e::ProcessCode::mu2eExternalRMC ||
                 simp_t.start_code_ == mu2e::ProcessCode::mu2eInternalRMC) {
                evt_.rmc_energy_ += simp_t.mom_start_.e();
              }
            }
          }
        }
      }

      // Initialize the track info
      InitTrack(&tracks[itrk], tracks_[itrk]);
      if(tracks_[itrk].IsGood()) ++evt_.ngoodtrks_;
      if(std::abs(tracks_[itrk].FitPDG()) == 11) { // electron
        if(tracks_[itrk].PZFront() > 0.) {de_tracks_[evt_.nde_tracks_] = &tracks_[itrk]; ++evt_.nde_tracks_;}
        else                             {ue_tracks_[evt_.nue_tracks_] = &tracks_[itrk]; ++evt_.nue_tracks_;}
      } else if(std::abs(tracks_[itrk].FitPDG()) == 13) { // muon
        if(tracks_[itrk].PZFront() > 0.) {dmu_tracks_[evt_.ndmu_tracks_] = &tracks_[itrk]; ++evt_.ndmu_tracks_;}
        else                             {umu_tracks_[evt_.numu_tracks_] = &tracks_[itrk]; ++evt_.numu_tracks_;}
      }
    }

    // Reset remaining tracks
    for(int itrk = evt_.ntracks_; itrk < kMaxTracks; ++itrk) {
      tracks_[itrk].Reset();
    }
    ValidateTracks();

    if(verbose_ > 1) {
      printf("Mu2eEvtAna::%s: Printing event information:\n", __func__);
      printf(" N(tracks) = %2i: %2i De, %2i Ue, %2i Dmu, %2i Umu\n",
             evt_.ntracks_, evt_.nde_tracks_,evt_.nue_tracks_,evt_.ndmu_tracks_,evt_.numu_tracks_);
    }

    // Match upstream tracks to downstream tracks
    for(int ide = 0; ide < evt_.nde_tracks_; ++ide) {
      Track_t* de = de_tracks_[ide];
      Track_t* match = nullptr;

      // Find the best matching upstream track
      const float min_dt(30.f); // to avoid matching against the same helix FIXME: Reject by associated helix
      const float max_dt(250.f);

      // Check electrons
      for(int iue = 0; iue < evt_.nue_tracks_; ++iue) {
        Track_t* ue = ue_tracks_[iue];
        const float dt = de->TFront() - ue->TFront();
        if(dt > min_dt && dt < max_dt) { // candidate
          if(!match) {match = ue; continue;}
          // compare the two
          const float dt_match = de->TFront() - match->TFront();
          const float qual = ue->TrkQual();
          const float fitcon = ue->FitCon();
          const bool id = qual > 0.1 && fitcon > 1.e-5;
          const bool id_match = qual > 0.1 && fitcon > 1.e-5;
          if(id && !id_match) {match = ue; continue;}
          if(id_match && !id) continue;
          if(dt < dt_match) {match = ue; continue;}
          if(fitcon > match->FitCon()) {match = ue; continue;}
        }
      }
      // Check muons next
      for(int iue = 0; iue < evt_.numu_tracks_; ++iue) {
        Track_t* ue = umu_tracks_[iue];
        const float dt = de->TFront() - ue->TFront();
        if(dt > min_dt && dt < max_dt) { // candidate
          if(!match) {match = ue; continue;}
          // compare the two
          const float dt_match = de->TFront() - match->TFront();
          const float qual = ue->TrkQual();
          const float fitcon = ue->FitCon();
          const bool id = qual > 0.01 && fitcon > 1.e-5;
          const bool id_match = qual > 0.01 && fitcon > 1.e-5;
          if(id && !id_match) {match = ue; continue;}
          if(id_match && !id) continue;
          if(dt < dt_match) {match = ue; continue;}
          if(fitcon > match->FitCon()) {match = ue; continue;}
        }
      }
      de->upstream_ = match;

      // Upstream and Multi-track timing associations
      float min_multitrk_dt(-10000.f), min_upstream_dt(-10000.f);
      for(int i = 0; i < evt_.ntracks_; ++i) {
        if(&tracks_[i] == &(*de)) continue; // skip this track
        const auto alt_trk = &tracks_[i];
        if(!alt_trk->IsGood()) continue; // if not a properly fit track, skip it

        // Multi-track candidates
        if(std::abs(alt_trk->FitPDG()) == std::abs(de->FitPDG()) && alt_trk->PZFront() > 0.f) { // downstream same-type track
          const float dt = de->TFront() - alt_trk->TFront();
          if(std::fabs(dt) < std::fabs(min_multitrk_dt)) min_multitrk_dt = dt;
        }

        // potential upstream partners
        if(alt_trk->PZFront() < 0.f && alt_trk->TFront() < de->TFront() - 25.f) {
          const float dt = de->TFront() - alt_trk->TFront();
          if(std::fabs(dt) < std::fabs(min_upstream_dt)) min_upstream_dt = dt;
        }
      }
      de->min_multitrk_dt_ = min_multitrk_dt;
      de->min_upstream_dt_ = min_upstream_dt;


      // Set track ID info after CRV cluster and upstream track matching
      SetTrackIDs(de);
    }

    if(verbose_ > 2) {
      for(int itrk = 0; itrk < evt_.ntracks_; ++itrk)
        tracks_[itrk].Print((itrk == 0) ? "banner" : "");
    }
  }

  //------------------------------------------------------------------------------------
  // Initialize event information
  void Mu2eEvtAna::InitEvent(Event_t& evt) {
    evt.Reset();
    if(!event_) return;
    if(event_->evtinfo) {
      evt.run_      = event_->evtinfo->run   ;
      evt.subrun_   = event_->evtinfo->subrun;
      evt.event_    = event_->evtinfo->event ;
    }
    if(event_->evtinfomc) {
      evt.inst_lum_ = event_->evtinfomc->nprotons;
      evt.pb_time_  = event_->evtinfomc->pbtime  ;
      if(beam_weight_.Active()) evt.weight_ *= beam_weight_.Weight(evt.inst_lum_, beam_scales_with_pot_);
    }
    if(family_split_weight_) {
      // Find the leaf in each input tree: every tree must have it if the first one does
      TTree* tree = ntuple_->GetTree();
      if(tree != family_split_tree_) {
        family_split_tree_  = tree;
        family_split_index_ = FindEvtWtLeaf(tree, kFamilySplitLeaf);
        if(family_split_index_ < 0)
          throw std::runtime_error(Form("Mu2eEvtAna::%s: No %s%s weight in %s, but the first input has it", __func__, kEvtWtBranch,
                                        kFamilySplitLeaf, (ntuple_->GetCurrentFile()) ? ntuple_->GetCurrentFile()->GetName() : "the input"));
      }
      const float w = evtwt_.weights[family_split_index_];
      if(!std::isfinite(w))
        throw std::runtime_error(Form("Mu2eEvtAna::%s: Non-finite %s weight %g in event %i:%i:%i", __func__, kFamilySplitLeaf, w,
                                      evt.run_, evt.subrun_, evt.event_));
      evt.weight_ *= w;
    }
    if(event_->hitcount) {
      evt.ndigis_   = event_->hitcount->nsd;
    }
    evt.passed_apr_ = trigger_.FiredAPR(base_trigger_);
    evt.passed_cpr_ = trigger_.FiredCPR(base_trigger_);
  }

  //------------------------------------------------------------------------------------
  // Initialize track information
  void Mu2eEvtAna::InitTrack(const rooutil::Track* track, Track_t& trk_par) {
    trk_par.Reset();
    trk_par.track_ = track;
    if(!track) return;
    if(!trk_par.IsGood()) return;
    trk_par.SetObs(trk_par.PFront(), 0); // default to the track momentum as the key observable
    trk_par.SetObs(trk_par.TFront(), 1); // default to the track time as the secondary key observable
    trk_par.EvaluateTZSlope();

    // Check for matching CRV clusters
    const float max_match_time(250.f); // time window to consider matching within
    const float trk_time(trk_par.TFront());
    for(int icrv = 0; icrv < evt_.ncrv_clusters_; ++icrv) {
      CRVCluster_t* stub = &crv_clusters_[icrv];
      // approximate track time assuming path through the calo
      const float time_cal(stub->TimeViaCaloFront());
      // approximate track time assuming path through the ST (with rebounding added on if needed)
      const float time_st (stub->TimeViaSTBack());
      const float min_time = std::min(std::fabs(time_cal - trk_time), std::fabs(time_st - trk_time));
      const float raw_dt = std::fabs(trk_time - stub->Time());
      if(min_time < max_match_time || (raw_dt > -150.f && raw_dt < 350.f)) {
        trk_par.AddCRVStub(stub);
      }
    }

    // Initial track ID
    SetTrackIDs(&trk_par);
  }

  //------------------------------------------------------------------------------------
  // Initialize Calo cluster information
  void Mu2eEvtAna::InitCaloCluster(const rooutil::CaloCluster* cluster, CaloCluster_t& cls_par) {
    // TEMPORARY: pass calohitsmc so the cluster can match hit MC by crystal ID (see CaloCluster_t::hit_mc_)
    cls_par.Init(cluster, event_->calohitsmc);
  }

  //------------------------------------------------------------------------------------
  // Initialize CRV stub information
  void Mu2eEvtAna::InitCRVCluster(const rooutil::CrvCoinc* stub, CRVCluster_t& stub_par) {
    stub_par.Reset();
    if(!stub) return;
    stub_par.crvHit_ = stub->reco;
    stub_par.crvHitMC_ = stub->mc;
  }

  //------------------------------------------------------------------------------------
  // Track selection
  void Mu2eEvtAna::SetTrackIDs(Track_t* track) {
    if(!track || !track->track_) return;
    CutID ID_n, ID_p;

    // Process the standard electron and positron IDs
    for(int charge = -1; charge < 2; charge += 2) {
    // Charge-specific cuts
      CutID& ID = (charge < 0) ? ID_n : ID_p;
      if(charge < 0) { // electrons
        if(track->PFront() < 85.f || track->PFront() > 130.f)        ID.SetBit(kP);
        if(track->RMaxFront() < 430. || track->RMaxFront() > 650.)   ID.SetBit(kRMax);
        if(track->AltTrkQual() > -10. && track->AltTrkQual() < 0.2)  ID.SetBit(kTrkQual);
        if(!is_offspill_ && (track->TFront() < 540. || track->TFront() > 1650.)) ID.SetBit(kT0);
        if(track->NActive() < 15)                                    ID.SetBit(kNActive); // well-defined track
        if(track->FitCon() < 1.e-5)                                  ID.SetBit(kFitCon);
        if(track->ECluster() <= 0.)                                  ID.SetBit(kClusterE);
        else if(track->AltPID() < 0.5f)                              ID.SetBit(kPID);
        if(track->TanDipFront() < 0.5 || track->TanDipFront() > 2.0) ID.SetBit(kTDip);

        // Kinematic cosmic ID
        if(track->CosmicID() > -100.f && track->CosmicID() < 0.85f)  ID.SetBit(kCosmicID);

      } else { // positrons
        if(track->PFront() < 80.f || track->PFront() > 120.f)        ID.SetBit(kP);
        if(track->RMaxFront() < 400. || track->RMaxFront() > 610.)   ID.SetBit(kRMax);
        if(track->TrkQual() > -10. && track->TrkQual() < 0.015)      ID.SetBit(kTrkQual);
        if(!is_offspill_ && (track->TFront() < 500. || track->TFront() > 1650.)) ID.SetBit(kT0);
        if(track->NActive() < 15)                                    ID.SetBit(kNActive); // well-defined track
        if(track->FitCon() < 1.e-6)                                  ID.SetBit(kFitCon);
        if(track->TanDipFront() < 0.5 || track->TanDipFront() > 1.5) ID.SetBit(kTDip);

        if(track->ECluster() <= 0.) { // no cluster associated
          if(track->TrkPID() < -100.f)                               ID.SetBit(kClusterE); // no score --> fail it
          else if(track->TrkPID() < 0.15f)                           ID.SetBit(kTrkPID); // tracker-only PID
        } else if(track->PID() < 0.10f)                              ID.SetBit(kPID); // full PID
      }

      // General selections
      if(track->OPAInter())                                          ID.SetBit(kOPA);
      if(track->TSDAInter())                                         ID.SetBit(kTSDA);
      if(!track->STBoundary())                                       ID.SetBit(kSTBoundary);
      if(!is_offspill_) {
        if(track->TFront() < 475. || track->TFront() > 1650.)        ID.SetBit(kT0Loose); //for control regions
      }

      // upstream and multi-track rejection
      bool multi_trk(true), upstream_veto(true);
      for(int i = 0; i < evt_.ntracks_; ++i) {
        if(&tracks_[i] == &(*track)) continue; // skip this track
        const auto alt_trk = &tracks_[i];
        if(!alt_trk->IsGood()) continue; // if not a properly fit track, skip it

        // Check for an upstream partner track
        if(alt_trk->PZFront() < 0.f) {
          const float dt = track->TFront() - alt_trk->TFront();
          upstream_veto &= dt < 40.f || dt > 110.f; // veto events that are reflection candidates
        }

        // Check for other electrons/positrons in-time with this track
        if(std::abs(alt_trk->FitPDG()) == 11 && alt_trk->PZFront() > 0.f) { // downstream electron/positron track
          const float dt = track->TFront() - alt_trk->TFront();
          multi_trk &= std::fabs(dt) > 150.; // veto events with tracks coincident with the main track
        }
      }
      if(!upstream_veto)                                           ID.SetBit(kUpstream);
      if(!multi_trk)                                               ID.SetBit(kMultiTrk);


      // CRV rejection
      const int method = 0; // 0: raw CRV dt; 1: use ToF information
      const auto stub = track->BestCRVStub(method);
      if(stub) {
        const float dt_st     = track->TFront() - stub->TimeViaSTBack();
        const float dt_calo   = track->TFront() - stub->TimeViaCaloFront();
        const float dt_crv    = track->TFront() - stub->Time();
        if(method == 0) {
          if(dt_crv > 0.f && dt_crv < 150.f)                       ID.SetBit(kCRV);
        } else {
          const float min_extrap_dt(-50.f), max_extrap_dt(60.f);
          if((dt_st   > min_extrap_dt && dt_st   < max_extrap_dt) ||
             (dt_calo > min_extrap_dt && dt_calo < max_extrap_dt) ||
             (dt_crv > -25.f && dt_crv < 0.f))                     ID.SetBit(kCRV);
        }
      }
    }
    track->SetID(ID_n, 0);
    track->SetID(ID_p, 1);
  }

  //------------------------------------------------------------------------------------
  // Main event-by-event processing
  bool Mu2eEvtAna::ProcessEvent() {
    if(verbose_ > 4) {
      printf("Mu2eEvtAna::%s: Printing event information:\n", __func__);
    }
    FillEventHist(evt_hists_[0]); //all events with well defined inputs

    // Loop through the track collection
    for(int itrk = 0; itrk < evt_.ntracks_; ++itrk) {
      FillTrackHist(trk_hists_[0], &tracks_[itrk]); // all tracks
      bool trk_id = tracks_[itrk].IsGood() && tracks_[itrk].FitPDG() == 11;
      trk_id &= tracks_[itrk].PZFront() > 0.f;
      if(trk_id) {
        FillTrackHist(trk_hists_[1], &tracks_[itrk]);
        const auto ID = tracks_[itrk].ID();
        const int id_no_crv = ID.ID(~(1 << kCRV)); //ID without the CRV coincidence cluster considered
        const int id_no_us  = ID.ID(~(1 << kUpstream)); //ID without the upstream track veto
        const int id_no_us_crv  = id_no_crv & id_no_us; //ID without the upstream track veto or CRV veto
        if(ID.Passes()) FillTrackHist(trk_hists_[2], &tracks_[itrk]);
        if(id_no_crv == 0) FillTrackHist(trk_hists_[3], &tracks_[itrk]);
        if(id_no_us == 0) FillTrackHist(trk_hists_[4], &tracks_[itrk]);
        if(id_no_us_crv == 0) FillTrackHist(trk_hists_[5], &tracks_[itrk]);
      }
    }

    // Loop through the Calo cluster collection
    for(int icls = 0; icls < evt_.ncalo_clusters_; ++icls) {
      FillCaloClusterHist(cls_hists_[0], &calo_clusters_[icls]); // all clusters
    }

    // Loop through the CRV stub collection
    for(int icrv = 0; icrv < evt_.ncrv_clusters_; ++icrv) {
      FillCRVHist(crv_hists_[0], &crv_clusters_[icrv]); // all clusters
    }

    return false; // default to not writing output trees
  }

  //------------------------------------------------------------------------------------
  // Main processing loop
  int Mu2eEvtAna::Process(Long64_t nentries, Long64_t first) {

    //---------------------------------------------------
    // Validate the input

    if(!ntuple_) {
      printf("Mu2eEvtAna::%s: No ntuple is initialized to process!\n", __func__);
      return -1;
    }

    const auto entries = tree_entries_;
    if(entries == 0) {
      if(verbose_ > -1) printf("Mu2eEvtAna::%s: No entries to process\n", __func__);
      return 1;
    }
    if(first >= entries) {
      if(verbose_ > -2) printf("Mu2eEvtAna::%s: Start entry (%llu) is greater than or equal to the number of entries (%llu)\n",
                               __func__, first, entries);
      return 2;
    }

    const Long64_t max_entry = (nentries < 0) ? entries : std::min(entries, first+nentries);

    //---------------------------------------------------
    // Optional preselection: an entry list of the entries in [first, max_entry) passing preselection_. Built before
    // InitializeInput(), so the cut is evaluated before any branch is disabled or given an address.
    TEntryList* presel_list = nullptr;
    if(!preselection_.IsWhitespace()) {
      if(verbose_ > -2) printf("Mu2eEvtAna::%s: Applying the preselection \"%s\" to entries [%lld, %lld)\n",
                               __func__, preselection_.Data(), first, max_entry);
      watch_->SetTime("Preselection");
      const TString list_name = Form("mu2eevtana_presel_%p", (void*) this);
      const Long64_t npass = ntuple_->Draw(">>" + list_name, preselection_, "entrylist", max_entry - first, first);
      presel_list = dynamic_cast<TEntryList*>(gDirectory->Get(list_name));
      if(npass < 0 || !presel_list) {
        if(verbose_ > -3) printf("Mu2eEvtAna::%s: Error! Unable to evaluate the preselection \"%s\"\n", __func__, preselection_.Data());
        return 5;
      }
      presel_list->SetDirectory(nullptr); // owned here, not by whatever file is current
      ntuple_->SetEntryList(presel_list);
      watch_->StopTime("Preselection");
      if(verbose_ > -2) printf("Mu2eEvtAna::%s: %lld of %lld entries pass the preselection (%.3g%%)\n", __func__, presel_list->GetN(),
                               max_entry - first, presel_list->GetN()*100./std::max(Long64_t(1), max_entry - first));
    }

    //---------------------------------------------------
    // Initialize the input
    if(InitializeInput()) return 3;

    //---------------------------------------------------
    // Initialize output file/ntuple structures
    if(InitializeOutput()) return 4;

    //---------------------------------------------------
    // Process each requested event, storing accepted events

    Long64_t nseen     = 0; //track processing
    Long64_t naccepted = 0; //track the acceptance rate
    Long64_t nnegative = 0; //track the number of negative weight events

    // Entries to process: every entry in [first, max_entry), or only those in the preselection list
    const Long64_t nprocess = (presel_list) ? presel_list->GetN() : max_entry - first;

    for(Long64_t iprocess = 0; iprocess < nprocess; ++iprocess) {
      const Long64_t entry = (presel_list) ? ntuple_->GetEntryNumber(iprocess) : first + iprocess;
      if(entry < 0) throw std::runtime_error(Form("Mu2eEvtAna::Process: No entry for preselected index %lld", iprocess));
      watch_->Increment("Event");
      entry_ = entry;
      watch_->SetTime("Read");
      ntuple_->GetEntry(entry);
      if(ntuple_->GetTree() != tree_) { // new input tree
        tree_ = ntuple_->GetTree();
        if(!tree_ || !ntuple_->GetCurrentFile()) throw std::runtime_error("The next tree or file is undefined!");
        if(verbose_ > -1) printf("Mu2eEvtAna::%s: Opened input file: %s\n", __func__, ntuple_->GetCurrentFile()->GetName());
        if(load_baskets_ && !presel_list) { // loading every basket would read the events the preselection skips
          watch_->SetTime("LoadBaskets");
          tree_->LoadBaskets(cache_size_);
          watch_->StopTime("LoadBaskets");
        }
      }
      watch_->StopTime("Read");
      watch_->SetTime("Update");
      event_->Update(verbose_ > 3);
      watch_->StopTime("Update");
      if((verbose_ > -1 && nseen % report_rate_ == 0) || verbose_ > 1) {
        const Long64_t nremaining = nprocess - iprocess;
        const auto& timer = watch_->Timer("Event");
        double est_time = timer.AvgTime() / 1.e6 * nremaining; // in seconds
        TString unit = "s";
        if(est_time > 120.) {
          est_time /= 60.;
          unit = "min";
        }
        double percent_remaining = nremaining * 100./((nprocess > 0) ? nprocess : 1);
        printf("Mu2eEvtAna::%s: Processing event %7lld (entry %8lld, event %6i/%7i/%7i): N(accept) = %7lld (%6.2f%%) (%.0f Hz), %5.1f%% remaining (%.2f %s)\n", __func__, nseen, entry,
               event_->evtinfo->run,event_->evtinfo->subrun,event_->evtinfo->event, naccepted, naccepted*100./((nseen <= 0) ? 1 : nseen),
               timer.AvgRate(), percent_remaining, est_time, unit.Data());
        fflush(stdout); // stdout redirected to a log file is block-buffered: keep the progress current
      }
      ++nseen;

      // Initialize event information
      watch_->SetTime("Initialize");
      InitializeEvent();
      watch_->StopTime("Initialize");
      if(evt_.weight_ < 0.) ++nnegative; // counted after the analyzer's weights are applied

      // Decide whether or not to accept the event
      watch_->SetTime("ProcessEvent");
      const bool pass = ProcessEvent();
      watch_->StopTime("ProcessEvent");
      if(pass) {
        FillOutput();
        ++naccepted;
      }
    }
    watch_->StopTime("Event");
    EndJob();

    //---------------------------------------------------
    // Store the normalization information for the ntuple

    // N(gen), N(processed) and cosmic livetime come from the input files' subrun trees, never from the entry count
    const bool have_files = sub_nfiles_ > 0;
    norm_.ngen_     = (have_files && sub_ngen_ok_) ? sub_ngen_ : 0;
    norm_.ngen_ok_  = (have_files && sub_ngen_ok_);
    norm_.nproc_    = (have_files && sub_proc_ok_) ? sub_nproc_ : 0;
    norm_.proc_ok_  = (have_files && sub_proc_ok_);
    norm_.livetime_ = (have_files && sub_live_ok_) ? sub_live_ : 0.;
    norm_.live_ok_  = (have_files && sub_live_ok_);
    if(verbose_ > -1) printf("Mu2eEvtAna::%s: Subrun counts: N(gen) %s, N(processed) %s, cosmic livetime %s\n", __func__,
                             (norm_.ngen_ok_) ? Form("%lld", norm_.ngen_) : "unavailable",
                             (norm_.proc_ok_) ? Form("%lld", norm_.nproc_) : "unavailable",
                             (norm_.live_ok_) ? Form("%.1f s", norm_.livetime_) : "unavailable");
    norm_.nntuple_ = entries;
    norm_.nseen_   = (presel_list) ? max_entry - first : nseen; // every entry in the range, so N(seen) normalization is unchanged
    norm_.npresel_ = nseen;
    norm_.naccept_ = naccepted;
    norm_.nneg_    = nnegative;
    tnorm_->Fill();

    // Close output structures and report results
    tout_->Write();
    tnorm_->Write();
    if(presel_list) { // record the cut alongside the normalization
      data_dir_->cd();
      TNamed("Preselection", preselection_.Data()).Write();
      ntuple_->SetEntryList(nullptr);
      delete presel_list;
    }
    fout_->Write();
    fout_->Close();

    if(verbose_ > -2) printf("Mu2eEvtAna::%s: Cosmic livetime of the processed entries: %.6g s (0 = none in the input); N(negative weight) = %lld\n",
                             __func__, norm_.livetime_, nnegative);
    if(verbose_ > -2) printf("Mu2eEvtAna::%s: Processed %8lld events, accepted %8lld (%6.2f%%)\n", __func__, nseen, naccepted,
                             naccepted*100./((nseen <= 0) ? 1 : nseen));

    // Print timing information:
    if(verbose_ > -1) {
      watch_->Print(std::cout);
    }
    return 0;
  }

  //------------------------------------------------------------------------------------
  // After the processing loop
  void Mu2eEvtAna::EndJob() {
  }
}
