//
// Run1BAna: Run1B (straight-line, field-off) analysis ntupling/histogramming
// Michael MacKenzie (2026)

#ifndef MU2EEVTANA_RUN1BANA_HH
#define MU2EEVTANA_RUN1BANA_HH

// standard includes
#include <vector>

// ROOT includes

// Mu2e Offline includes

// Mu2e EventNtuple includes

// local includes
#include "Mu2eEvtAna/inc/Mu2eEvtAna.hh"
#include "Mu2eEvtAna/inc/TimeCluster_t.hh"
#include "Mu2eEvtAna/inc/LineSeed_t.hh"
#include "Mu2eEvtAna/inc/TimeClusterHist_t.hh"
#include "Mu2eEvtAna/inc/LineSeedHist_t.hh"
#include "Mu2eEvtAna/inc/CutFlow.hh"
#include "Mu2eEvtAna/inc/SpectrumWeight.hh"
#include "Mu2eEvtAna/inc/PhysicsWeights.hh"

using namespace mu2e;
namespace Mu2eEvtAna {
  // Run1BAna reads the TimeClusterCollection/LineSeed branches (read automatically, however many
  // collections and whatever they are named -- see rooutil::Event::TimeClusterCollectionNames()/
  // LineSeedCollectionNames()) and handles tracks fit as KinematicLine (straight-line) segments
  // instead of LoopHelix. It changes nothing about the base Mu2eEvtAna/ConvAna default behavior.
  class Run1BAna : public Mu2eEvtAna {
  public:
    Run1BAna(int verbose = 0);
    ~Run1BAna() { delete spectrum_weight_; }

    void InitHistSelections();
    void BookHistograms(TDirectory* dir);

    bool ProcessEvent();
    void InitializeEvent();

    // Straight-line-appropriate track selection: replaces the LoopHelix RMax/tan(dip) windows
    // with RTrackerMax()/RTrackerMin() and drops the tan(dip) requirement (meaningless for a
    // field-off track). Cut values below are placeholders -- initial, wide windows to be tuned
    // once real Run1B statistics/efficiency studies are available (see the developer plan).
    CutID TrackID(Track_t* track);

    int InitializeInput();
    int InitializeOutput();

    void EndJob();

    TString OutputFileName() { return "Run1BAna." + name_ + ".root"; }

    // Best-matched line seed for each track/time cluster, found in InitializeEvent()
    int BestLineSeed(const Track_t* track, int icoll) const;
    int BestTimeCluster(const LineSeed_t* seed, int icoll) const;

    // Populate each calo_clusters_[icls]'s best-matched electron/proton/cosmic line, line seed,
    // and time cluster, and its CRV cluster (CaloCluster_t::electron_line_ etc.). Must run after tracks_,
    // crv_clusters_, time_clusters_, and line_seeds_ are all populated for the event -- i.e. at
    // the end of InitializeEvent(), the same way the base class' upstream-track matching runs
    // only after every track has been through InitTrack().
    void MatchCaloClusters();


    void PrintClusterInfo(const char* title, const CaloCluster_t* cluster) {
      if(!cluster) return;
      printf("  %s: %4i:%8i:%8i E = %6.2f T = %6.1f E(MC) = %6.2f PDG = %4i SimEDep = %6.2f SimID = %3i\n",
             title, evt_.run_, evt_.subrun_, evt_.event_,
             cluster->Energy(), cluster->Time(), cluster->MCEDep(),
             cluster->MCPDG(), cluster->MCSimEDep(), cluster->MCSimID());
      for(size_t ihit = 0; ihit < cluster->Hits().size(); ++ihit) {
        const auto mc = cluster->HitMC(ihit); // not hit.mc, see CaloCluster_t::hit_mc_
        if(!mc) continue;
        size_t nsim = mc->simParticleIds.size();
        for(size_t index = 0; index < nsim; ++index) {
          printf("    Sim hit: ID = %3i E = %6.2f T = %7.2f main-rel = %2i main-rem = %2i\n",
                 mc->simParticleIds[index],
                 mc->eDeps[index],
                 mc->tDeps[index],
                 mc->simRelRels[index],
                 mc->simRelRems[index]
                 );
        }
      }

    }

    // Discovered collection names (from the input ntuple; may differ file to file)
    std::vector<TString> tc_names_;
    std::vector<TString> ls_names_;

    // Index into tc_names_/ls_names_ of each species' collection (kSpeciesTimeClusters/
    // kSpeciesLineSeeds, indexed by kElectron/kProton/kCosmic), or -1 if this ntuple does not
    // have it. Set by InitializeInput().
    int species_tc_[kNSpecies] = {-1, -1, -1};
    int species_ls_[kNSpecies] = {-1, -1, -1};
    // Whether the electron time cluster collection's combo hit lists were stored, i.e. whether the
    // hit-based cuts can be evaluated at all (EventNtupleMaker's timeclusters.fillHitsFor). Set
    // by InitializeInput().
    bool electron_tc_hits_ = false;

    // Per-collection data, indexed to match tc_names_/ls_names_
    std::vector<std::vector<TimeCluster_t>> time_clusters_; // [collection][cluster]
    std::vector<std::vector<LineSeed_t>>    line_seeds_;    // [collection][seed]

    CutFlow cut_flow_ce_     ; // CE selection
    CutFlow cut_flow_rmc_    ; // RMC selection
    CutFlow cut_flow_rpc_    ; // RPC selection
    CutFlow cut_flow_proton_ ; // Proton selection
    CutFlow cut_flow_neutron_; // Neutron selection

    // Physics weights, chosen from the sample name (name_ contains the dataset tag) in InitializeInput(). A sample whose
    // weight information is missing or invalid is an error: no average weight is substituted.
    //   fele* (flat e-, Al stops): DIO leading-log spectrum (Offline czarnecki_szafron_Al_2016.tbl). The weight is the
    //     spectrum's momentum density at the primary's generated momentum (from the primary branch), so the sample
    //     normalization is rate * (pmax - pmin) / N(gen), with the rate integrated over the full spectrum.
    //   rpce*/rpci* (RPC, pion decay off): pion survival probability exp(-proper time), the RPCGun EventWeight stored as
    //     evtwt.generate. Needs an EventNtuple version that fills evtwt from the current event.
    //   fgam*/pgam* (flat photons, Al/C stops): Plestid phase-space RMC spectrum at the primary photon's generated energy
    //     (from the primary branch), normalized above 57 MeV: the sample normalization is R(RMC, E > 57) * (emax - emin) / N(gen)
    //   all MC with N(POT) per microbunch: re-weighted from the simulated to the target beam intensity, by default 6.14e6
    //     (1.5 kW; see Mu2eEvtAna::beam_mu_goal_)
    void SetEventWeight();
    SpectrumWeight* spectrum_weight_ = nullptr;
    int    spectrum_pdg_    = 0  ; // primary particle the spectrum applies to
    double spectrum_pmin_   = 0. ; // generated momentum range (informational: the normalization uses it)
    double spectrum_pmax_   = 0. ;
    Long64_t n_no_primary_  = 0  ; // events without a primary of spectrum_pdg_ (given zero weight)

    // RMC spectrum and beam intensity weights
    bool                rmc_weight_       = false;
    PlestidRMCWeight    rmc_spectrum_     = PlestidRMCWeight::Aluminum();
    Long64_t            n_no_rmc_primary_ = 0    ; // events without a primary photon (given zero weight)

    // Primary cluster veto, for primary (non-pileup) samples: see InitializeInput()
    void CheckCaloPrimaryRelations();
    bool     apply_primary_veto_ = true ; // set false (before Process) only for inputs without calomcsim prirel, e.g. comparisons
    bool     primary_veto_     = false;
    Long64_t n_prirel_checked_ = 0    ; // primary calomcsim entries whose prirel was checked

    // evtwt branch buffer (evtwt_) and its leaf lookup are in Mu2eEvtAna
    static constexpr const char* kRPCWeightLeaf = "generate"; // RPCGun module label
    bool    rpc_weight_ = false  ;
    TTree*  wt_tree_    = nullptr; // input tree wt_index_ was found for
    int     wt_index_   = -1     ; // index of kRPCWeightLeaf in evtwt_.weights

  };
}

#endif
