// Process the input datasets and write out histogram files
#include "Mu2eEvtAna/scripts/datasets.C"
#include "Mu2eEvtAna/scripts/utils.C"
#include "Mu2eEvtAna/scripts/functions.C"

/**
   processes: Number of parallel processes to submit
   dataset  : Specific dataset to process, if empty it will process all enabled datasets.
              Can also be a single ntuple file (*.root) or a file list of ntuples, in which
              case only that input is processed
   mode     : Histogramming mode, used in the output name. Mode 2 also re-weights the beam intensity of all but the Run 1B
              (b1r02XX) samples to 2BB (<N(POT)> = 3.93e7); other modes use the analyzer's default target
              (Run1BAna: 6.14e6, others: none). See Mu2eEvtAna::beam_mu_goal_
   function : analyzer function name, registered in Mu2eEvtAna/scripts/functions.C (mu2e_ana, rmc_ana, cnv_ana) or by
              another package with RegisterAnalyzer(), or else a function defined in the interpreter
   n_threads: Number of threads per process to split file lists (default 1)
   name_tag : Tag used to name the output files, defaults to the dataset name for a dataset
              or to the input file name for a file input
   presel_file: File holding the input preselection (Mu2eEvtAna::preselection_), used to hand the global preselection_ to
              the per-dataset sub-processes (processes > 1); normally left empty
   selections: Optional JSON selection-set file (schema mu2eevtana.selections/1) with extra configured sets and control
              regions, booked in addition to the hard-coded ones (see the README)
 **/
int make_histograms(int processes = 1, TString dataset = "", const int mode = 1,
                    const char* function = "cnv_ana", int n_threads = 1, Long64_t max_entries = 1e5,
                    TString name_tag = "", TString presel_file = "", TString selections = "") {
  if(selections != "") {
    gSystem->ExpandPathName(selections);
    if(gSystem->AccessPathName(selections)) {
      cout << "Selection config file " << selections << " not found!\n";
      return 1;
    }
    if(!gSystem->IsAbsoluteFileName(selections)) selections = gSystem->PrependPathName(gSystem->pwd(), selections);
    selection_config_ = selections;
  }
  if(presel_file != "" && !ReadPreselection(presel_file, preselection_)) {
    cout << "Preselection file " << presel_file << " not found!\n";
    return 1;
  }

  if(processes > 3) {
    cout << "Requested " << processes << " parallel processes, but this exceeds the interactive maximum of about 2-3!\n";
    return 1;
  }
  if(n_threads > 20) {
    cout << "Requested " << n_threads << " parallel threads, but this exceeds the maximum of about 20!\n";
    return 1;
  }


  // Inputs that aren't a known dataset name (a single ntuple file or a file list) are processed directly
  const bool file_input = dataset != "" && !IsKnownDataset(dataset);
  const TString tag = (name_tag != "") ? name_tag : (file_input ? DefaultNameTag(dataset) : dataset);
  const bool is_run1b = TString(function) == "run1b_ana";
  if(is_run1b) preselection_ = "trig_calo_cluster_50 > 0"; // require the calo trigger for Run 1B datasets to speed up processing
  const bool use_reduced_tracker = true; // r0103 vs r0101 samples

  // if(tag.BeginsWith("cele")) max_entries = min(max_entries, Long64_t(1e6/n_threads)); // don't need as many signal events
  if(tag.BeginsWith("cpos")) max_entries = min(max_entries, Long64_t(1e6/n_threads));

  if(processes > 1 || n_threads > 1) {
    gSystem->Exec("[ ! -d log ] && mkdir log");
    gSystem->Exec("[ ! -d temp ] && mkdir temp");
    gSystem->Exec("[ ! -d output ] && mkdir output");
  }

  if(file_input) { // a single ntuple file or a file list, process it directly
    if(gSystem->AccessPathName(dataset) && !dataset.Contains("://")) {
      cout << "Input " << dataset << " is neither a known dataset nor an existing file!\n";
      return 1;
    }
    printf(" Processing input %s with name tag %s (%i threads)...\n", dataset.Data(), tag.Data(), n_threads);
    if(IsRegisteredAnalyzer(function)) return ProcessWithThreads(function, dataset, mode, max_entries, 0, n_threads, tag);
    return gInterpreter->ProcessLine(Form("%s(\"%s\", %i, %lld, 0, %i, \"%s\");",
                                          function, dataset.Data(), mode, max_entries, n_threads, tag.Data()));
  }

  auto datasets = DATA::datasets();

  vector<TString> logs;
  // processes > 1: one sub-process per dataset, tracked by PID (each waits for its own threads and merges their output)
  std::vector<int> pids;
  auto n_running = [&]() {
    pids.erase(std::remove_if(pids.begin(), pids.end(), [](int pid) { return gSystem->AccessPathName(Form("/proc/%i", pid)); }), pids.end());
    return (int) pids.size();
  };
  for(auto config : datasets) {
    if(dataset == "") {
      if(!config.process_) continue;
      const bool is_run1b_data = config.name_.EndsWith("r0204");
      if(is_run1b_data != is_run1b) continue;
      const bool is_reduced_tracker_data = config.name_.EndsWith("r0102") || config.name_.EndsWith("r0103");
      if(is_reduced_tracker_data != use_reduced_tracker) continue;
    }
    if(dataset != "" && config.name_ != dataset) continue;
    // allow overriding the output name tag when a single dataset is requested
    const TString out_tag = (name_tag != "" && dataset != "") ? name_tag : config.name_;

    // Check the token is available before processing each dataset
    if(use_xrootd_) {
      TString token_str = gSystem->GetFromPipe("timeout 10 getToken; if [ $? -ne 0 ]; then echo Failed; else echo Passed; fi");
      if(!token_str.Contains("Passed")) {
        cout << "Failed to get token!\n";
        return 1;
      }
    }

    if(processes > 1) { // note: analyzers registered by other packages are not known to these sub-processes
      while(n_running() >= processes) sleep(10);
      // Hand the preselection to the sub-process through a file (see PreselectionFile in functions.C)
      TString process_presel_file = "";
      if(!preselection_.IsWhitespace()) {
        process_presel_file = Form("temp/%s_process_preselection.txt", config.name_.Data());
        std::ofstream presel_out(process_presel_file.Data());
        presel_out << preselection_.Data() << "\n";
        presel_out.close();
      }
      TString command = Form("(root.exe -q -b \"${MUSE_WORK_DIR}/Mu2eEvtAna/scripts/make_histograms.C(0, \\\"%s\\\", %i, \\\"%s\\\", %i, %lld, \\\"\\\", \\\"%s\\\", \\\"%s\\\")\" >| log/out_%s.log 2>&1) & echo $!",
                             config.name_.Data(), mode, function, n_threads, max_entries, process_presel_file.Data(), selection_config_.Data(), config.name_.Data());
      printf(" Submitting %-20s histogramming (%i threads)...\n", config.name_.Data(), n_threads);
      logs.push_back(Form("log/out_%s.log", config.name_.Data()));
      const int pid = TString(gSystem->GetFromPipe(command.Data())).Atoi();
      if(pid > 0) pids.push_back(pid);
      else        printf(" Failed to submit %s!\n", config.name_.Data());
    } else {
      if(IsRegisteredAnalyzer(function)) {
        ProcessWithThreads(function, config.name_, mode, max_entries, 0, n_threads, out_tag);
      } else {
        gInterpreter->ProcessLine(Form("%s(\"%s\", %i, %lld, 0, %i, \"%s\");",
                                       function, config.name_.Data(), mode, max_entries, n_threads, out_tag.Data()));
      }
    }
  }

  if(processes > 1) {
    while(n_running() > 0) sleep(10);
  }
  printf("Finished histogramming!\n");

  return 0;
}
