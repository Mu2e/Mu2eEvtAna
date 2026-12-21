#ifndef __MU2E_EVT_ANA_UTILS_C__
#define __MU2E_EVT_ANA_UTILS_C__
#include "datasets.C"
#include <fstream>
#include <sstream>
#include <algorithm>
#include <map>
#include <vector>
#include "TFile.h"
#include "TKey.h"

/**
 * Root directory of the Mu2eEvtAna package (the directory holding scripts/, data/, file_lists/ ...).
 * Resolved in this order so the macros work from a work-area clone and from a read-only install (e.g. a musing):
 *   1. environment variable MU2EEVTANA_DIR (a Mu2eEvtAna directory)
 *   2. the directory containing this macro file (scripts/..)
 *   3. ${MUSE_WORK_DIR}/Mu2eEvtAna
 * Nothing is ever written under this directory.
 */
TString Mu2eEvtAnaDir() {
  static TString root = "";
  if(root != "") return root;
  auto valid = [](const TString& dir) { return dir != "" && !gSystem->AccessPathName(dir + "/scripts/utils.C"); };
  TString dir = gSystem->Getenv("MU2EEVTANA_DIR");
  gSystem->ExpandPathName(dir);
  if(!valid(dir)) {
    dir = gSystem->DirName(gSystem->DirName(__FILE__)); // <root>/scripts/utils.C -> <root>
    if(!gSystem->IsAbsoluteFileName(dir)) dir = gSystem->PrependPathName(gSystem->pwd(), dir);
  }
  if(!valid(dir)) {
    const TString muse_dir = gSystem->Getenv("MUSE_WORK_DIR");
    dir = (muse_dir != "") ? muse_dir + "/Mu2eEvtAna" : TString("");
  }
  if(!valid(dir)) {
    printf("Mu2eEvtAnaDir: cannot locate the Mu2eEvtAna package (set MU2EEVTANA_DIR)\n");
    return "";
  }
  root = dir;
  return root;
}

/**
 * Get the input file list path for a given dataset
 */
TString GetDatasetFileList(TString dataset_name) {
  for(auto config : DATA::datasets()) {
    if(config.name_ == dataset_name) {
      const TString dir = Mu2eEvtAnaDir();
      return Form("%s/file_lists/%s.files", dir.Data(), config.full_name_.Data());
    }
  }
  return "";
}

/**
 * Check whether the given name corresponds to a known dataset
 */
bool IsKnownDataset(TString name) {
  for(auto config : DATA::datasets()) {
    if(config.name_ == name) return true;
  }
  return false;
}

/**
 * Resolve an input specification into something Mu2eEvtAna::AddFile can read.
 * The input can be:
 *   - a known dataset name  --> the corresponding file list
 *   - a single ntuple file  (*.root, local path or xrootd URL)
 *   - a file list of ntuples (any other existing file)
 * Returns "" if the input cannot be resolved.
 */
TString ResolveInput(TString input) {
  if(input == "") return "";
  TString file_list = GetDatasetFileList(input);
  if(file_list != "") return file_list;
  // not a dataset name, so treat it as a file path
  if(input.BeginsWith("root://") || input.BeginsWith("http://") || input.BeginsWith("https://")) return input;
  if(!gSystem->AccessPathName(input)) return input; // file exists locally
  cout << "Input " << input << " is neither a known dataset nor an existing file!" << endl;
  return "";
}

/**
 * Default output name tag for a given input specification:
 *   - the dataset name for a known dataset
 *   - the file name without its directory or extension otherwise
 */
TString DefaultNameTag(TString input) {
  if(IsKnownDataset(input)) return input;
  TString tag = gSystem->BaseName(input.Data());
  if(tag.EndsWith(".root" )) tag.Remove(tag.Length()-5);
  if(tag.EndsWith(".files")) tag.Remove(tag.Length()-6);
  tag.ReplaceAll("/", "_"); // just in case
  tag.ReplaceAll(" ", "_");
  return tag;
}

/**
 * Read the non-empty lines of a file list.
 * A single ntuple file (*.root, local path or xrootd URL) is treated as a list of one file.
 */
vector<string> ReadFileList(TString file_list) {
  vector<string> lines;
  if(file_list.EndsWith(".root")) {
    lines.push_back(file_list.Data());
    return lines;
  }
  ifstream infile(file_list);
  if(!infile.is_open()) {
    cout << "Error: cannot open file list " << file_list << endl;
    return lines;
  }
  string line;
  while(getline(infile, line)) {
    if(!line.empty()) lines.push_back(line);
  }
  infile.close();
  return lines;
}

/**
 * Split a list of files into N parts, writing each part to <output_dir>/<prefix>_thread_<i>.files.
 * The files are distributed as evenly as possible: each part gets N(files)/N(parts) files, with the
 * first N(files)%N(parts) parts getting one extra. N(parts) is reduced to N(files) if needed, so no
 * part is empty. Returns a vector of output file paths.
 */
vector<TString> SplitFileList(const vector<string>& lines, int n_parts, TString output_dir, TString prefix) {
  const int n_total = lines.size();
  if(n_total == 0) {
    cout << "Warning: no files to split" << endl;
    return {};
  }

  if(n_parts < 1) n_parts = 1;
  if(n_parts > n_total) n_parts = n_total;

  gSystem->Exec(Form("[ ! -d %s ] && mkdir -p %s", output_dir.Data(), output_dir.Data()));

  const int base_per_part = n_total / n_parts;
  const int leftover      = n_total % n_parts;

  vector<TString> output_files;
  int start = 0;
  for(int part = 0; part < n_parts; ++part) {
    const int end = start + base_per_part + (part < leftover ? 1 : 0); // end index, not included in this part

    TString output_file = Form("%s/%s_thread_%i.files", output_dir.Data(), prefix.Data(), part);
    ofstream outfile(output_file); // truncates any old file
    for(int i = start; i < end; ++i) {
      outfile << lines[i] << endl;
    }
    outfile.close();

    output_files.push_back(output_file);
    start = end;
  }

  return output_files;
}

vector<TString> SplitFileList(TString file_list, int n_parts, TString output_dir, TString prefix) {
  const vector<string> lines = ReadFileList(file_list);
  if(lines.empty()) cout << "Warning: file list " << file_list << " is empty" << endl;
  return SplitFileList(lines, n_parts, output_dir, prefix);
}

/**
 * Submit a ROOT batch job for a specific analyzer function with given parameters
 */
void SubmitJob(TString job_cmd, TString log_file, TString dataset_name, int thread_id = -1) {
  gSystem->Exec(Form("[ ! -d log ] && mkdir log"));
  TString full_cmd = Form("%s >| %s 2>&1 &", job_cmd.Data(), log_file.Data());
  cout << "Submitting job" << (thread_id >= 0 ? Form(" (thread %d)", thread_id) : "")
       << ": " << full_cmd << endl;
  gSystem->Exec(full_cmd.Data());
}

/**
 * Wait for all current analyzer processes to complete
 */
int CountAnalyzerProcesses() {
  TString cmd = "ps -eo user,args | grep -E 'functions\\.C' | grep -v grep | wc -l";
  TString res = gSystem->GetFromPipe(cmd);
  int count = res.Atoi() > 0 ? res.Atoi() : 0;
  return count > 0 ? count : 0;
}

void WaitJobs() {
  int procs = CountAnalyzerProcesses();
  printf("\n");
  while(procs > 0) {
    printf("\033[32mWaiting for analyzer processes to complete, %2i remaining\033[0m\r", procs);
    sleep(10);
    procs = CountAnalyzerProcesses();
  }
  printf("\n");
}

/**
 * hadd cannot merge TNamed records (the selection config, its set index, the preselection), so it writes one
 * copy per input as successive cycles. They are identical across the inputs, so keep only the newest cycle.
 */
void KeepLatestRecords(TString file_name, const char* dir_name = "Ana") {
  TFile* file = TFile::Open(file_name, "UPDATE");
  if(!file || file->IsZombie()) return;
  TDirectory* dir = file->GetDirectory(dir_name);
  if(dir) {
    std::map<std::string, short> newest;
    std::vector<std::pair<std::string, short>> records;
    for(auto* obj : *dir->GetListOfKeys()) {
      auto* key = (TKey*) obj;
      if(TString(key->GetClassName()) != "TNamed") continue;
      records.emplace_back(key->GetName(), key->GetCycle());
      newest[key->GetName()] = std::max(newest[key->GetName()], key->GetCycle());
    }
    for(const auto& rec : records) {
      if(rec.second != newest[rec.first]) dir->Delete(Form("%s;%i", rec.first.c_str(), (int) rec.second));
    }
  }
  file->Close();
}

/**
 * Merge output files using hadd
 */
int MergeOutputFiles(TString output_file, TString merge_list_file) {
  TString cmd = Form("bash %s/scripts/merge_hist_files.sh %s %s -f -c",
                     Mu2eEvtAnaDir().Data(), output_file.Data(), merge_list_file.Data());
  const int status = gSystem->Exec(cmd.Data());
  if(status == 0) KeepLatestRecords(output_file);
  return status;
}

#endif
