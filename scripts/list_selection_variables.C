// Print the variables available to JSON selection sets:
//   root.exe -q -b <path to Mu2eEvtAna>/scripts/list_selection_variables.C
#include "functions.C"

void list_selection_variables() {
  Mu2eEvtAna::ConvAna ana(-1); // loads the Mu2eEvtAna library
  Mu2eEvtAna::SelectionConfig::PrintVariables();
}
