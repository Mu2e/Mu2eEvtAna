// Print the variables available to JSON selection sets:
//   root.exe -q -b ${MUSE_WORK_DIR}/Mu2eEvtAna/scripts/list_selection_variables.C
#include "Mu2eEvtAna/scripts/functions.C"

void list_selection_variables() {
  Mu2eEvtAna::ConvAna ana(-1); // loads the Mu2eEvtAna library
  Mu2eEvtAna::SelectionConfig::PrintVariables();
}
