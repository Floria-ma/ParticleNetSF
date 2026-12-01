#ifndef MASSCONSISTENCYCUT_INCLUDE
#define MASSCONSISTENCYCUT_INCLUDE

// Mass-consistency cut between the soft-drop mass and the ParT mass:
//   massCons_low * m_ParT < (m_SD + massCons_offset) < massCons_high * m_ParT
//
// note: shared by makeMassComparison.C and makeLowSdmassParT.C, so that both macros
//       apply (and draw) exactly the same cut; change the values here only.

#include "TString.h"
#include "configuration.h"

const double massCons_offset = 10.;
const double massCons_low    = 0.8;
const double massCons_high   = 1.2;
const double sdmassCut       = 50.;  

// selection string for the events passing the mass-consistency cut
inline TString massConsistencyCutString(TString br_sd, TString br_part){
  TString sdShifted = "(" + br_sd + "+" + conf::convertFloatToTString(massCons_offset) + ")";
  return "(" + sdShifted + ">" + conf::convertFloatToTString(massCons_low) + "*" + br_part
         + " && " + sdShifted + "<" + conf::convertFloatToTString(massCons_high) + "*" + br_part + ")";
}

// label of the cut, as written on the plots
inline TString massConsistencyCutLabel(){
  return Form("%.1f < (m_{SD}+%.0f)/m_{ParT} < %.1f", massCons_low, massCons_offset, massCons_high);
}

// selection string for a simple SD mass cut, for comparison with the mass-consistency cut
inline TString sdmassCutString(TString br_sd, double sdmassCut){
  return "(" + br_sd + ">" + conf::convertFloatToTString(sdmassCut) + ")";
}
#endif
