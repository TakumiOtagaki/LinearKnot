#pragma once

#include "scfg2/api/beam.hh"

namespace linearknot_experiment {

struct FoldResult {
  double scaffold_pair_score;
  double scaffold_pair_energy;
  double log_partition;
  double ensemble_energy;
  double best_energy;
  std::string structure;
  std::vector<cparty::scfg2::api::PairProbability> pairs;
};

// A null beam requests the exact schedule. The probe can skip Viterbi while
// fold can skip the reverse pass if no pair probabilities were requested.
FoldResult contrafold_fold(const std::string &sequence, const std::string &scaffold,
                           const cparty::scfg2::api::BeamConfig *beam,
                           bool want_structure, bool want_pairs);

}  // namespace linearknot_experiment
