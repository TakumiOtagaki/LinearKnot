#ifndef CPARTY_SCFG2_API_STRUCTURE_HH
#define CPARTY_SCFG2_API_STRUCTURE_HH

#include <limits>
#include <string>

namespace cparty::scfg2::api {

// All contributions in kcal/mol. Pseudoknot branch/closing costs on a
// band-spanning multiloop belong to band_multiloop, not multiloop.
struct EnergyBreakdown {
  double hairpin = 0;
  double stacking = 0;
  double internal_loop = 0;
  double exterior = 0;
  double multiloop = 0;
  double pk_initiation = 0;
  double band_penalty = 0;
  double pk_unpaired = 0;
  double nested_region = 0;
  double band_multiloop = 0;
  double pk_stacking = 0;
  double pk_internal_loop = 0;

  double total() const {
    return hairpin + stacking + internal_loop + exterior + multiloop +
           pk_initiation + band_penalty + pk_unpaired + nested_region +
           band_multiloop + pk_stacking + pk_internal_loop;
  }
};

struct StructureEnergy {
  bool ok = false;
  std::string error;
  double energy = std::numeric_limits<double>::quiet_NaN();
  EnergyBreakdown breakdown;
};

// Direct Turner/DP09 score of two disjoint noncrossing layers. No inference,
// normalization or assumption that the folding grammar can derive this map.
// Use ExactSession::evaluate_energy for a constrained grammar evaluation.
StructureEnergy score_structure(const std::string &sequence,
                                const std::string &scaffold,
                                const std::string &additional);

}  // namespace cparty::scfg2::api
#endif
