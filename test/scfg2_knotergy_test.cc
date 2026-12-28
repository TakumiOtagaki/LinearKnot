#include "scfg2/api/structure.hh"
#include "scfg2/api/beam.hh"
#include <cmath>
#include <cstdlib>
#include <stdexcept>
using namespace cparty::scfg2::api;
static void check(bool ok) { if (!ok) throw std::runtime_error("Knotergy convention mismatch"); }
static void near(double a, double b) { check(std::abs(a-b)<1e-8); }

int main() {
  setenv("CPARTY_FIXED_ENERGY_PARAM_FILE","params/rna_Turner04.par",1);
  const auto convention=EnergyConvention::Knotergy;
  ExactSession standard("GGAACC",".(...)");
  check(!standard.evaluate_energy("[...].").reachable);
  for (bool swap : {false,true}) {
    std::string g=swap?".(...)":"(...).", h=swap?"[...].":".[...]";
    auto fixed=score_structure("GGAACC",g,h);
    check(fixed.ok);
    near(fixed.energy,3.66);
    near(fixed.breakdown.band_penalty,4.92);
    ExactSession exact("GGAACC",g,convention);
    auto target=exact.evaluate_energy(h);
    check(target.ok && target.reachable);
    near(target.energy,3.66);
    BeamConfig config;
    config.energy_convention=convention;
    BeamSession beam("GGAACC",g,config);
    near(exact.inside().ensemble_free_energy,beam.inside().ensemble_free_energy);
    near(exact.viterbi().energy,beam.viterbi().energy);
    double p=exact.probability(h).probability;
    near(p,swap?0.94391698243128075:0.8212999671395474);
    for (auto pairs : {exact.outside().pair_probabilities,beam.outside().pair_probabilities}) {
      double marginal=0;
      for(auto pair:pairs) if (pair.i==(swap?1:2) && pair.j==pair.i+4) marginal=pair.union_probability;
      near(p,marginal);
    }
  }
  check(!standard.evaluate_energy("[...].").reachable);
  check(!score_structure("GGAACC","(...).","[...].").ok);
  check(!score_structure("GGAACC","(....]","......").ok);
  check(!score_structure("GGAACC","......","...").ok);
  check(!score_structure("GGAACC","(..)..","......").ok);
  check(!score_structure("AAAAAA","(...).","......").ok);
  {
    std::string seq="CGCCGGGCACCUUUCAAGGGGUUCCAUCUCCGAGGGUGC";
    std::string a="....((...((.......)).......))..........";
    std::string b=".............[[......[[.........]]]]...";
    near(score_structure(seq,a,b).energy,2.745);
    near(score_structure(seq,b,a).energy,2.745);
    auto constrained=ExactSession(seq,a,convention).evaluate_energy(b);
    check(constrained.ok && !constrained.reachable);
  }
  near(score_structure("G"+std::string(31,'A')+"C", "("+std::string(31,'.')+")",
                       std::string(33,'.')).energy,6.63);
  {
    // The inner and outer pairs of the second band enclose 33 unpaired bases.
    std::string seq="CUAACCAGCCCCAGUCGAGAGUCAGAGGUGACCUAUUAGAGUAGCCGGGCAAUCCGGCG";
    std::string a="......................(....(.........................)..)..";
    std::string b="..[.........[...............].......................]......";
    near(ExactSession(seq,a,convention).evaluate_energy(b).energy,11.8944);
    near(score_structure(seq,a,b).energy,11.8944);
  }
  std::string s="GAAAGAAAGAAACAAACAAAC",g="(...(.......).......)",h="........[.......]....";
  near(ExactSession(s,g,convention).evaluate_energy(h).energy,21.93);
  near(ExactSession(s,g).evaluate_energy(h).energy,22.86);
}
