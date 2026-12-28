// Tabular interface for independent fixed-structure cross-checks.
#include "scfg2/api/exact.hh"
#include "scfg2/api/structure.hh"
#include <iomanip>
#include <iostream>
int main(int argc, char **argv) {
  using namespace cparty::scfg2::api;
  const bool grammar = argc == 2 && std::string(argv[1]) == "--grammar";
  std::string s,g,h;
  std::cout << std::setprecision(17);
  while (std::cin >> s >> g >> h) {
    auto fixed = score_structure(s,g,h);
    if (!fixed.ok) { std::cerr << fixed.error << '\n'; return 2; }
    std::cout << fixed.energy << " " << fixed.breakdown.band_penalty;
    if (grammar) {
      auto t = ExactSession(s,g,EnergyConvention::Knotergy).evaluate_energy(h);
      if (!t.ok) { std::cerr << t.error << '\n'; return 2; }
      if (t.reachable) std::cout << " " << t.energy;
      else std::cout << " NA";
    }
    std::cout << '\n';
  }
}
