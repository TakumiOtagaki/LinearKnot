#include "exact_spans.hh"
#include "fold.hh"
#include "scfg2/geometry/static_scaffold_geometry.hh"

#include <stdexcept>
#include <string>
#include <vector>

namespace {
namespace sc = cparty::scfg2;

struct Geometry : sc::deductions::PairabilityContext {
  explicit Geometry(const std::string &g) : n(g.size()), tree(g, n) {}
  cand_pos_t sequence_length() const override { return n; }
  cand_pos_t turn() const override { return 3; }
  cand_pos_t pair_partner(cand_pos_t i) const override { return tree.partner(i); }
  cand_pos_t unpaired_prefix(cand_pos_t) const override { return 0; }
  bool can_pair(cand_pos_t, cand_pos_t) const override { return false; }
  cand_pos_t n;
  sc::geometry::StaticScaffoldGeometry tree;
};

void check(const std::string &g, bool indexed) {
  Geometry ctx(g);
  linearknot_experiment::ClosedSpans spans(ctx);
  for (int len = 1; len <= ctx.n; ++len) {
    std::vector<cand_pos_t> expected;
    for (int i = 1; i <= ctx.n - len + 1; ++i) {
      const int j = i + len - 1;
      const bool allowed = i == j || ctx.tree.weakly_closed(i, j);
      if (allowed) expected.push_back(i);
      if (allowed != spans.admits(i, j)) throw std::logic_error("wrong cut owner");
    }
    const auto *list = spans.starts(len);
    if (indexed != (list != nullptr) || (list && *list != expected))
      throw std::logic_error("wrong span list or traversal order");
  }
}

void enumerate(const std::string &g, int depth) {
  if (!depth && !g.empty()) check(g, true);
  if (g.size() == 10) return;
  enumerate(g + '.', depth);
  if (depth) enumerate(g + ')', depth - 1);
  if (g.size() + depth + 2 <= 10) enumerate(g + '(', depth + 1);
}
}  // namespace

int main() {
  using linearknot_experiment::contrafold_fold;
  const std::string seq = "GGGGGAACCAACCCGGGGGAACCAACCC";
  const std::string g = "((.....)).....((.....)).....";
  const auto all = contrafold_fold(seq, g, nullptr, true, true);
  const auto pairs = contrafold_fold(seq, g, nullptr, false, true);
  const auto best = contrafold_fold(seq, g, nullptr, true, false);
  if (all.log_partition != pairs.log_partition || all.log_partition != best.log_partition ||
      all.structure != best.structure || all.best_energy != best.best_energy ||
      all.pairs.empty() || all.pairs.size() != pairs.pairs.size())
    throw std::logic_error("inconsistent exact outputs");
  for (std::size_t i = 0; i < all.pairs.size(); ++i) {
    const auto &a = all.pairs[i];
    const auto &b = pairs.pairs[i];
    if (a.i != b.i || a.j != b.j || a.round_probability != b.round_probability ||
        a.square_probability != b.square_probability || a.union_probability != b.union_probability)
      throw std::logic_error("inconsistent exact marginals");
  }

  enumerate("", 0);
  check(std::string(127, '.'), true);
  check(std::string(128, '.'), false);
  check("(" + std::string(140, '.') + ")", false);
}
