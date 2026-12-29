#pragma once

#include "scfg2/deductions/generate_exact_basic.hh"
#include "scfg2/engine/basic_schedule.hh"

#include <cstddef>
#include <stdexcept>
#include <vector>

namespace linearknot_experiment {

// Specific to a noncrossing scaffold and the weakly closed WMB grammar.
// Cuts are numbered 0..n. Two cuts bound a closed interval iff the innermost
// fixed pair covering each cut is the same (0 outside all fixed pairs).
class ClosedSpans {
 public:
  explicit ClosedSpans(const cparty::scfg2::deductions::PairabilityContext &ctx)
      : owner_(ctx.sequence_length() + 1) {
    const auto n = ctx.sequence_length();
    std::vector<cand_pos_t> stack{0}, counts(n + 1);
    counts[0] = 1;
    std::size_t pairs = 0;
    for (cand_pos_t j = 1; j <= n; ++j) {
      const auto mate = ctx.pair_partner(j);
      if (mate > j) stack.push_back(j);
      if (mate > 0 && mate < j) {
        if (stack.back() != mate) throw std::logic_error("non-laminar scaffold");
        stack.pop_back();
      }
      owner_[j] = stack.back();
      pairs += counts[owner_[j]]++;
    }

    // Bound the auxiliary list, not the number of admissible intervals.
    // For dense inputs use the owner test during traversal instead.
    if (pairs > 64 * static_cast<std::size_t>(n)) return;
    starts_.resize(n + 1);
    std::vector<cand_pos_t> head(n + 1), next(n + 1);
    for (cand_pos_t j = n; j >= 0; --j) {
      next[j] = head[owner_[j]];
      head[owner_[j]] = j;
    }
    for (cand_pos_t a = 0; a < n; ++a) {
      starts_[1].push_back(a + 1);  // WI and WIP also admit singletons.
      for (auto b = next[a]; b > 0; b = next[b])
        if (b > a + 1) starts_[b - a].push_back(a + 1);
    }
  }

  bool admits(cand_pos_t i, cand_pos_t j) const {
    return i == j || owner_[i - 1] == owner_[j];
  }

  const std::vector<cand_pos_t> *starts(cand_pos_t span) const {
    return starts_.empty() ? nullptr : &starts_[span];
  }

 private:
  std::vector<cand_pos_t> owner_;
  std::vector<std::vector<cand_pos_t>> starts_;
};

class ExactSpans {
  using N = cparty::scfg2::grammar::NonTerminal;
  using Item = cparty::scfg2::deductions::ItemKey;
  using Context = cparty::scfg2::deductions::PairabilityContext;

 public:
  explicit ExactSpans(const Context &ctx)
      : ctx_(ctx), n_(ctx.sequence_length()), closed_(ctx), outer_(n_ + 1), last_(n_ + 1) {
    if (ctx.wmb_closure_policy() != cparty::scfg2::WmbClosurePolicy::RequireWeakClosure)
      throw std::logic_error("exact span selection requires closed WMB");
    // W only changes its start in the suffix of a root decomposition.
    outer_[1] = true;
    for (cand_pos_t k = 1; k < n_; ++k)
      outer_[k + 1] = cparty::scfg2::deductions::root_wmb_open(ctx, 1, k) > 0;

    // Only VM(i-1,e) can introduce WM(i,k-1), with k <= e-turn-1.
    // Recursive WM children retain i and end earlier.
    for (cand_pos_t i = 2; i <= n_; ++i) {
      for (cand_pos_t e = n_; e >= i; --e) {
        if (cparty::scfg2::deductions::exact_v_family_active(ctx, i - 1, e)) {
          last_[i] = e - ctx.turn() - 2;
          break;
        }
      }
    }
  }

  // Preserve the canonical order, including same-span BE anchors and ties.
  template <class Fn>
  void visit(bool reverse, Fn fn) const {
    constexpr auto order = cparty::scfg2::engine::basic_exact_span_family_order();
    for (cand_pos_t step = 1; step <= n_; ++step) {
      const auto span = reverse ? n_ - step + 1 : step;
      for (std::size_t f = 0; f < order.size(); ++f) {
        const auto nt = order[reverse ? order.size() - 1 - f : f];
        // WM branches and their concatenations/extensions preserve closure.
        // Partial band chains WMBP and WMBW need not be closed.
        const bool closed = nt == N::WI || nt == N::WIP || nt == N::V || nt == N::VM ||
                            nt == N::WM || nt == N::WMp || nt == N::WMv || nt == N::WMB;
        const auto *list = closed ? closed_.starts(span) : nullptr;
        const auto count = list ? static_cast<cand_pos_t>(list->size()) : n_ - span + 1;
        for (cand_pos_t t = 0; t < count; ++t) {
          const auto pos = reverse ? count - 1 - t : t;
          const auto i = list ? (*list)[pos] : pos + 1;
          const auto j = i + span - 1;
          if (closed && !list && !closed_.admits(i, j)) continue;
          if (nt == N::WM && j > last_[i]) continue;
          if (nt == N::W && !outer_[i]) continue;
          if (nt == N::BE) {
            if (ctx_.pair_partner(i) != j) continue;
            for (cand_pos_t h = 0; h < span; ++h) {
              const auto ip = reverse ? j - h : i + h;
              const auto jp = ctx_.pair_partner(ip);
              if (jp > ip && jp <= j) fn(Item{nt, i, j, ip, jp});
            }
          } else {
            const Item item{nt, i, j, -1, -1};
            if (reverse || active(item)) fn(item);
          }
        }
      }
    }
  }

 private:
  bool active(const Item &item) const {
    using namespace cparty::scfg2::deductions;
    const auto i = item.i, j = item.j;
    switch (item.nonterminal) {
      case N::V:
      case N::VM: return exact_v_family_active(ctx_, i, j);
      case N::VP: return exact_vp_public_item_active(item, ctx_);
      case N::WMBP: return exact_wmbp_item_active(item, ctx_);
      case N::WMBW: return exact_round_pseudoloop_region_active(ctx_, i, j);
      case N::WMB: return exact_completed_wmb_parent_active(ctx_, i, j);
      case N::VPL: return exact_round_open_family_active(ctx_, i, j) && ctx_.pair_round(j) < 0;
      case N::VPR: return exact_round_open_family_active(ctx_, i, j) && ctx_.pair_round(j) < j;
      default: return true;
    }
  }

  const Context &ctx_;
  cand_pos_t n_;
  ClosedSpans closed_;
  std::vector<bool> outer_;
  std::vector<cand_pos_t> last_;
};

}  // namespace linearknot_experiment
