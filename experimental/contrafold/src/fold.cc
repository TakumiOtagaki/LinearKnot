#include "exact_spans.hh"
#include "fold.hh"
#include "contrafold_context.hh"
#include "scfg2/api/beam_detail.hh"
#include "scfg2/api/detail.hh"
#include "scfg2/beam/retained_outside.hh"
#include "scfg2/engine/chosen_pair_output.hh"
#include "scfg2/engine/compact_choice_map.hh"
#include "scfg2/engine/outside.hh"
#include "scfg2/engine/outside_marginals.hh"
#include "scfg2/engine/run_schedule.hh"

namespace linearknot_experiment {
namespace sc = cparty::scfg2;
using LoopContext = sc::replay::ContrafoldContext<true>;
class FoldContext final : public LoopContext {
public:
  explicit FoldContext(sc::weights::RuntimeSnapshot &owner)
      : LoopContext(owner), sequence(owner.sequence()) {}
  const std::string &sequence;
};
}  // namespace linearknot_experiment

namespace cparty::scfg2::engine {
// The forward search, ranking pilot, traceback and retained outside replay
// all instantiate this same local-weight provider.
template <>
class AllLocalWeightModel<linearknot_experiment::FoldContext> : public LocalWeightModel {
public:
  using Context = linearknot_experiment::FoldContext;
  explicit AllLocalWeightModel(const Context *ctx) : ctx_(ctx), loops_(ctx) {}

  double log_weight_for(const deductions::Deduction &d) const {
    const double loop = loops_.log_weight_for(d);
    if (!std::isfinite(loop)) return loop;
    return loop + ctx_->generated_pair_score(d, ctx_->sequence);
  }
  double context_weight_for(const deductions::Deduction &d) const { return log_weight_for(d); }
  weights::LogWeight local_weight_for(const deductions::Deduction &d) const { return {log_weight_for(d)}; }
  double weight_for(const deductions::Deduction &d) const override { return std::exp(log_weight_for(d)); }

private:
  const Context *ctx_;
  AllLocalWeightModel<linearknot_experiment::LoopContext> loops_;
};
}  // namespace cparty::scfg2::engine

namespace linearknot_experiment {
FoldResult contrafold_fold(const std::string &sequence, const std::string &scaffold,
                           const sc::api::BeamConfig *beam, bool want_structure, bool want_pairs) {
  std::string error;
  if (!sc::api::detail::validate_session_inputs(sequence, scaffold, &error) ||
      (beam && !sc::api::detail::validate_beam_config(*beam, &error)))
    throw std::invalid_argument(error);
  sc::weights::RuntimeSnapshot owner(sequence, scaffold);
  if (owner.sequence().find_first_not_of("ACGU") != std::string::npos)
    throw std::invalid_argument("CONTRAfold requires unambiguous RNA bases");
  if (std::abs(owner.parameters().temperature - 37.) > 1e-9)
    throw std::invalid_argument("CONTRAfold requires 37 C");
  FoldContext ctx(owner);
  using Sum = sc::semirings::LogSumExpSemiring;
  using Max = sc::semirings::LogMaxSemiring;
  const auto n = owner.length();
  const sc::deductions::ItemKey root{sc::grammar::NonTerminal::W, 1, n, -1, -1};
  FoldResult out{};
  out.scaffold_pair_score = ctx.scaffold_pair_score();
  out.scaffold_pair_energy = owner.partition_free_energy_from_log_weight(out.scaffold_pair_score);
  const auto partition = [&](const auto &chart) {
    out.log_partition = chart.get(root);
    if (!std::isfinite(out.log_partition)) throw std::runtime_error("unreachable partition root");
    out.ensemble_energy = owner.partition_free_energy_from_log_weight(out.log_partition);
  };
  const auto best = [&](const auto &chart, const auto &choices) {
    const double score = chart.get(root);
    if (!std::isfinite(score)) throw std::runtime_error("unreachable Viterbi root");
    out.best_energy = owner.partition_free_energy_from_log_weight(score);
    const auto trace = sc::engine::collect_chosen_pair_output(root, choices, ctx);
    out.structure = sc::api::detail::compose_union_structure(scaffold,
        sc::api::detail::render_generated_structure(n, trace.pairs, ctx));
  };
  const auto pairs = [&](const auto &inside, const auto &beta) {
    const auto marginal = sc::engine::collect_outside_marginals_by_item(inside,
        [&](const auto &item, double alpha) -> std::optional<double> {
          const double mass = alpha + beta.get(item) - out.log_partition;
          if (!std::isfinite(mass)) return std::nullopt;
          return std::exp(mass);
        }, n, ctx);
    if (!marginal.ok) throw std::runtime_error(marginal.error);
    for (const auto &p : marginal.pairs)
      out.pairs.push_back({p.i, p.j, p.round_probability, p.square_probability, p.union_probability});
  };

  if (beam) {
    const auto ranking = sc::api::detail::prepare_beam_ranking(ctx, n, *beam);
    if (want_structure) {
      auto run = sc::replay::run_w_final_vp_wmbp_online_viterbi_stored<
          Max, sc::engine::CompactChoiceMap<double>>(ctx, n, ranking.widths, ranking.ranking);
      best(run.dp.chart, run.choices);
    }
    if (want_pairs) {
      sc::beam::RetainedRuleAdmission<Sum> rules;
      auto run = sc::replay::run_w_final_vp_wmbp_online_observed<Sum>(
          ctx, n, ranking.widths, rules, ranking.ranking);
      partition(run.chart);
      rules.finish(run.chart);
      sc::beam::RetainedOutsideProgram<Sum, FoldContext> program(
          n, run.chart, ctx, rules, ranking.widths, ranking.ranking);
      pairs(run.chart, program.outside(root).beta);
    } else {
      partition(sc::replay::run_w_final_vp_wmbp_online<Sum>(
          ctx, n, ranking.widths, ranking.ranking).chart);
    }
  } else {
    using N = sc::grammar::NonTerminal;
    using Item = sc::deductions::ItemKey;
    using Chart = sc::engine::Chart<double>;
    ExactSpans spans(ctx);
    sc::engine::AllLocalWeightModel<FoldContext> model(&ctx);
    sc::replay::ExactNumericSplitScratch scratch;
    std::vector<sc::deductions::Deduction> buffer;
    std::vector<cand_pos_t> positions;

    // Max and sum have the same zero. In the reverse pass the inside
    // chart is complete, and every queried child precedes its parent.
    auto generate = [&](const Item &item, const Chart &chart) {
      buffer.clear();
      if (item.nonterminal == N::VPL || item.nonterminal == N::WMBW) {
        // VPL needs VP(k,j), WMBW needs WI(k+1,j). Preserve increasing k.
        positions.clear();
        const bool vpl = item.nonterminal == N::VPL;
        const N child = vpl ? N::VP : N::WI;
        const bool indexed = chart.for_each_live_primary_start_union(
            child, item.j, child, item.j, item.i + (vpl ? 1 : 2), item.j - (vpl ? 1 : 0),
            [&](cand_pos_t p) { positions.push_back(vpl ? p : p - 1); });
        sc::deductions::append_exact_basic_deductions_for_item(
            buffer, item, ctx, indexed ? &positions : nullptr);
      } else if (scratch.supports_item(item.nonterminal)) {
        scratch.prepare<Sum>(item, chart, ctx);
        const auto views = scratch.views();
        sc::deductions::append_exact_basic_deductions_for_item(buffer, item, ctx, nullptr, &views);
      } else {
        sc::deductions::append_exact_basic_deductions_for_item(buffer, item, ctx);
      }
      return sc::replay::ExactDeductionBufferView{buffer};
    };

    Chart inside(Sum::zero(), nullptr, n);
    auto forward = [&](auto observe) {
      auto allow = [](const auto &) { return true; };
      auto noop = [](const auto &...) {};
      sc::replay::RuntimeProductContribution<Sum, true> product;
      spans.visit(false, [&](const Item &item) {
        sc::replay::update_w_final_exact_dp_item_with_provider_and_contribution<Sum>(
            item, inside, model, generate, allow, observe, noop, noop, product);
      });
    };
    if (want_structure) {
      // Reuse the local score and the admitted children for Viterbi.
      Chart maxima(Max::zero(), nullptr, n);
      sc::engine::ChoiceMap<double> choices;
      forward([&](const Item &item, const auto &d, double, const Chart &, auto local) {
        double score = Max::from_weight(local);
        for (std::size_t c = 0; c < d.child_count; ++c)
          score = Max::times(score, maxima.get(d.children[c].item));
        if (score > maxima.get(item)) {
          maxima.set(item, score);
          choices.observe(item, d, score, [](double a, double b) { return a > b; });
        }
      });
      best(maxima, choices);
    } else {
      forward([](const auto &...) {});
    }
    partition(inside);
    if (want_pairs) {
      Chart beta(Sum::zero(), nullptr, n);
      beta.set(root, Sum::one());
      const auto weight = [&](const auto &d) { return model.local_weight_for(d); };
      spans.visit(true, [&](const Item &item) {
        const auto b = beta.get(item);
        if (Sum::is_zero(b)) return;
        for (const auto &d : generate(item, inside)) {
          sc::engine::require_legacy_span_schedule_support(d);
          // Zero inside mass implies zero marginal even with positive outside mass.
          bool dead = false;
          for (std::size_t c = 0; c < d.child_count; ++c)
            if (Sum::is_zero(inside.get(d.children[c].item))) {
              dead = true;
              break;
            }
          if (!dead)
            sc::engine::propagate_outside_deduction<Sum>(
                d, inside, b, &beta, weight, sc::engine::RuntimeDeductionChildItem{});
        }
      });
      pairs(inside, beta);
    }
  }
  return out;
}
}  // namespace linearknot_experiment
