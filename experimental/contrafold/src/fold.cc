#include <algorithm>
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
    const auto schedule = sc::engine::build_pkfree_basic_exact_schedule(n, ctx);
    const auto allow = [](const auto &) { return true; };
    const auto options = sc::replay::ExactExecutionOptions::numeric();
    if (want_structure) {
      auto run = sc::replay::run_w_final_exact_viterbi_schedule_with_context<Max>(
          schedule, ctx, allow, options);
      best(run.chart, run.choices);
    }
    const auto inside = sc::replay::run_w_final_exact_dp_schedule<Sum>(
        schedule, ctx, allow, [](const auto &...) {}, options);
    partition(inside);
    if (want_pairs) {
      sc::engine::AllLocalWeightModel<FoldContext> model(&ctx);
      const auto weight = [&](const auto &d) { return model.local_weight_for(d); };
      // This consumer only observes marginals. A state without a derivation
      // has zero posterior, even if its raw outside weight would be positive.
      sc::replay::ExactNumericSplitScratch scratch;
      std::vector<sc::deductions::Deduction> buffer;
      const auto generate = [&](const auto &item) {
        buffer.clear();
        if (scratch.supports_item(item.nonterminal)) {
          scratch.prepare<Sum>(item, inside, ctx);
          const auto views = scratch.views();
          sc::deductions::append_exact_basic_deductions_for_item(buffer, item, ctx, nullptr, &views);
        } else {
          sc::deductions::append_exact_basic_deductions_for_item(buffer, item, ctx);
        }
        const auto dead = [&](const auto &d) {
          sc::engine::require_legacy_span_schedule_support(d);
          for (std::size_t i = 0; i < d.child_count; ++i)
            if (Sum::is_zero(inside.get(d.children[i].item))) return true;
          return false;
        };
        buffer.erase(std::remove_if(buffer.begin(), buffer.end(), dead), buffer.end());
        return sc::replay::ExactDeductionBufferView{buffer};
      };
      const auto beta = sc::engine::run_regenerated_outside<Sum>(schedule, inside, root, generate,
          weight, sc::engine::RuntimeDeductionChildItem{}, [](const auto &, double) {}, n);
      pairs(inside, beta);
    }
  }
  return out;
}
}  // namespace linearknot_experiment
