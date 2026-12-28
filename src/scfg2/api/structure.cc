#include "scfg2/api/structure.hh"
#include "scfg2/api/detail.hh"
#include "scfg2/geometry/scaffold_input.hh"
#include "scfg2/replay/w_final_exact_inside.hh"

#include <algorithm>
#include <cmath>
#include <stdexcept>
#include <vector>

namespace cparty::scfg2::api {
namespace {

// Closing an arc merges every still-open component begun after its left
// endpoint. Completed components are nested children or disjoint siblings.
struct Component {
  std::vector<int> ends;
  std::vector<int> children;
  int left() const { return ends.front(); }
  int right() const { return ends.back(); }
  int size() const { return right() - left() + 1; }
  bool pk() const { return ends.size() > 2; }
};

std::vector<Component> decompose(const std::vector<int> &mate) {
  struct Open { int start, count; };
  std::vector<Open> active;
  std::vector<int> parent(mate.size(), 0);
  for (int i = 1; i < static_cast<int>(mate.size()); ++i) {
    if (!mate[i]) continue;
    if (mate[i] > i) {
      active.push_back({i, 1});
      parent[i] = i;
      continue;
    }
    int count = 0;
    while (active.back().start > mate[i]) {
      auto top = active.back();
      active.pop_back();
      parent[top.start] = active.back().start;
      count += top.count;
    }
    active.back().count += count - 1;
    if (!active.back().count) active.pop_back();
  }

  // Representatives always decrease. One forward pass resolves all links.
  std::vector<Component> nodes(mate.size());
  for (int i = 1; i < static_cast<int>(mate.size()); ++i) {
    if (!mate[i]) continue;
    const int left = std::min(i, mate[i]);
    const int root = parent[left] = parent[parent[left]];
    nodes[root].ends.push_back(i);
  }
  std::vector<int> enclosing{0};
  for (int i = 1; i < static_cast<int>(nodes.size()); ++i) {
    if (nodes[i].ends.empty()) continue;
    while (enclosing.back() && nodes[enclosing.back()].right() < i) enclosing.pop_back();
    nodes[enclosing.back()].children.push_back(i);
    enclosing.push_back(i);
  }
  return nodes;
}

struct Gap { int free = 0, branches = 0, knots = 0; bool wing = false; };

class StructureScorer {
  weights::RuntimeSnapshot pf;
  replay::WFinalLogWeightContext ctx;
  std::vector<int> mate;
  std::vector<Component> nodes;
  EnergyBreakdown score;

  double energy(double log_weight) const {
    return pf.partition_free_energy_from_log_weight(log_weight);
  }

  void add_layer(std::string layer) {
    if (layer.find_first_of("[]") != std::string::npos &&
        layer.find_first_of("()") != std::string::npos)
      throw std::invalid_argument("mixed brackets in a single layer");
    for (char &c : layer) {
      if (c == '[') c = '(';
      if (c == ']') c = ')';
      if (c != '(' && c != ')' && c != '.')
        throw std::invalid_argument("expected a noncrossing layer of pairs and dots");
    }
    std::vector<BasePair> pairs;
    std::string error;
    if (!detail::parse_dot_bracket_pairs(layer, &pairs, &error))
      throw std::invalid_argument(error);
    for (auto [i,j] : pairs) {
      if (mate[i] || mate[j]) throw std::invalid_argument("layers share an endpoint");
      if (j-i-1 < ctx.turn() || !pf.bases_can_pair(i,j))
        throw std::invalid_argument("invalid pair type or span");
      mate[i] = j;
      mate[j] = i;
    }
  }

  void ordinary(const Component &node) {
    const int i=node.left(), j=node.right();
    if (node.children.empty()) {
      score.hairpin += energy(ctx.hairpin_weight(i,j));
    } else if (node.children.size()==1 && !nodes[node.children.front()].pk()) {
      const auto &child=nodes[node.children.front()];
      double &term = node.size()==child.size()+2 ? score.stacking : score.internal_loop;
      term += energy(ctx.internal_weight(i,j,child.left(),child.right()));
    } else {
      int free=node.size()-2;
      score.multiloop += energy(ctx.split_wm_wmv_weight(i,j));
      for (int k : node.children) {
        const auto &child=nodes[k];
        free -= child.size();
        if (child.pk()) {
          score.pk_initiation += energy(pf.log_pk_parameters().psm);
          score.multiloop += energy(pf.log_pk_parameters().b);
        } else {
          score.multiloop += energy(ctx.wmv_stem_weight(k,child.right()));
        }
      }
      score.multiloop += energy(ctx.vm_base_gap_weight(free));
    }
  }

  void pseudoloop(const Component &node, std::vector<int> &rank) {
    const auto &p=pf.log_pk_parameters();
    const auto &ends=node.ends;
    const int n=static_cast<int>(ends.size());
    std::vector<Gap> gaps(n-1);
    for (int a=0; a<n; ++a) {
      rank[ends[a]]=a;
      if (a+1<n) gaps[a].free=ends[a+1]-ends[a]-1;
    }
    int a=0;
    for (int k : node.children) {
      while (ends[a+1]<k) ++a;
      const auto &child=nodes[k];
      gaps[a].free -= child.size();
      ++gaps[a].branches;
      gaps[a].knots += child.pk();
    }
    // Consecutive nested pairs in the component's endpoint order are
    // successive rungs of one band. Other components can lie in either wing.
    for (int b=0; b<n; ++b) {
      const int i=ends[b], j=mate[i];
      if (j<i) continue;
      const int k=ends[b+1], l=mate[k];
      if (l<=k || rank[l]+1!=rank[j]) {
        score.band_penalty += energy(p.pb);
        continue;
      }
      auto &left=gaps[b], &right=gaps[rank[l]];
      left.wing=right.wing=true;
      const int branches=left.branches+right.branches;
      if (branches) {
        score.band_multiloop += energy(ctx.vp_split_weight() + branches*p.bp +
                                       (left.free+right.free)*p.cp);
        score.pk_initiation += energy((left.knots+right.knots)*p.psm);
      } else if (k==i+1 && l==j-1) {
        score.pk_stacking += energy(ctx.vp_stack_weight(i,j));
      } else {
        score.pk_internal_loop += energy(ctx.vp_internal_loop_weight(i,j,k,l));
      }
    }
    for (auto gap : gaps) {
      if (gap.wing) continue;
      score.nested_region += energy(gap.branches*p.pps);
      score.pk_initiation += energy(gap.knots*p.psp);
      score.pk_unpaired += energy(gap.free*p.pup);
    }
  }

 public:
  StructureScorer(const std::string &seq, const std::string &g, const std::string &h)
      : pf(seq, std::string(seq.size(),'.'), {2, EnergyConvention::Knotergy}),
        ctx(pf), mate(seq.size()+1) {
    add_layer(g);
    add_layer(h);
    nodes=decompose(mate);
  }

  EnergyBreakdown evaluate() {
    for (int k : nodes[0].children) {
      if (nodes[k].pk()) score.pk_initiation += energy(ctx.w_split_wmb_weight());
      else score.exterior += energy(ctx.w_split_v_weight(k,nodes[k].right()));
    }
    std::vector<int> rank(mate.size());
    for (const auto &node : nodes) {
      if (node.ends.empty()) continue;
      if (node.pk()) pseudoloop(node,rank);
      else ordinary(node);
    }
    return score;
  }
};

}  // namespace

StructureEnergy score_structure(const std::string &sequence,
                                const std::string &scaffold,
                                const std::string &additional) {
  StructureEnergy out;
  try {
    if (sequence.empty() || scaffold.size()!=sequence.size() || additional.size()!=sequence.size())
      throw std::invalid_argument("expected sequence and two equal-length layers");
    if (sequence.find_first_not_of("ACGUacgu") != std::string::npos)
      throw std::invalid_argument("expected RNA bases A, C, G, U");
    out.breakdown=StructureScorer(sequence,scaffold,additional).evaluate();
    out.energy=out.breakdown.total();
    if (!std::isfinite(out.energy)) throw std::invalid_argument("non-finite energy");
    out.ok=true;
  } catch (const std::exception &e) {
    out.error=e.what();
  }
  return out;
}
}  // namespace cparty::scfg2::api
