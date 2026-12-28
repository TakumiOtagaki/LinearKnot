# Fixed structures and the Knotergy convention

Use Turner 2004 at 37 °C, double dangles and the default Dirks–Pierce 2009
pseudoknot parameters. Set `CPARTY_FIXED_ENERGY_PARAM_FILE` to the absolute
path of `params/rna_Turner04.par` before the first call. Parameter loading
uses global ViennaRNA state. Run calls serially within a process.

## Two evaluations

```cpp
#include "scfg2/api/beam.hh"
#include "scfg2/api/structure.hh"
using namespace cparty::scfg2::api;

auto fixed = score_structure("GGAACC", "(...).", ".[...]");
ExactSession session("GGAACC", "(...).", EnergyConvention::Knotergy);
auto constrained = session.evaluate_energy(".[...]");
BeamConfig config;
config.energy_convention = EnergyConvention::Knotergy;
BeamSession beam("GGAACC", "(...).", config);
```

Check `fixed.ok` before reading `fixed.energy` or `fixed.breakdown` (kcal/mol).
Each layer uses dots and one balanced bracket type, either round or square.
Layers must have disjoint endpoints. Use A, C, G, U, canonical or GU pairs,
and at least three intervening positions per pair. The direct scorer merges
the two layers, finds connected components of crossing pairs and evaluates
each loop once. Its result is independent of the layer assignment. It
does not run a folding search. See `structure.hh` for the twelve contributions.

For conditional inference use a round-bracket scaffold. Check both
`constrained.ok` and `constrained.reachable`. An unreachable target has no
derivation. No direct score is substituted into the partition function.
Even for equal union energies, probabilities can differ across scaffolds
because each has its own normalization.

Two noncrossing layers define a bisecondary structure. For the density-2
condition in [CParty §2.1.1](https://pmc.ncbi.nlm.nih.gov/articles/PMC11709253/),
group nested pairs with identical nonempty sets of crossing partners into
maximal bands. Connect bands that cross. Within each connected component,
at most two bands may cover any position. An independent test computes
this bound from pair sets before comparing grammar support. Higher densities
serve as negative controls for inference.

## Search limits

Knotergy mode permits a shortest-span partial band chain (WMBP) while
preserving the closure test on complete chains. In exact mode only, both
ordinary and crossing internal loops may exceed the usual length budget.
Enumerating all inner pairs can take O(n^4) time for sequence length n.
Beam mode retains its bounded loop searches and pruning. Neither setting
changes the default CParty convention. This option applies to Turner-based
folding. It does not provide a CONTRAfold parameter set for Knotergy.

## Reproduce

From the project root, with testing enabled:

```sh
cmake -S . -B build -DBUILD_TESTING=ON
cmake --build build -j8 --target scfg2_knotergy_test scfg2_knotergy_probe
ctest --test-dir build --output-on-failure -R '^scfg2_knotergy$'
python3 test/tools/check_knotergy.py --knotergy /path/to/Knotergy --count 1000 --seed 20261229
```

Knotergy is an external test dependency only. The test draws random positions
and two stacks of pairs, rejects too-short spans, and draws compatible bases.
For each crossing structure it tests the original split, its swap and a
random flip per connected component, removing duplicate splits. It checks
the direct score against the four-decimal CLI (absolute tolerance 0.00005001
kcal/mol), agreement across splits and with reachable constrained scores
(0.0000001 kcal/mol), and the predicted reachability by density.
