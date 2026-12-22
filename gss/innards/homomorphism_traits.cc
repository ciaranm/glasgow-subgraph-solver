#include <gss/innards/homomorphism_traits.hh>

using namespace gss;
using namespace gss::innards;

// Local injectivity together with a self-loop makes the loop-stripped, injective-style
// supplemental and degree/NDS reasoning unsound (issue #58): a neighbour can map onto a
// target self-loop, which the stripped rows and the "distinct images" counting miss. In
// that one case fall back to adjacency + local-injectivity propagation, which is correct.
static auto loop_breaks_filtering(const gss::HomomorphismParams & params, bool has_loops) -> bool
{
    return params.injectivity == gss::Injectivity::LocallyInjective && has_loops;
}

auto gss::innards::supports_exact_path_graphs(const HomomorphismParams & params, bool has_loops) -> bool
{
    return (! params.no_supplementals) && (params.injectivity != Injectivity::NonInjective) && (! loop_breaks_filtering(params, has_loops));
}

auto gss::innards::supports_distance2_graphs(const HomomorphismParams & params, bool has_loops) -> bool
{
    // exact path graphs are better
    return (! params.no_supplementals) && (! supports_exact_path_graphs(params, has_loops)) && (! loop_breaks_filtering(params, has_loops));
}

auto gss::innards::supports_k4_graphs(const HomomorphismParams & params, bool has_loops, bool directed) -> bool
{
    return (! params.no_supplementals) && params.k4 && (params.injectivity != Injectivity::NonInjective) &&
        (! loop_breaks_filtering(params, has_loops)) && (! directed);
}

auto gss::innards::supports_distance3_graphs(const HomomorphismParams & params) -> bool
{
    return (! params.no_supplementals) && params.distance3 && (params.injectivity == Injectivity::Injective);
}

auto gss::innards::supports_extra_shapes(const HomomorphismParams & params) -> bool
{
    return (! params.no_supplementals) && (params.injectivity == Injectivity::Injective);
}

auto gss::innards::supports_graphlet_graphs(const HomomorphismParams & params, bool directed) -> bool
{
    return (! params.no_supplementals) && (params.injectivity == Injectivity::Injective) && (! directed);
}

auto gss::innards::might_have_watches(const HomomorphismParams & params) -> bool
{
    // Watches (the nogood store) are only worth maintaining if the search can restart --
    // otherwise nothing ever consults a posted nogood. Staging always performs at least one
    // restart (the Stage-1 -> Stage-2 transition), independently of the user's schedule, so
    // it must enable watches even under a no-restart schedule: the transition's
    // restart-resumption nogoods are what stop Stage 2 re-exploring (and, when counting,
    // re-counting) the region Stage 1 already searched.
    //
    // Splitting is the exception, and has to be. It relies on every constraint that involves
    // an assigned vertex being in the domains already, and a nogood with two or more of its
    // vertices unassigned at a split is not. A component's search is proved under an
    // assumption that says only what its domains are, and its result is cached under those
    // domains, but a nogood propagated inside it can cite a decision above the split. It
    // then removes solutions from the component's table that lead nowhere under that
    // decision, because of another component, but that are needed where the table is used
    // again and the decision was different: an undercount, which
    // test-instances/split_staged_nogood.bash shows. So splitting never records nogoods,
    // and a staged first round that restarts takes back what it counted instead (see
    // HomomorphismSearcher::set_splitting), leaving the second round nothing to resume
    // from: it searches the whole tree. Restarts proper are refused when splitting, since
    // their nogoods also cut out solutions that have been counted (see "Restrictions and
    // testing" in dev_docs/split-counting.md).
    if (params.split_components)
        return false;
    return params.staged || params.restarts_schedule->might_restart();
}

auto gss::innards::is_nonshrinking(const HomomorphismParams & params) -> bool
{
    return params.injectivity == Injectivity::Injective;
}

auto gss::innards::degree_and_nds_are_preserved(const HomomorphismParams & params, bool has_loops) -> bool
{
    return (params.injectivity != Injectivity::NonInjective) && (! loop_breaks_filtering(params, has_loops));
}

auto gss::innards::degree_and_nds_are_exact(const HomomorphismParams & params, unsigned pattern_size, unsigned target_size) -> bool
{
    // Degrees (and neighbourhood degree sequences) must match *exactly* only when the
    // mapping is forced to be a bijection -- i.e. an induced graph isomorphism. That needs
    // full injectivity: an injection between equal-sized vertex sets is onto. Under merely
    // local injectivity the mapping can collide, so a degree-d pattern vertex may map to a
    // higher-degree target (only deg(image) >= d is required), and demanding equality
    // wrongly prunes those (issue #58). With proofs, a target vertex with the higher degree or
    // sequence is refuted through the inverse mapping, which is also an induced injective
    // mapping when the sizes are equal (#122; see dev_docs/proof-logging.md).
    return params.induced && pattern_size == target_size && params.injectivity == Injectivity::Injective;
}

auto gss::innards::global_degree_is_preserved(const HomomorphismParams & params) -> bool
{
    return params.injectivity == Injectivity::Injective;
}

auto gss::innards::supports_clique_size_constraints(const HomomorphismParams & params, bool has_loops) -> bool
{
    return params.clique_size_constraints && (params.injectivity == Injectivity::Injective || ! has_loops);
}

auto gss::innards::supports_clique_size_constraints_on_supplementals(const HomomorphismParams & params, bool has_loops) -> bool
{
    // Locally injective plus loops has already disabled every supplemental graph
    // (loop_breaks_filtering), so the has_loops case here is carried entirely by the
    // predicate above.
    return supports_clique_size_constraints(params, has_loops) &&
        params.clique_size_constraints_on_supplementals &&
        params.injectivity != Injectivity::NonInjective;
}

auto gss::innards::can_use_clique(const HomomorphismParams & params, bool target_has_loops) -> bool
{
    // Conservative under local injectivity: for a pattern clique on three or more vertices,
    // local injectivity does force the images apart, since any two clique vertices are both
    // neighbours of a third. Only K_2 actually needs excluding, which is not worth a special
    // case.
    //
    // The clique solver decides for itself which target vertices to use, and which pattern
    // vertex goes to which is only settled afterwards, so it cannot respect an assumption.
    return (! params.count_solutions) && params.clique_detection && params.assumptions.empty() &&
        (params.injectivity == Injectivity::Injective || ! target_has_loops);
}
