#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_GRAPH_TRAITS_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_GRAPH_TRAITS_HH 1

#include <gss/formats/input_graph.hh>

#include <string>
#include <string_view>

namespace gss::innards
{
    auto is_simple_clique(const InputGraph & graph) -> bool;

    // The vertex a user means by this name, which is the name the solver prints for it: the one
    // in the input file, or the index of a vertex that has not been given one. Throws
    // UnsupportedConfiguration, mentioning which_graph, if there is no such vertex.
    auto vertex_from_user(const InputGraph & graph, std::string_view name, const std::string & which_graph) -> int;
}

#endif
