#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_INNARDS_SPLIT_PROOF_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_INNARDS_SPLIT_PROOF_HH 1

#include <gss/innards/proof-fwd.hh>

#include <list>
#include <memory>
#include <optional>
#include <span>
#include <string>
#include <tuple>
#include <utility>
#include <vector>

namespace gss
{
    struct CountingStatement;
}

namespace gss::innards
{
    class HomomorphismProofs;

    // The proof that goes with a counting statement written by a search that splits into
    // components (HomomorphismParams::split_components): from the solver's own encoding of
    // the instance to the statement's root, and then on to the statement's tagged formula,
    // ending EQUIENUMERABLE. See dev_docs/split-counting.md, and counting-statements.md for
    // the format and the tagged formula.
    //
    // The searcher builds the statement as it goes, through the node functions here, each of
    // which defines its node's gate into the core as soon as the node is written. The gates
    // are the proof's own: the tagged formula does not mention them.
    //
    // With no proof, the statement is still written, as a compressed form of the solutions
    // (see counting_statement_render.hh), and everything here that would log is a no-op.
    class SplitProof
    {
    private:
        struct Imp;
        std::unique_ptr<Imp> _imp;

        // From the core that the search leaves, the gates' definitions and the root, to
        // exactly the tagged formula.
        auto finish_tagged(int root, long root_line) -> void;

    public:
        // Either both of the proofs are given, or neither. The table for finding nodes that
        // have been written before is emptied when it reaches about sharing_limit bytes. The
        // statement goes to a file, if there is one, and is kept in memory if it is to be
        // used afterwards, and one or the other is needed. A proof needs the file.
        SplitProof(const std::shared_ptr<Proof> &, HomomorphismProofs *, int pattern_size, int target_size,
            const std::optional<std::string> & statement_file, bool keep_statement, unsigned long long sharing_limit);

        // Removes the statement file, unless finish() wrote it in full.
        ~SplitProof();

        SplitProof(const SplitProof &) = delete;
        auto operator=(const SplitProof &) -> SplitProof & = delete;

        auto add_stats(std::list<std::string> &) const -> void;

        // Whether there is a proof to log to.
        auto proving() const -> bool;

        // Copy each assignment variable to the statement's own, and move the preserved set
        // across. Call once, at level 0, before searching. Each of the sizes is for another
        // variable of the statement's, after the pattern vertices, that can take that many values
        // whatever the solution is. With a proof, it has to say already that each takes
        // exactly one (see HomomorphismProofs::prove_pattern_order).
        auto begin(const std::vector<int> & free_choices) -> void;

        // Statement nodes. The same arguments can give the same node again, so a node may have
        // several parents. A conjunction or disjunction of one node is that node. The
        // children of a disjunction are told apart by one pattern vertex: each child puts it
        // at its value, distinct from the others', except that at most one child may have
        // the value -1, meaning that it puts the vertex at none of the others' values. The
        // proof of the statement's count relies on this.
        auto cube(std::vector<std::pair<int, int>> assignment) -> int;
        auto conjunction(std::vector<int> children) -> int;
        auto disjunction(const std::vector<int> & children, int vertex, const std::vector<int> & values) -> int;

        // Every way of giving these pattern vertices distinct values from this set, which
        // must have at least as many members. Both are sorted. The same node is returned for
        // the same arguments.
        auto distinct(const std::vector<int> & vertices, const std::vector<int> & values) -> int;

        // Hints for a RUP: lines and labels such that unit propagation over them alone
        // reaches a contradiction. VeriPB uses nothing else, so a missing one is an error,
        // not a slow step. Without hints, a RUP propagates over the whole database, which
        // finds what it needs, but can take a long time once the database is large. Each
        // function giving hints gives none if it does not have everything they need.
        using Hints = std::optional<std::vector<std::string>>;

        // At level 0, for each vertex, that if the premises (negated literals, as for rup)
        // all fail, it is at one of these values, as the distinct node for these
        // arguments, which must exist, needs. Each must follow by unit propagation. Returns
        // the lines, for forgetting. With hints, they must make every value of each vertex
        // other than these false over x, given the premises: the vertex's at-least-one row
        // does the rest.
        auto distinct_lemmas(const std::vector<std::string> & premises, const std::vector<int> & vertices,
            const std::vector<int> & values, const Hints & hints = std::nullopt) -> std::vector<long>;

        // At level 0, that the premises cannot all fail, because then each of these
        // vertices, which are more than the values, would be at one of the values, which
        // must follow by unit propagation. Returns the lines, the conclusion last. Hints as
        // for distinct_lemmas.
        auto distinct_impossible(const std::vector<std::string> & premises, const std::vector<int> & vertices,
            const std::vector<int> & values, const Hints & hints = std::nullopt) -> std::vector<long>;

        // Hints for using an assumption: with it, none of its excluded assignments is made.
        auto assumption_hints(const std::string & name) const -> Hints;

        // Hints that with this assumption, another holds, which excludes no more.
        auto follows_assumption_hints(const std::string & name, const std::string & other) const -> Hints;

        // Hints that, with this node's gate, each vertex at a value in its footprint is at it
        // over x, and so, by injectivity, no other vertex is. None needed for -1, the node
        // that is true.
        auto footprint_hints(int node, const std::vector<unsigned> & vertices, std::span<const int> key) const -> Hints;

        // Hints that two nodes' gates cannot both hold, because one puts v at t, the other
        // puts w at t, and injectivity.
        auto clash_hints(int a, int v, int b, int w, int t) const -> Hints;

        // The row that says that a node's gate holds if its definition does: if every child
        // of an and does, if any child of an or does.
        auto gate_from_children(int node) const -> long;

        // Hints that this distinct node, which must exist, holds if its in-set sub-gates do:
        // its gate's row, and the facts that its at-most-one sub-gates hold.
        auto distinct_hints(const std::vector<int> & vertices, const std::vector<int> & values) const -> Hints;

        auto gate(int node) const -> std::string;
        auto statement_variable(int v, int t) const -> std::string;

        // A fresh literal, defined at level 0, for none of these (pattern vertex, target
        // vertex) assignments being made.
        auto assumption(const std::vector<std::pair<int, int>> & excluded) -> std::string;

        // "rup <literals> >= 1", at the current level or at level 0, returning its line.
        auto rup(const std::vector<std::string> & literals, bool at_level_zero, const Hints & hints = std::nullopt) -> long;

        // For each (node, pattern vertex, target vertex), derive that the node's gate puts
        // the vertex there, which must hold of every cube below the node.
        auto derive_footprints(const std::vector<std::tuple<int, int, int>> & lemmas) -> void;

        // Delete these derived lines.
        auto forget(const std::vector<long> & lines) -> void;

        // For work that may be abandoned. Everything here since the matching start_tentative()
        // either stays, or is taken back: the statement's nodes are removed, and the proof
        // deletes, checked, every line at level 0 and every gate, so that their names can be
        // used again. Nothing from after it may be used once it has been taken back, and the
        // proof's lines at the search's own levels must have gone first. These nest.
        auto start_tentative() -> void;
        auto keep_tentative() -> void;
        auto take_back_tentative() -> void;

        // The search found solutions, and the proof has derived that the root holds. Turn
        // the core into exactly the statement's tagged formula, and conclude that it is
        // equienumerable with the input.
        auto finish(int root) -> void;

        // Once finished, the statement, if it was to be kept.
        auto statement() const -> const CountingStatement &;
    };
}

#endif
