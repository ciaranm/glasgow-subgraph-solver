#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_ASSIGNMENTS_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_SRC_HOMOMORPHISM_ASSIGNMENTS_HH 1

#include <cstddef>
#include <optional>
#include <stdexcept>
#include <vector>

namespace gss::innards
{
    struct HomomorphismAssignment
    {
        unsigned pattern_vertex;
        unsigned target_vertex;

        auto operator==(const HomomorphismAssignment & other) const -> bool
        {
            return pattern_vertex == other.pattern_vertex && target_vertex == other.target_vertex;
        }

        auto operator!=(const HomomorphismAssignment & other) const -> bool
        {
            return ! (*this == other);
        }
    };

    struct HomomorphismAssignmentInformation
    {
        HomomorphismAssignment assignment;
        bool is_decision;
        int discrepancy_count;
        int choice_count;
    };

    // The search's trail: the pattern vertices assigned so far, in the order they were
    // assigned, each at most once, and whether each was a decision or forced by propagation.
    // A search node notes size() before it assigns anything, and undo_to() that size to take
    // back everything since. Each searcher (and so each thread) has its own.
    class HomomorphismAssignments
    {
    private:
        std::vector<HomomorphismAssignmentInformation> _trail;
        // for each pattern vertex, its target vertex, or -1 if it is unassigned
        std::vector<int> _value_of;

        auto push(const HomomorphismAssignmentInformation & information) -> void
        {
            auto & value = _value_of[information.assignment.pattern_vertex];
            if (-1 != value)
                throw std::logic_error{"a pattern vertex was assigned twice"};
            value = int(information.assignment.target_vertex);
            _trail.push_back(information);
        }

    public:
        explicit HomomorphismAssignments(unsigned pattern_size) :
            _value_of(pattern_size, -1)
        {
            _trail.reserve(pattern_size);
        }

        // A branching decision. Propagation will then find the vertex's domain down to the
        // one value, and call propagated(), which does nothing since the vertex is assigned
        // already. So the decision counts as assigned while propagation runs, including to
        // the nogood watches, before propagation reaches it.
        auto decide(HomomorphismAssignment assignment, int discrepancy_count, int choice_count) -> void
        {
            push({assignment, true, discrepancy_count, choice_count});
        }

        // An assignment forced by propagation, unless it is the decision being propagated.
        auto propagated(HomomorphismAssignment assignment) -> void
        {
            if (_value_of[assignment.pattern_vertex] == int(assignment.target_vertex))
                return;
            push({assignment, false, -1, -1});
        }

        auto contains(HomomorphismAssignment assignment) const -> bool
        {
            return _value_of[assignment.pattern_vertex] == int(assignment.target_vertex);
        }

        auto value_of(unsigned pattern_vertex) const -> std::optional<unsigned>
        {
            auto value = _value_of[pattern_vertex];
            return -1 == value ? std::nullopt : std::optional<unsigned>{unsigned(value)};
        }

        auto size() const -> std::size_t
        {
            return _trail.size();
        }

        auto empty() const -> bool
        {
            return _trail.empty();
        }

        // Take back everything assigned since size() was size.
        auto undo_to(std::size_t size) -> void
        {
            while (_trail.size() > size) {
                _value_of[_trail.back().assignment.pattern_vertex] = -1;
                _trail.pop_back();
            }
        }

        auto clear() -> void
        {
            undo_to(0);
        }

        auto operator[](std::size_t i) const -> const HomomorphismAssignmentInformation &
        {
            return _trail[i];
        }

        auto begin() const
        {
            return _trail.begin();
        }

        auto end() const
        {
            return _trail.end();
        }
    };
}

#endif
