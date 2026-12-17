#ifndef GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_COUNTING_STATEMENT_SAMPLE_HH
#define GLASGOW_SUBGRAPH_SOLVER_GUARD_GSS_COUNTING_STATEMENT_SAMPLE_HH 1

#include <gss/counting_statement.hh>
#include <gss/loooong.hh>

#include <vector>

namespace gss
{
    /// A statement's objects, numbered from 0 to its count less one. Any one of them can be
    /// found from its number, in a pass down the statement, without going through the others.
    /// The statement must be well-formed, and must outlive this.
    class CountingStatementObjects
    {
    private:
        const CountingStatement & _statement;

        // For each or that has been looked at, the total of its children's counts up to and
        // including each one.
        std::vector<std::vector<loooong>> _totals;

    public:
        explicit CountingStatementObjects(const CountingStatement &);

        /// The value that this object gives each variable. Throws CountingStatementError if
        /// there is no such object.
        auto object(const loooong & number) -> std::vector<int>;
    };

    /// This many different objects of a statement, or all of them if there are not that many,
    /// in a random order: every such choice is equally likely. Each is the value that the
    /// object gives each variable. If different objects give the same assignment, which the
    /// solver's statements never do, so can the sample. The same seed and statement always
    /// give the same sample.
    auto sample_counting_statement(const CountingStatement &, unsigned long long how_many, unsigned long long seed)
        -> std::vector<std::vector<int>>;
}

#endif
