#ifndef GLASGOW_GUARD_VALUE_ORDERING_HH
#define GLASGOW_GUARD_VALUE_ORDERING_HH 1

namespace gss
{
    enum class ValueOrdering
    {
        None,
        Biased,
        Degree,
        AntiDegree,
        Random
    };

    enum class VariableOrdering
    {
        /// Smallest domain first, ties broken by largest pattern degree.
        Dom,
        /// Smallest ratio of domain size to weighted degree (Boussemart et al., ECAI 2004),
        /// ties broken by largest pattern degree. Weights live on pattern pairs, start at one
        /// for each pattern edge, and grow when that pair's propagation wipes out a domain.
        DomWdeg
    };
}

#endif
