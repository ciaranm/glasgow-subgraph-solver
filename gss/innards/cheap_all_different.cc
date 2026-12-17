#include <gss/innards/cheap_all_different.hh>
#include <gss/innards/homomorphism_proofs.hh>

#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

using namespace gss;
using namespace gss::innards;

using std::conditional_t;
using std::pair;
using std::shared_ptr;
using std::tuple;
using std::vector;

namespace
{
    template <bool proof_>
    auto cheap_all_different_with_optional_proofs(
        unsigned target_size,
        vector<HomomorphismDomain> & domains,
        const HomomorphismModel * const model,
        vector<unsigned> * const blame) -> bool
    {
        // Pick domains smallest first; ties are broken by smallest .v first.
        // For each count p we have a linked list, whose first member is
        // first[p].  The element following x in one of these lists is next[x].
        // Any domain with a count greater than domains.size() is put
        // int the "count==domains.size()" bucket.
        // The "first" array is sized to be able to hold domains.size()+1
        // elements, and next is indexed by domain.
        vector<int> first(domains.size() + 1, -1), next(domains.size(), -1);

        // For proofs, each Hall set is written as what it adds to the one before it, and
        // without any variable that has only one value left when we reach it, nor that value:
        // that variable's injectivity row already propagates. These are the variables since
        // the last Hall set, the values taken by variables with one value left, and the Hall
        // sets that have not been needed yet.
        [[maybe_unused]] conditional_t<proof_, vector<int>, tuple<>> lhs;
        [[maybe_unused]] conditional_t<proof_, SVOBitset, tuple<>> only_values;
        [[maybe_unused]] conditional_t<proof_, vector<pair<vector<int>, vector<int>>>, tuple<>> pending_hall_sets;
        if constexpr (proof_)
            only_values = SVOBitset{target_size, 0};

        // Iterate backwards, because we insert elements at the head of
        // lists and we want the sort to be stable
        for (int i = int(domains.size()) - 1; i >= 0; --i) {
            unsigned count = domains.at(i).count;
            if (count > domains.size())
                count = domains.size();
            next.at(i) = first.at(count);
            first.at(count) = i;
        }

        // counting all-different
        SVOBitset domains_so_far{target_size, 0}, hall{target_size, 0};
        unsigned neighbours_so_far = 0;

        // Two ways to skip work that cannot change the outcome, the proof or any domain:
        //
        // - While no Hall set has been found, removing hall from a domain is a no-op, and its
        //   count is already up to date, so skip both.
        //
        // - Once domains_so_far has at least domains.size() values, the rest of the union is
        //   pointless. The union only grows and neighbours_so_far never exceeds domains.size(),
        //   so no later domain can be a Hall violator, and a later Hall set can only happen at
        //   the very last domain, when there is nothing left to remove it from. Dense domains
        //   are visited last, so this usually stops the union as soon as it reaches one,
        //   rather than OR-ing and counting every remaining domain over the whole target.
        bool hall_is_empty = true, union_is_saturated = false;

        // On failure, report every variable considered so far (the ones whose domains made
        // up the failing union, plus the one that failed), in the order they were taken.
        auto report_blame = [&](unsigned upto_bucket, int upto_index) {
            if (! blame)
                return;
            blame->clear();
            for (unsigned j = 0; j <= upto_bucket; ++j)
                for (int k = first[j]; k != -1; k = next[k]) {
                    blame->push_back(domains[k].v);
                    if (j == upto_bucket && k == upto_index)
                        return;
                }
        };

        for (unsigned i = 0; i <= domains.size(); ++i) {
            // iterate over linked lists
            int domain_index = first[i];
            while (domain_index != -1) {
                auto & d = domains.at(domain_index);

                [[maybe_unused]] conditional_t<proof_, unsigned, tuple<>> old_d_values_count;
                if constexpr (proof_)
                    old_d_values_count = d.values.count();

                if (! hall_is_empty) {
                    d.values.intersect_with_complement(hall);
                    d.count = d.values.count();
                }

                if constexpr (proof_)
                    if (d.count != old_d_values_count) {
                        for (auto & [hall_lhs, hall_rhs] : pending_hall_sets)
                            model->proofs()->emit_hall_set_or_violator(hall_lhs, hall_rhs);
                        pending_hall_sets.clear();
                    }

                if (0 == d.count) {
                    report_blame(i, domain_index);
                    return false;
                }

                if (union_is_saturated) {
                    domain_index = next[domain_index];
                    continue;
                }

                if constexpr (proof_) {
                    if (1 == d.count)
                        only_values |= d.values;
                    else
                        lhs.push_back(d.v);
                }

                domains_so_far |= d.values;
                ++neighbours_so_far;

                unsigned domains_so_far_popcount = domains_so_far.count();
                if (domains_so_far_popcount >= domains.size())
                    union_is_saturated = true;

                if (domains_so_far_popcount < neighbours_so_far) {
                    // hall violator, so we fail (after outputting a proof)
                    if constexpr (proof_) {
                        // (if there is nothing here, two variables have the same only value)
                        if (! lhs.empty()) {
                            auto added = domains_so_far;
                            added.intersect_with_complement(hall);
                            added.intersect_with_complement(only_values);
                            model->proofs()->emit_hall_set_or_violator(lhs, vector<int>(added.begin(), added.end()));
                        }
                    }
                    report_blame(i, domain_index);
                    return false;
                }
                else if (domains_so_far_popcount == neighbours_so_far) {
                    if constexpr (proof_) {
                        if (! lhs.empty()) {
                            auto added = domains_so_far;
                            added.intersect_with_complement(hall);
                            added.intersect_with_complement(only_values);
                            pending_hall_sets.emplace_back(lhs, vector<int>(added.begin(), added.end()));
                            lhs.clear();
                        }
                    }
                    // equivalent to hall=domains_so_far
                    hall |= domains_so_far;
                    hall_is_empty = false;
                }
                domain_index = next[domain_index];
            }
        }

        return true;
    }
}

auto gss::innards::cheap_all_different(unsigned target_size, vector<HomomorphismDomain> & domains, const shared_ptr<Proof> & proof,
    const HomomorphismModel * const model, vector<unsigned> * const blame) -> bool
{
    if (! proof.get())
        return cheap_all_different_with_optional_proofs<false>(target_size, domains, model, blame);
    else
        return cheap_all_different_with_optional_proofs<true>(target_size, domains, model, blame);
}
