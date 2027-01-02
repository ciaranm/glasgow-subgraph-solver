#include <gss/formats/read_file_format.hh>
#include <gss/homomorphism.hh>
#include <gss/innards/sampling.hh>
#include <gss/innards/verify.hh>
#include <gss/restarts.hh>
#include <gss/sip_decomposer.hh>

#include <cxxopts.hpp>

#include <chrono>
#include <cstdlib>
#include <exception>
#include <iomanip>
#include <iostream>
#include <memory>
#include <optional>
#include <tuple>
#include <vector>

#include <unistd.h>

using namespace gss;

using std::boolalpha;
using std::cerr;
using std::cout;
using std::endl;
using std::exception;
using std::function;
using std::list;
using std::localtime;
using std::make_pair;
using std::make_shared;
using std::make_unique;
using std::optional;
using std::pair;
using std::put_time;
using std::string;
using std::tuple;
using std::vector;

using std::chrono::duration_cast;
using std::chrono::milliseconds;
using std::chrono::operator""s;
using std::chrono::seconds;
using std::chrono::steady_clock;
using std::chrono::system_clock;

auto main(int argc, char * argv[]) -> int
{
    try {
        cxxopts::Options options("Glasgow Subgraph Solver", "Get started by using option --help");

        options.add_options("Program options") //
            ("help", "Display help information") //
            ("timeout", "Abort after this many seconds", cxxopts::value<int>()) //
            ("parallel", "Use auto-configured parallel search (highly nondeterministic runtimes)");

        options.add_options("Program options") //
            ("noninjective", "Drop the injectivity requirement") //
            ("locally-injective", "Require only local injectivity") //
            ("induced", "Find an induced mapping") //
            ("count-solutions", "Count the number of solutions") //
            ("print-all-solutions", "Print out every solution, rather than one") //
            ("solution-limit", "Stop after finding this many solutions (implies counting)", cxxopts::value<unsigned long long>()) //
            ("sample-solutions", "Print out this many different solutions, or all of them if there are not that many, chosen uniformly at random from every solution (implies counting)", cxxopts::value<unsigned long long>()) //
            ("sample-seed", "With --sample-solutions, the random seed for picking them (default: a different one every time)", cxxopts::value<unsigned long long>());

        options.add_options("Input file options") //
            ("format", "Specify input file format (auto, lad, vertexlabelledlad, labelledlad, dimacs, csv, json)", cxxopts::value<string>()) //
            ("pattern-format", "Specify input file format just for the pattern graph", cxxopts::value<string>()) //
            ("target-format", "Specify input file format just for the target graph", cxxopts::value<string>());

        vector<string> branch_first_on, branch_assigning_first;
        options.add_options("Advanced search configuration options") //
            ("restarts", "Specify restart policy (luby / geometric / timed / none)", cxxopts::value<string>()) //
            ("geometric-multiplier", "Specify multiplier for geometric restarts", cxxopts::value<double>()) //
            ("geometric-constant", "Specify starting constant for geometric restarts", cxxopts::value<double>()) //
            ("restart-interval", "Specify the restart interval in milliseconds for timed restarts", cxxopts::value<int>()) //
            ("restart-minimum", "Specify a minimum number of backtracks before a timed restart can trigger", cxxopts::value<int>()) //
            ("luby-constant", "Specify the starting constant / multiplier for Luby restarts", cxxopts::value<int>()) //
            ("value-ordering", "Specify value-ordering heuristic (biased / degree / antidegree / random / none)", cxxopts::value<string>()) //
            ("heuristic-seed", "Specify the random seed for the biased and random value-ordering heuristics (default: a fixed one, so that the same search happens every time)", cxxopts::value<unsigned>()) //
            ("variable-ordering", "Specify variable-ordering heuristic (domwdeg (default) / dom)", cxxopts::value<string>()) //
            ("value-saving", "Try first the value from the largest consistent partial assignment seen so far (default, except when counting)") //
            ("no-value-saving", "Do not use value saving") //
            ("branch-first-on", "Branch on these pattern vertices first, in this order, in the form p,q,r", cxxopts::value<vector<string>>(branch_first_on)) //
            ("branch-assigning-first", "When branching, try assigning these target vertices first, in this order, in the form t,u,v", cxxopts::value<vector<string>>(branch_assigning_first)) //
            ("staged", "Staged preprocessing: cheap filtering first, build supplemental graphs only if a first bounded search round does not solve it (sequential only)");

        options.add_options("Advanced input processing options") //
            ("no-clique-detection", "Disable clique / independent set detection") //
            ("no-supplementals", "Do not use supplemental graphs") //
            ("no-nds", "Do not use neighbourhood degree sequences");

        options.add_options("Advanced parallelism options") //
            ("threads", "Use threaded search, with this many threads (0 to auto-detect)", cxxopts::value<unsigned>()) //
            ("triggered-restarts", "Have one thread trigger restarts (more nondeterminism, better performance)") //
            ("delay-thread-creation", "Do not create threads until after the first restart");

        vector<string> pattern_less_thans, target_occur_less_thans;
        options.add_options("Manual symmetry options") //
            ("pattern-less-than", "Specify a pattern less than constraint, in the form v<w",
                cxxopts::value<vector<string>>(pattern_less_thans))("pattern-automorphism-group-size", "Specify the size of the pattern graph automorphism group", cxxopts::value<string>()) //
            ("target-occurs-less-than", "Specify a target occurs less than constraint, in the form v<w",
                cxxopts::value<vector<string>>(target_occur_less_thans))("target-automorphism-group-size", "Specify the size of the target graph automorphism group", cxxopts::value<string>());

        vector<string> assumptions;
        options.add_options("Assumption options") //
            ("assume", "Only consider mappings which map pattern vertex p to target vertex t, in the form p=t (may be repeated, or p=t,q=u). Goes into a proof as an unchecked assertion", cxxopts::value<vector<string>>(assumptions));

        options.add_options("Proof logging options") //
            ("prove", "Write unsat proofs to this filename (suffixed with .opb and .pbp)", cxxopts::value<string>()) //
            ("verbose-proofs", "Write lots of comments to the proof, for tracing");

        vector<string> shapes;
        vector<int> shape_counts, shape_injectives;
        options.add_options("Hidden") //
            ("enumerate", "Alias for --count-solutions (backwards compatibility)") //
            ("distance3", "Use distance 3 filtering (experimental)") //
            ("k4", "Use 4-clique filtering (experimental)") //
            ("n-exact-path-graphs", "Specify number of exact path graphs", cxxopts::value<int>()) //
            ("decomposition", "Use decomposition") //
            ("split-components", "When counting, count each component of the unassigned pattern vertices on its own wherever the clash set, the target vertices that two components could both use, allows at most this many footprints", cxxopts::value<unsigned long long>()) //
            ("split-cache-limit", "With --split-components, empty the caches of split results when they reach about this many bytes", cxxopts::value<unsigned long long>()) //
            ("split-table-limit", "With --split-components, also try splits over its threshold, abandoning them if the tables held reach this many entries", cxxopts::value<unsigned long long>()) //
            ("split-pair-limit", "With --split-table-limit, abandon a split rather than combine two tables with more than this many pairs of entries", cxxopts::value<unsigned long long>()) //
            ("split-waste-percent", "With --split-table-limit, try no more splits over the threshold while abandoned ones are more than this percentage of the work", cxxopts::value<unsigned>()) //
            ("split-statement", "With --split-components, write a counting statement to this file, a compressed form of the solutions that count_statement can render, and with --prove, prove the count by it (see dev_docs/counting-statements.md)", cxxopts::value<string>()) //
            ("cliques", "Use clique size constraints") //
            ("cliques-on-supplementals", "Use clique size constraints on supplemental graphs too") //
            ("shape", "Specify an extra shape graph, as a CSV file with one vertex labelled from and one labelled to, and any other labels on the rest (slow, experimental, injective only)", cxxopts::value<std::vector<std::string>>(shapes)) //
            ("shape-count", "Specify how many times the shape must occur", cxxopts::value<std::vector<int>>(shape_counts)) //
            ("shape-injective", "Specify whether the shape must occur injectively", cxxopts::value<std::vector<int>>(shape_injectives)) //
            ("no-proof-supplemental-subsumption", "Emit every supplemental adjacency proof constraint, including ones subsumed by a stronger one (disables a proof-size optimisation; for proof-trimming analysis)") //
            ("staged-first-round-backtracks", "Staged solving: backtrack budget for the first cheap search round before supplemental graphs are built", cxxopts::value<unsigned long long>()) //
            ("pattern-symmetries", "Use the pattern's automorphisms: once a branch is finished with, either delete its images from the rest of the search node, or skip branching on them; or when counting, put the images of symmetric vertices in order before searching (ignore / delete / skip / order) (experimental, see dev_docs/symmetry-handling.md)", cxxopts::value<string>()) //
            ("pattern-stabilisers", "With --pattern-symmetries, use every automorphism that fixes the decided vertices, or only what is generated by the generators that do (exact / generators)", cxxopts::value<string>()) //
            ("target-symmetries", "The same as --pattern-symmetries, for the target's automorphisms (ignore / delete / skip) (experimental)", cxxopts::value<string>()) //
            ("target-stabilisers", "The same as --pattern-stabilisers, for --target-symmetries (exact / generators)", cxxopts::value<string>()) //
            ("record-filter-activations", "Report how much each filter actually removed, in the extra stats (slows down propagation)");

        options.add_options() //
            ("pattern-file", "specify the pattern file", cxxopts::value<std::string>()) //
            ("target-file", "specify the target file", cxxopts::value<std::string>());

        options.parse_positional({"pattern-file", "target-file"});

        auto options_vars = options.parse(argc, argv);

        /* --help? Show a message, and exit. */
        if (options_vars.count("help")) {
            cout << options.help() << endl;
            return EXIT_SUCCESS;
        }

        /* No algorithm or no input file specified? Show a message and exit. */
        if (! options_vars.count("pattern-file") || ! options_vars.count("target-file")) {
            cout << "Usage: " << argv[0] << " [options] pattern target" << endl;
            return EXIT_FAILURE;
        }

        /* Figure out what our options should be. */
        HomomorphismParams params;

        if (options_vars.count("noninjective") && options_vars.count("locally-injective")) {
            cerr << "Cannot specify both --noninjective and --locally-injective" << endl;
            return EXIT_FAILURE;
        }
        else if (options_vars.count("noninjective"))
            params.injectivity = Injectivity::NonInjective;
        else if (options_vars.count("locally-injective"))
            params.injectivity = Injectivity::LocallyInjective;
        else
            params.injectivity = Injectivity::Injective;

        params.induced = options_vars.count("induced");
        params.count_solutions = options_vars.count("count-solutions") || options_vars.count("enumerate") || options_vars.count("print-all-solutions") || options_vars.count("solution-limit") || options_vars.count("sample-solutions");

        params.triggered_restarts = options_vars.count("triggered-restarts") || options_vars.count("parallel");

        if (options_vars.count("threads"))
            params.n_threads = options_vars["threads"].as<unsigned>();
        else if (options_vars.count("parallel"))
            params.n_threads = 0;

        if (options_vars.count("delay-thread-creation") || options_vars.count("parallel"))
            params.delay_thread_creation = true;

        if (options_vars.count("restarts")) {
            string restarts_policy = options_vars["restarts"].as<string>();
            if (restarts_policy == "luby") {
                unsigned long long multiplier = LubyRestartsSchedule::default_multiplier;
                if (options_vars.count("luby-constant"))
                    multiplier = options_vars["luby-constant"].as<int>();
                params.restarts_schedule = make_unique<LubyRestartsSchedule>(multiplier);
            }
            else if (restarts_policy == "geometric") {
                double geometric_constant = GeometricRestartsSchedule::default_initial_value;
                double geometric_multiplier = GeometricRestartsSchedule::default_multiplier;
                if (options_vars.count("geometric-constant"))
                    geometric_constant = options_vars["geometric-constant"].as<double>();
                if (options_vars.count("geometric-multiplier"))
                    geometric_multiplier = options_vars["geometric-multiplier"].as<double>();
                params.restarts_schedule = make_unique<GeometricRestartsSchedule>(geometric_constant, geometric_multiplier);
            }
            else if (restarts_policy == "timed") {
                milliseconds duration = TimedRestartsSchedule::default_duration;
                unsigned long long minimum_backtracks = TimedRestartsSchedule::default_minimum_backtracks;
                if (options_vars.count("restart-interval"))
                    duration = milliseconds{options_vars["restart-interval"].as<int>()};
                if (options_vars.count("restart-minimum"))
                    minimum_backtracks = options_vars["restart-minimum"].as<int>();
                params.restarts_schedule = make_unique<TimedRestartsSchedule>(duration, minimum_backtracks);
            }
            else if (restarts_policy == "none") {
                params.restarts_schedule = make_unique<NoRestartsSchedule>();
            }
            else {
                cerr << "Unknown restarts policy '" << restarts_policy << "'" << endl;
                return EXIT_FAILURE;
            }
        }
        else {
            if (params.count_solutions && ! options_vars.count("parallel"))
                params.restarts_schedule = make_unique<NoRestartsSchedule>();
            else if (options_vars.count("parallel"))
                params.restarts_schedule = make_unique<TimedRestartsSchedule>(TimedRestartsSchedule::default_duration, TimedRestartsSchedule::default_minimum_backtracks);
            else
                params.restarts_schedule = make_unique<LubyRestartsSchedule>(LubyRestartsSchedule::default_multiplier);
        }

        // dom/wdeg is the default variable ordering in every mode. Value saving is on by default
        // for decision problems, and off when counting: counting uses no restarts by default, so
        // it only reorders values within a search that visits them all anyway.
        params.variable_ordering_heuristic = VariableOrdering::DomWdeg;
        if (options_vars.count("variable-ordering")) {
            string variable_ordering_heuristic = options_vars["variable-ordering"].as<string>();
            if (variable_ordering_heuristic == "dom")
                params.variable_ordering_heuristic = VariableOrdering::Dom;
            else if (variable_ordering_heuristic == "domwdeg")
                params.variable_ordering_heuristic = VariableOrdering::DomWdeg;
            else {
                cerr << "Unknown variable-ordering heuristic '" << variable_ordering_heuristic << "'" << endl;
                return EXIT_FAILURE;
            }
        }

        if (options_vars.count("value-saving") && options_vars.count("no-value-saving")) {
            cerr << "Cannot specify both --value-saving and --no-value-saving" << endl;
            return EXIT_FAILURE;
        }
        params.value_saving = options_vars.count("value-saving") || (! options_vars.count("no-value-saving") && ! params.count_solutions);
        params.branch_first_on = branch_first_on;
        params.branch_assigning_first = branch_assigning_first;

        if (options_vars.count("value-ordering")) {
            string value_ordering_heuristic = options_vars["value-ordering"].as<string>();
            if (value_ordering_heuristic == "none")
                params.value_ordering_heuristic = ValueOrdering::None;
            else if (value_ordering_heuristic == "biased")
                params.value_ordering_heuristic = ValueOrdering::Biased;
            else if (value_ordering_heuristic == "degree")
                params.value_ordering_heuristic = ValueOrdering::Degree;
            else if (value_ordering_heuristic == "antidegree")
                params.value_ordering_heuristic = ValueOrdering::AntiDegree;
            else if (value_ordering_heuristic == "random")
                params.value_ordering_heuristic = ValueOrdering::Random;
            else {
                cerr << "Unknown value-ordering heuristic '" << value_ordering_heuristic << "'" << endl;
                return EXIT_FAILURE;
            }
        }

        if (options_vars.count("heuristic-seed"))
            params.heuristic_seed = options_vars["heuristic-seed"].as<unsigned>();

        params.clique_detection = ! options_vars.count("no-clique-detection");
        params.distance3 = options_vars.count("distance3");
        params.k4 = options_vars.count("k4");
        if (options_vars.count("n-exact-path-graphs"))
            params.number_of_exact_path_graphs = options_vars["n-exact-path-graphs"].as<int>();
        params.no_supplementals = options_vars.count("no-supplementals");
        params.no_nds = options_vars.count("no-nds");
        params.staged = options_vars.count("staged");
        if (options_vars.count("staged-first-round-backtracks"))
            params.staged_first_round_backtracks = options_vars["staged-first-round-backtracks"].as<unsigned long long>();
        params.prove_supplemental_subsumption = ! options_vars.count("no-proof-supplemental-subsumption");
        params.record_filter_activations = options_vars.count("record-filter-activations");

        for (auto & [graph, symmetries, exact] : {
                 tuple<string, Symmetries *, bool *>{"pattern", &params.pattern_symmetries, &params.exact_pattern_stabilisers},
                 tuple<string, Symmetries *, bool *>{"target", &params.target_symmetries, &params.exact_target_stabilisers}}) {
            if (options_vars.count(graph + "-symmetries")) {
                auto how = options_vars[graph + "-symmetries"].as<string>();
                if (how == "ignore")
                    *symmetries = Symmetries::Ignore;
                else if (how == "delete")
                    *symmetries = Symmetries::Delete;
                else if (how == "skip")
                    *symmetries = Symmetries::Skip;
                else if (how == "order")
                    *symmetries = Symmetries::Order;
                else {
                    cerr << "Unknown way '" << how << "' to use " << graph << " symmetries" << endl;
                    return EXIT_FAILURE;
                }
            }
            if (options_vars.count(graph + "-stabilisers")) {
                auto stabilisers = options_vars[graph + "-stabilisers"].as<string>();
                if (stabilisers != "exact" && stabilisers != "generators") {
                    cerr << "Unknown " << graph << " stabilisers '" << stabilisers << "'" << endl;
                    return EXIT_FAILURE;
                }
                *exact = (stabilisers == "exact");
            }
        }

        params.clique_size_constraints = options_vars.count("cliques");
        params.clique_size_constraints_on_supplementals = options_vars.count("cliques-on-supplementals");

        if (options_vars.count("shape")) {
            for (decltype(shapes.size()) s = 0; s != shapes.size(); ++s) {
                auto graph = make_unique<InputGraph>(read_file_format("csv", shapes[s]));
                params.extra_shapes.emplace_back(
                    std::move(graph), // weird - issue when using std::move at headers
                    s >= shape_injectives.size() ? true : shape_injectives[s],
                    s >= shape_counts.size() ? 1 : shape_counts[s]);
            }
        }

        string pattern_automorphism_group_size = "1", target_automorphism_group_size = "1";
        bool was_given_pattern_automorphism_group = false, was_given_target_automorphism_group = false;
        if (options_vars.count("pattern-automorphism-group-size")) {
            pattern_automorphism_group_size = options_vars["pattern-automorphism-group-size"].as<string>();
            was_given_pattern_automorphism_group = true;
        }

        if (options_vars.count("target-automorphism-group-size")) {
            target_automorphism_group_size = options_vars["target-automorphism-group-size"].as<string>();
            was_given_target_automorphism_group = true;
        }

        for (auto & s : pattern_less_thans) {
            auto p = s.find('<');
            if (p == string::npos) {
                cerr << "Invalid pattern less-than constraint '" << s << "'" << endl;
                return EXIT_FAILURE;
            }
            auto a = s.substr(0, p), b = s.substr(p + 1);
            params.pattern_less_constraints.emplace_back(a, b);
        }

        for (auto & s : target_occur_less_thans) {
            auto p = s.find('<');
            if (p == string::npos) {
                cerr << "Invalid target occurs-less-than constraint '" << s << "'" << endl;
                return EXIT_FAILURE;
            }
            auto a = s.substr(0, p), b = s.substr(p + 1);
            params.target_occur_less_constraints.emplace_back(a, b);
        }

        for (auto & s : assumptions) {
            // a name could have an = in it, and guessing which one was meant could silently
            // assume something else
            auto p = s.find('=');
            if (p == string::npos || p != s.rfind('=')) {
                cerr << "Invalid assumption '" << s << "'" << endl;
                return EXIT_FAILURE;
            }
            params.assumptions.emplace_back(s.substr(0, p), s.substr(p + 1));
        }

#if ! defined(__WIN32)
        char hostname_buf[255];
        if (0 == gethostname(hostname_buf, 255))
            cout << "hostname = " << string(hostname_buf) << endl;
#endif
        cout << "commandline =";
        for (int i = 0; i < argc; ++i)
            cout << " " << argv[i];
        cout << endl;

        auto started_at = system_clock::to_time_t(system_clock::now());
        cout << "started_at = " << put_time(localtime(&started_at), "%F %T") << endl;

        /* Read in the graphs */
        string default_format_name = options_vars.count("format") ? options_vars["format"].as<string>() : "auto";
        string pattern_format_name = options_vars.count("pattern-format") ? options_vars["pattern-format"].as<string>() : default_format_name;
        string target_format_name = options_vars.count("target-format") ? options_vars["target-format"].as<string>() : default_format_name;
        auto pattern = read_file_format(pattern_format_name, options_vars["pattern-file"].as<string>());
        auto target = read_file_format(target_format_name, options_vars["target-file"].as<string>());

        cout << "pattern_file = " << options_vars["pattern-file"].as<string>() << endl;
        cout << "target_file = " << options_vars["target-file"].as<string>() << endl;

        optional<unsigned long long> solutions_remaining;
        if (options_vars.contains("solution-limit"))
            solutions_remaining = options_vars["solution-limit"].as<unsigned long long>();

        if (options_vars.count("print-all-solutions") || options_vars.contains("solution-limit")) {
            bool print_solutions = options_vars.count("print-all-solutions");
            params.enumerate_callback = [&, print_solutions](const VertexToVertexMapping & mapping) -> bool {
                if (print_solutions) {
                    cout << "mapping = ";
                    for (auto v : mapping)
                        cout << "(" << pattern.vertex_name(v.first) << " -> " << target.vertex_name(v.second) << ") ";
                    cout << endl;
                }

                return (! solutions_remaining) || (0 != --*solutions_remaining);
            };
        }

        if (options_vars.count("prove")) {
            string fn = options_vars["prove"].as<string>();
            ProofOptions proof_options{
                .opb_file = fn + ".opb",
                .log_file = fn + ".pbp",
                .super_extra_verbose = options_vars.contains("verbose-proofs")};
            params.proof_options = proof_options;
            cout << "proof_model = " << fn << ".opb" << endl;
            cout << "proof_log = " << fn << ".pbp" << endl;
        }

        auto describe = [&](const InputGraph & g) {
            if (g.directed())
                cout << " directed";
            if (g.loopy())
                cout << " loopy";
            if (g.has_vertex_labels())
                cout << " vertex_labels";
            if (g.has_edge_labels())
                cout << " edge_labels";
            cout << endl;
        };

        cout << "pattern_properties =";
        describe(pattern);
        cout << "pattern_vertices = " << pattern.size() << endl;
        cout << "pattern_directed_edges = " << pattern.number_of_directed_edges() << endl;
        cout << "target_properties =";
        describe(target);
        cout << "target_vertices = " << target.size() << endl;
        cout << "target_directed_edges = " << target.number_of_directed_edges() << endl;

        /* Prepare and start timeout */
        params.timeout = make_shared<Timeout>(options_vars.count("timeout") ? seconds{options_vars["timeout"].as<int>()} : 0s);

        /* Start the clock */
        params.start_time = steady_clock::now();

        if (was_given_pattern_automorphism_group)
            cout << "pattern_automorphism_group_size = " << pattern_automorphism_group_size << endl;

        if (was_given_target_automorphism_group)
            cout << "target_automorphism_group_size = " << target_automorphism_group_size << endl;

        if (options_vars.count("split-components")) {
            if (options_vars.count("decomposition")) {
                cerr << "--split-components cannot be used with --decomposition" << endl;
                return EXIT_FAILURE;
            }
            params.split_components = options_vars["split-components"].as<unsigned long long>();
        }

        if (options_vars.count("split-cache-limit")) {
            if (! options_vars.count("split-components")) {
                cerr << "--split-cache-limit needs --split-components" << endl;
                return EXIT_FAILURE;
            }
            params.split_cache_limit = options_vars["split-cache-limit"].as<unsigned long long>();
        }

        if (options_vars.count("split-table-limit")) {
            if (! options_vars.count("split-components")) {
                cerr << "--split-table-limit needs --split-components" << endl;
                return EXIT_FAILURE;
            }
            params.split_table_limit = options_vars["split-table-limit"].as<unsigned long long>();
        }

        for (auto option : {"split-pair-limit", "split-waste-percent"})
            if (options_vars.count(option) && ! options_vars.count("split-table-limit")) {
                cerr << "--" << option << " needs --split-table-limit" << endl;
                return EXIT_FAILURE;
            }
        if (options_vars.count("split-pair-limit"))
            params.split_pair_limit = options_vars["split-pair-limit"].as<unsigned long long>();
        if (options_vars.count("split-waste-percent"))
            params.split_waste_percent = options_vars["split-waste-percent"].as<unsigned>();

        if (options_vars.count("split-statement")) {
            if (! options_vars.count("split-components")) {
                cerr << "--split-statement needs --split-components" << endl;
                return EXIT_FAILURE;
            }
            params.split_statement = options_vars["split-statement"].as<string>();
        }

        if (options_vars.count("sample-seed") && ! options_vars.count("sample-solutions")) {
            cerr << "--sample-seed needs --sample-solutions" << endl;
            return EXIT_FAILURE;
        }
        if (options_vars.count("sample-solutions")) {
            if (options_vars.count("solution-limit")) {
                cerr << "--sample-solutions needs every solution to be counted, so it cannot be used with --solution-limit" << endl;
                return EXIT_FAILURE;
            }
            params.sample_solutions = options_vars["sample-solutions"].as<unsigned long long>();
            params.sample_seed = options_vars.count("sample-seed") ? options_vars["sample-seed"].as<unsigned long long>() : innards::random_sampling_seed();
            cout << "sample_seed = " << params.sample_seed << endl;
        }

        auto result = options_vars.count("decomposition") ? solve_sip_by_decomposition(pattern, target, params) : solve_homomorphism_problem(pattern, target, params);

        /* Stop the clock. */
        auto overall_time = duration_cast<milliseconds>(steady_clock::now() - params.start_time);

        // Whether the search finished is result.complete, which is also what the proof's
        // conclusion follows. Asking the timeout here instead would report a search that
        // finished in time as aborted whenever freeing its data took it past the deadline.
        cout << "status = ";
        if ((! result.complete) || (solutions_remaining && 0 == *solutions_remaining))
            cout << "aborted";
        else if ((! result.mapping.empty()) || (params.count_solutions && result.solution_count > 0))
            cout << "true";
        else
            cout << "false";
        cout << endl;

        if (params.count_solutions)
            cout << "solution_count = " << result.solution_count << endl;

        cout << "nodes = " << result.nodes << endl;
        cout << "propagations = " << result.propagations << endl;

        if (! result.mapping.empty() && ! options_vars.count("print-all-solutions")) {
            cout << "mapping = ";
            for (auto v : result.mapping)
                cout << "(" << pattern.vertex_name(v.first) << " -> " << target.vertex_name(v.second) << ") ";
            cout << endl;
        }

        for (auto & solution : result.sampled_solutions) {
            innards::verify_homomorphism(pattern, target, params.injectivity == Injectivity::Injective,
                params.injectivity == Injectivity::LocallyInjective, params.induced, solution);
            cout << "sample = ";
            for (auto & [p, t] : solution)
                cout << "(" << pattern.vertex_name(p) << " -> " << target.vertex_name(t) << ") ";
            cout << '\n';
        }

        cout << "runtime = " << overall_time.count() << endl;

        for (const auto & s : result.extra_stats)
            cout << s << endl;

        innards::verify_homomorphism(pattern, target, params.injectivity == Injectivity::Injective,
            params.injectivity == Injectivity::LocallyInjective, params.induced, result.mapping);

        return EXIT_SUCCESS;
    }
    catch (const GraphFileError & e) {
        cerr << "Error: " << e.what() << endl;
        if (e.file_at_least_existed())
            cerr << "Maybe try specifying one of --format, --pattern-format, or --target-format?" << endl;
        return EXIT_FAILURE;
    }
    catch (const cxxopts::exceptions::exception & e) {
        std::cerr << "Error: " << e.what() << std::endl;
        std::cerr << "Try " << argv[0] << " --help" << std::endl;
        return EXIT_FAILURE;
    }
    catch (const exception & e) {
        cerr << "Error: " << e.what() << endl;
        return EXIT_FAILURE;
    }
}
