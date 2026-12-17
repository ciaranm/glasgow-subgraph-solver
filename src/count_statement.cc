#include <gss/counting_statement.hh>
#include <gss/counting_statement_render.hh>
#include <gss/counting_statement_sample.hh>
#include <gss/formats/read_file_format.hh>
#include <gss/innards/sampling.hh>

#include <fstream>
#include <iostream>

#include <cxxopts.hpp>

using namespace gss;

using std::cerr;
using std::cout;
using std::endl;
using std::exception;
using std::ifstream;
using std::ofstream;
using std::string;
using std::vector;

// Reads a counting statement (dev_docs/counting-statements.md), checks that it is
// well-formed, prints its count, and optionally writes its tagged formula, which has
// exactly that many solutions. It can also render the statement for people to read, as a
// compressed form of the solutions it counts (gss/counting_statement_render.hh), and pick
// some of those solutions at random (gss/counting_statement_sample.hh).
auto main(int argc, char * argv[]) -> int
{
    try {
        cxxopts::Options options("Count a counting statement", "Get started by using option --help");

        options.add_options("Program options") //
            ("help", "Display help information") //
            ("opb", "Write the tagged formula to this file", cxxopts::value<string>()) //
            ("render", "Print the statement as a compressed form of its solutions") //
            ("latex", "Write what --render would print to this file, as LaTeX", cxxopts::value<string>()) //
            ("sample-solutions", "Print out this many different solutions, or all of them if there are not that many, chosen uniformly at random", cxxopts::value<unsigned long long>()) //
            ("sample-seed", "With --sample-solutions, the random seed (default: a different one every time)", cxxopts::value<unsigned long long>()) //
            ("format", "With --pattern and --target, the format of the graph files, to print vertex names", cxxopts::value<string>()->default_value("auto")) //
            ("pattern", "The pattern graph, to print its vertex names", cxxopts::value<string>()) //
            ("target", "The target graph, to print its vertex names", cxxopts::value<string>());

        options.add_options() //
            ("statement-file", "Specify the statement file", cxxopts::value<string>());

        options.parse_positional({"statement-file"});

        auto options_vars = options.parse(argc, argv);

        if (options_vars.count("help")) {
            cout << options.help() << endl;
            return EXIT_SUCCESS;
        }

        if (! options_vars.count("statement-file")) {
            cout << "Usage: " << argv[0] << " [options] statement-file" << endl;
            return EXIT_FAILURE;
        }

        if (options_vars.count("sample-seed") && ! options_vars.count("sample-solutions")) {
            cerr << "--sample-seed needs --sample-solutions" << endl;
            return EXIT_FAILURE;
        }

        ifstream in{options_vars["statement-file"].as<string>()};
        if (! in)
            throw CountingStatementError{"cannot open " + options_vars["statement-file"].as<string>()};
        auto statement = read_counting_statement(in);

        if (options_vars.count("opb")) {
            ofstream out{options_vars["opb"].as<string>()};
            write_tagged_opb(out, statement);
            if (! out)
                throw CountingStatementError{"error writing " + options_vars["opb"].as<string>()};
        }

        cout << "variables = " << statement.domain_sizes.size() << endl;
        cout << "nodes = " << statement.nodes.size() << endl;
        cout << "count = " << statement.nodes.at(statement.root).count << endl;

        CountingStatementNames names;
        if (options_vars.count("pattern")) {
            auto pattern = read_file_format(options_vars["format"].as<string>(), options_vars["pattern"].as<string>());
            if (unsigned(pattern.size()) != statement.domain_sizes.size())
                throw CountingStatementError{"the pattern does not have one vertex per variable"};
            vector<string> pattern_names;
            for (int u = 0; u < pattern.size(); ++u)
                pattern_names.push_back(pattern.vertex_name(u));
            names.variable = [pattern_names](int u) { return pattern_names.at(u); };
        }
        if (options_vars.count("target")) {
            auto target = read_file_format(options_vars["format"].as<string>(), options_vars["target"].as<string>());
            for (auto & n : statement.domain_sizes)
                if (target.size() != n)
                    throw CountingStatementError{"the target does not have one vertex per value"};
            vector<string> target_names;
            for (int t = 0; t < target.size(); ++t)
                target_names.push_back(target.vertex_name(t));
            names.value = [target_names](int t) { return target_names.at(t); };
        }

        if (options_vars.count("render"))
            render_counting_statement(cout, statement, names);

        if (options_vars.count("latex")) {
            ofstream out{options_vars["latex"].as<string>()};
            render_counting_statement_latex(out, statement, names);
            if (! out)
                throw CountingStatementError{"error writing " + options_vars["latex"].as<string>()};
        }

        if (options_vars.count("sample-solutions")) {
            auto seed = options_vars.count("sample-seed") ? options_vars["sample-seed"].as<unsigned long long>() : innards::random_sampling_seed();
            cout << "sample_seed = " << seed << endl;
            for (auto & values : sample_counting_statement(statement, options_vars["sample-solutions"].as<unsigned long long>(), seed)) {
                cout << "sample = ";
                for (unsigned u = 0; u < values.size(); ++u)
                    cout << "(" << names.variable(u) << " -> " << names.value(values[u]) << ") ";
                cout << '\n';
            }
        }

        return EXIT_SUCCESS;
    }
    catch (const cxxopts::exceptions::exception & e) {
        cerr << "Error: " << e.what() << endl;
        cerr << "Try " << argv[0] << " --help" << endl;
        return EXIT_FAILURE;
    }
    catch (const exception & e) {
        cerr << "Error: " << e.what() << endl;
        return EXIT_FAILURE;
    }
}
