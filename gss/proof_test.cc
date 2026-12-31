#include <gss/innards/proof.hh>

#include <catch2/catch_test_macros.hpp>

#include <filesystem>
#include <fstream>
#include <iterator>
#include <string>

using namespace gss::innards;
using gss::ProofOptions;

TEST_CASE("proof logging rejects invalid VeriPB variable names")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);

    const auto what = [&]() -> std::string {
        try {
            proof.create_cp_variable(0, 1, [](int) { return std::string{"C'"}; }, [](int) { return std::string{"1"}; });
        }
        catch (const ProofError & e) {
            return e.what();
        }
        return {};
    }();

    CHECK(what.find("valid VeriPB variable names") != std::string::npos);
    CHECK(what.find("xC'_1") != std::string::npos);
}

TEST_CASE("proof logging rejects colliding VeriPB variable names")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);

    // (a, 1_2) and (a_1, 2) both produce xa_1_2.
    proof.create_cp_variable(0, 2, [](int) { return std::string{"a"}; }, [](int t) { return t == 0 ? std::string{"1_2"} : std::string{"2"}; });

    const auto what = [&]() -> std::string {
        try {
            proof.create_cp_variable(1, 2, [](int) { return std::string{"a_1"}; }, [](int t) { return t == 0 ? std::string{"2"} : std::string{"3"}; });
        }
        catch (const ProofError & e) {
            return e.what();
        }
        return {};
    }();

    CHECK(what.find("same VeriPB variable name") != std::string::npos);
    CHECK(what.find("xa_1_2") != std::string::npos);
}

TEST_CASE("proof logging rejects invalid names in clique variables")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);

    const auto what = [&]() -> std::string {
        try {
            proof.create_binary_variable(0, [](int) { return std::string{"C'"}; });
        }
        catch (const ProofError & e) {
            return e.what();
        }
        return {};
    }();

    CHECK(what.find("valid VeriPB variable names") != std::string::npos);
    CHECK(what.find("xC'") != std::string::npos);
}

TEST_CASE("proof logging rejects invalid names in clique encodings")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);

    const auto what = [&]() -> std::string {
        try {
            proof.create_clique_encoding_for_hom({"C'"}, 0, [](int, int) { return std::string{}; });
        }
        catch (const ProofError & e) {
            return e.what();
        }
        return {};
    }();

    CHECK(what.find("valid VeriPB variable names") != std::string::npos);
    CHECK(what.find("xC'") != std::string::npos);
}

TEST_CASE("proof logging accepts valid VeriPB variable names")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);

    // VeriPB identifiers may continue with digits, '_', '^', '[]', '{}' and '-'.
    CHECK_NOTHROW(proof.create_cp_variable(0, 2, [](int) { return std::string{"a-b"}; }, [](int t) { return t == 0 ? std::string{"c^d[e]{f}"} : std::string{"g"}; }));
}

namespace
{
    auto make_temp_dir() -> std::filesystem::path
    {
        static int counter = 0;
        auto dir = std::filesystem::temp_directory_path() / ("gss-proof-test-" + std::to_string(++counter));
        std::filesystem::create_directories(dir);
        return dir;
    }
}

TEST_CASE("proof logging allows re-registering the same binary variable")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);

    proof.create_binary_variable(0, [](int) { return std::string{"a"}; });
    CHECK_NOTHROW(proof.create_binary_variable(0, [](int) { return std::string{"a"}; }));
}

TEST_CASE("proof logging rejects the same name for a different binary variable")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);
    proof.create_binary_variable(0, [](int) { return std::string{"a"}; });

    const auto what = [&]() -> std::string {
        try {
            proof.create_binary_variable(1, [](int) { return std::string{"a"}; });
        }
        catch (const ProofError & e) {
            return e.what();
        }
        return {};
    }();
    CHECK(what.find("same VeriPB variable name") != std::string::npos);
}

TEST_CASE("proof logging allows re-registering the same clique encoding")
{
    ProofOptions options{"unused.opb", "unused.pbp"};
    Proof proof(options);

    proof.create_clique_encoding_for_hom({"a", "b"}, 0, [](int, int) { return std::string{}; });
    CHECK_NOTHROW(proof.create_clique_encoding_for_hom({"a", "b"}, 0, [](int, int) { return std::string{}; }));
}

TEST_CASE("proof logging finalises valid names into an OPB")
{
    auto dir = make_temp_dir();
    auto opb = dir / "out.opb";
    auto pbp = dir / "out.pbp";
    ProofOptions options{opb.string(), pbp.string()};
    Proof proof(options);

    proof.create_cp_variable(0, 2, [](int) { return std::string{"a-b"}; }, [](int t) { return t == 0 ? std::string{"c^d[e]{f}"} : std::string{"g"}; });
    proof.finalise_model();

    CHECK(std::filesystem::exists(opb));
    CHECK(std::filesystem::exists(pbp));

    std::ifstream in{opb};
    const std::string text{std::istreambuf_iterator<char>{in}, std::istreambuf_iterator<char>{}};
    CHECK(text.find("xa-b_c^d[e]{f}") != std::string::npos);
    CHECK(text.find("xa-b_g") != std::string::npos);

    std::filesystem::remove_all(dir);
}

TEST_CASE("proof logging writes no output files when a name is rejected")
{
    auto dir = make_temp_dir();
    auto opb = dir / "out.opb";
    auto pbp = dir / "out.pbp";
    ProofOptions options{opb.string(), pbp.string()};
    Proof proof(options);

    proof.create_cp_variable(0, 1, [](int) { return std::string{"ok"}; }, [](int) { return std::string{"1"}; });

    bool rejected = false;
    try {
        proof.create_cp_variable(1, 1, [](int) { return std::string{"C'"}; }, [](int) { return std::string{"2"}; });
    }
    catch (const ProofError &) {
        rejected = true;
    }
    CHECK(rejected);
    CHECK(! std::filesystem::exists(opb));
    CHECK(! std::filesystem::exists(pbp));

    std::filesystem::remove_all(dir);
}
