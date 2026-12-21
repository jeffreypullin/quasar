// Smoke tests for quasar using example data

#define CATCH_CONFIG_MAIN
#include "catch2/catch.hpp"
#include "Saddlepoint.hpp"
#include "Windows.hpp"

#include <cstdlib>
#include <fstream>
#include <sstream>
#include <string>
#include <vector>
#include <cstdio>
#include <cmath>

#ifndef EXAMPLE_DATA_DIR
#define EXAMPLE_DATA_DIR "."
#endif

#ifndef QUASAR_EXECUTABLE
#define QUASAR_EXECUTABLE "quasar"
#endif

int run_quasar(const std::string& args) {
    std::string cmd = std::string(QUASAR_EXECUTABLE) + " " + args + " 2>&1";
    return std::system(cmd.c_str());
}

bool file_exists(const std::string& path) {
    std::ifstream f(path);
    return f.good();
}

int count_lines(const std::string& path) {
    std::ifstream f(path);
    int count = 0;
    std::string line;
    while (std::getline(f, line)) {
        count++;
    }
    return count;
}

std::vector<std::string> split_string(const std::string& s, char delim) {
    std::vector<std::string> tokens;
    std::istringstream iss(s);
    std::string token;
    while (std::getline(iss, token, delim)) {
        tokens.push_back(token);
    }
    return tokens;
}

// Non-NaN p-values must be in [0, 1]. NaN is allowed; infinities are not.
bool pvalue_ok(double pval) {
    if (std::isnan(pval)) {
        return true;
    }
    return std::isfinite(pval) && pval >= 0.0 && pval <= 1.0;
}

bool all_variant_pvalues_valid(const std::string& path) {
    std::ifstream f(path);
    std::string line;
    std::getline(f, line); // skip header

    while (std::getline(f, line)) {
        auto tokens = split_string(line, '\t');
        if (tokens.size() > 9) {
            double pval = std::stod(tokens[9]);
            if (!pvalue_ok(pval)) {
                return false;
            }
        }
    }
    return true;
}

bool all_gene_pvalues_valid(const std::string& path) {
    std::ifstream f(path);
    std::string line;
    std::getline(f, line); // skip header

    while (std::getline(f, line)) {
        auto tokens = split_string(line, '\t');
        if (!tokens.empty()) {
            double pval = std::stod(tokens.back());
            if (!pvalue_ok(pval)) {
                return false;
            }
        }
    }
    return true;
}

TEST_CASE("Poisson SPA") {
    Eigen::VectorXd mu(3);
    mu << 1.0, 2.0, 3.0;
    Eigen::VectorXd g(3);
    g << 1.0, -0.5, 2.0;

    const double pvalue = poisson_saddlepoint_pvalue(mu, g, 8.0, 13.5, 0.0294, 2.0);
    REQUIRE(pvalue == Approx(0.027114475361436057).epsilon(1e-10));

    REQUIRE(poisson_saddlepoint_pvalue(mu, g, 1.0, 13.5, 0.75, 2.0) == 0.75);
    REQUIRE(poisson_saddlepoint_pvalue(mu, g, 8.0, 13.5, 0.0294, 3.0) == 0.0294);
}

TEST_CASE("Cis window edges") {
    // Two chromosomes; windows are half-open index ranges [first, last).
    const std::vector<int> chr = {1, 1, 1, 2, 2};
    const std::vector<int> pos = {1000000, 5000000, 9000000, 1000000, 5000000};
    using W = std::pair<int, int>;

    // First variant of the file.
    REQUIRE(find_cis_window(chr, pos, 1, 0, 2000000) == W(0, 1));
    // Interior variant.
    REQUIRE(find_cis_window(chr, pos, 1, 4000000, 6000000) == W(1, 2));
    // Last variant of a chromosome that is not the last in the file.
    REQUIRE(find_cis_window(chr, pos, 1, 8000000, 10000000) == W(2, 3));
    // First variant of a later chromosome.
    REQUIRE(find_cis_window(chr, pos, 2, 0, 2000000) == W(3, 4));
    // Last variant of the file.
    REQUIRE(find_cis_window(chr, pos, 2, 4000000, 6000000) == W(4, 5));
    // Bounds are inclusive.
    REQUIRE(find_cis_window(chr, pos, 1, 5000000, 5000000) == W(1, 2));
    // Whole chromosome.
    REQUIRE(find_cis_window(chr, pos, 1, 0, 100000000) == W(0, 3));
    // No variant in range, and a chromosome with no variants.
    REQUIRE(find_cis_window(chr, pos, 1, 2000000, 3000000) == W(0, 0));
    REQUIRE(find_cis_window(chr, pos, 3, 0, 100000000) == W(0, 0));
}

void cleanup_output(const std::string& prefix) {
    std::remove((prefix + "-quasar-cis-variant.txt").c_str());
    std::remove((prefix + "-quasar-cis-region.txt").c_str());
}

TEST_CASE("LM smoke test") {
    std::string data_dir = EXAMPLE_DATA_DIR;
    std::string build_dir = BUILD_DIR;
    std::string out_prefix = build_dir + "/test_lm_output";

    cleanup_output(out_prefix);

    std::string cmd =
        "-p " + data_dir + "/chr22-n100 "
        "-b " + data_dir + "/mean-pheno-n100.bed "
        "-c " + data_dir + "/cov-n100.tsv "
        "-o " + out_prefix + " "
        "--model lm "
        "--mode cis";

    REQUIRE(run_quasar(cmd) == 0);
    REQUIRE(file_exists(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(file_exists(out_prefix + "-quasar-cis-region.txt"));

    {
        std::ifstream f(out_prefix + "-quasar-cis-variant.txt");
        std::string header;
        std::getline(f, header);
        REQUIRE(header.find("feature_id") != std::string::npos);
        REQUIRE(header.find("pvalue") != std::string::npos);
    }

    REQUIRE(all_variant_pvalues_valid(out_prefix + "-quasar-cis-variant.txt"));
    // 1 header + 20 genes = 21 lines
    REQUIRE(count_lines(out_prefix + "-quasar-cis-region.txt") == 21);
    REQUIRE(all_gene_pvalues_valid(out_prefix + "-quasar-cis-region.txt"));

    cleanup_output(out_prefix);
}

TEST_CASE("NB-GLM smoke test") {
    std::string data_dir = EXAMPLE_DATA_DIR;
    std::string build_dir = BUILD_DIR;
    std::string out_prefix = build_dir + "/test_nb_glm_output";

    cleanup_output(out_prefix);

    std::string cmd =
        "-p " + data_dir + "/chr22-n100 "
        "-b " + data_dir + "/sum-pheno-n100.bed "
        "-c " + data_dir + "/cov-n100.tsv "
        "-o " + out_prefix + " "
        "--model nb_glm "
        "--use-apl "
        "--mode cis";

    REQUIRE(run_quasar(cmd) == 0);
    REQUIRE(file_exists(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(file_exists(out_prefix + "-quasar-cis-region.txt"));

    {
        std::ifstream f(out_prefix + "-quasar-cis-variant.txt");
        std::string header;
        std::getline(f, header);
        REQUIRE(header.find("phi") != std::string::npos);
    }

    REQUIRE(all_variant_pvalues_valid(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(count_lines(out_prefix + "-quasar-cis-region.txt") == 21);
    REQUIRE(all_gene_pvalues_valid(out_prefix + "-quasar-cis-region.txt"));

    cleanup_output(out_prefix);
}

TEST_CASE("P-GLMM ID smoke test") {
    std::string data_dir = EXAMPLE_DATA_DIR;
    std::string build_dir = BUILD_DIR;
    std::string out_prefix = build_dir + "/test_p_glmm_id_output";

    cleanup_output(out_prefix);

    std::string cmd =
        "-p " + data_dir + "/chr22-n100 "
        "-b " + data_dir + "/sum-pheno-n100.bed "
        "-c " + data_dir + "/cov-n100.tsv "
        "-o " + out_prefix + " "
        "--model p_glmm_id "
        "--mode cis";

    REQUIRE(run_quasar(cmd) == 0);
    REQUIRE(file_exists(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(file_exists(out_prefix + "-quasar-cis-region.txt"));

    {
        std::ifstream f(out_prefix + "-quasar-cis-variant.txt");
        std::string header;
        std::getline(f, header);
        REQUIRE(header.find("glmm_converged") != std::string::npos);
        REQUIRE(header.find("sigma2") != std::string::npos);
    }

    REQUIRE(all_variant_pvalues_valid(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(count_lines(out_prefix + "-quasar-cis-region.txt") == 21);
    REQUIRE(all_gene_pvalues_valid(out_prefix + "-quasar-cis-region.txt"));

    cleanup_output(out_prefix);
}

TEST_CASE("LMM smoke test") {
    std::string data_dir = EXAMPLE_DATA_DIR;
    std::string build_dir = BUILD_DIR;
    std::string out_prefix = build_dir + "/test_lmm_output";

    cleanup_output(out_prefix);

    std::string cmd =
        "-p " + data_dir + "/chr22-n100 "
        "-b " + data_dir + "/mean-pheno-n100.bed "
        "-c " + data_dir + "/cov-n100.tsv "
        "-g " + data_dir + "/grm-n100.tsv "
        "-o " + out_prefix + " "
        "--model lmm "
        "--mode cis";

    REQUIRE(run_quasar(cmd) == 0);
    REQUIRE(file_exists(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(file_exists(out_prefix + "-quasar-cis-region.txt"));
    REQUIRE(all_variant_pvalues_valid(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(count_lines(out_prefix + "-quasar-cis-region.txt") == 21);
    REQUIRE(all_gene_pvalues_valid(out_prefix + "-quasar-cis-region.txt"));

    cleanup_output(out_prefix);
}

TEST_CASE("LM_CW smoke test") {
    std::string data_dir = EXAMPLE_DATA_DIR;
    std::string build_dir = BUILD_DIR;
    std::string out_prefix = build_dir + "/test_lm_cw_output";

    cleanup_output(out_prefix);

    std::string cmd =
        "-p " + data_dir + "/chr22-n100 "
        "-b " + data_dir + "/mean-pheno-n100.bed "
        "-c " + data_dir + "/cov-n100.tsv "
        "--n-cells-file " + data_dir + "/n-cells-n100.tsv "
        "-o " + out_prefix + " "
        "--model lm_cw "
        "--mode cis";

    REQUIRE(run_quasar(cmd) == 0);
    REQUIRE(file_exists(out_prefix + "-quasar-cis-variant.txt"));
    {
        std::ifstream f(out_prefix + "-quasar-cis-variant.txt");
        std::string header;
        std::getline(f, header);
        REQUIRE(header.find("delta") != std::string::npos);
    }
    REQUIRE(all_variant_pvalues_valid(out_prefix + "-quasar-cis-variant.txt"));
    REQUIRE(count_lines(out_prefix + "-quasar-cis-region.txt") == 21);
    REQUIRE(all_gene_pvalues_valid(out_prefix + "-quasar-cis-region.txt"));

    cleanup_output(out_prefix);
}
