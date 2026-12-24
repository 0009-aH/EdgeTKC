#include "Baselines.h"
#include "EdgeTKC.h"

#include <cmath>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>

tkc::Vertex parseUnsigned(const std::string& s) {
    if (s.empty()) throw std::invalid_argument("Expected an unsigned integer");
    tkc::Vertex id = 0;
    for (char c : s) {
        if (c < '0' || c > '9') throw std::invalid_argument("Expected an unsigned integer");
        unsigned digit = c - '0';
        if (id > (std::numeric_limits<tkc::Vertex>::max() - digit) / 10)
            throw std::out_of_range("Unsigned integer out of range");
        id = id * 10 + digit;
    }
    return id;
}

template<class Sketch>
int run(const char* path, Sketch sketch, double H) {
    std::ifstream input(path);
    if (!input) throw std::runtime_error("Cannot open input");

    std::string line, u, v, extra;
    double start = 0, last = 0, t;
    bool first = true;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof() || row.peek() == '#') continue;
        if (!(row >> u >> v >> t) || (row >> extra) || !std::isfinite(t))
            throw std::invalid_argument("Expected source destination timestamp");
        if (first) start = t;
        else if (t < last) throw std::invalid_argument("Unsorted timestamps");
        first = false;
        last = t;
        sketch.Update(parseUnsigned(u), parseUnsigned(v), t - start);
    }
    if (input.bad() || first) throw std::runtime_error("Empty or unreadable stream");

    const double t_query = last - start;
    const auto R = sketch.Detect(H, t_query);
    std::cout << std::setprecision(17);
    for (auto v : R) std::cout << v << ' ' << sketch.Estimate(v, t_query) << '\n';
    return 0;
}

double parseReal(const std::string& s) {
    std::size_t end;
    double x = std::stod(s, &end);
    if (end != s.size() || !std::isfinite(x)) throw std::invalid_argument("Expected a finite number");
    return x;
}

int main(int argc, char** argv) try {
    if (argc < 2 || (argc > 2 && argc % 2 == 0))
        throw std::invalid_argument("Usage: EdgeTKC input.txt [algorithm [--H H] [--M KB] "
                                    "[--beta beta] [--tau seconds] [--d d] [--L L] [--seed seed]]");

    const std::string algorithm = argc > 2 ? argv[2] : "EdgeTKC";
    tkc::Parameters params;
    double H = tkc::H0;
    std::size_t M = 32, d = 4, L = 16;
    std::uint64_t seed = 7101;
    bool edgeOptions = false;
    for (int i = 3; i < argc; i += 2) {
        std::string option = argv[i], value = argv[i + 1];
        if (option == "--H") H = parseReal(value);
        else if (option == "--M") M = parseUnsigned(value);
        else if (option == "--beta") params.beta = parseReal(value);
        else if (option == "--tau") params.tau = parseReal(value);
        else if (option == "--seed") seed = parseUnsigned(value);
        else if (option == "--d") { d = parseUnsigned(value); edgeOptions = true; }
        else if (option == "--L") { L = parseUnsigned(value); edgeOptions = true; }
        else throw std::invalid_argument("Unknown option: " + option);
    }
    if (H <= 0 || M < 32 || M > 1024 || (M & (M - 1)))
        throw std::invalid_argument("Expected H > 0 and M in {32,64,128,256,512,1024} KB");
    M *= 1024;
    if (algorithm == "TAS-TKC" || algorithm == "ATAS-TKC" || algorithm == "TAS-PFAH") {
        if (edgeOptions) throw std::invalid_argument("d and L are EdgeTKC options");
        if (algorithm == "TAS-TKC") return run(argv[1], TAS_TKC(M, seed, params), H);
        if (algorithm == "ATAS-TKC") return run(argv[1], ATAS_TKC(M, seed, params), H);
        return run(argv[1], TAS_PFAH(M, seed, params), H);
    }

    using Mode = EdgeTKC::Mode;
    Mode mode;
    if (algorithm == "EdgeTKC") mode = Mode::EdgeTKC;
    else if (algorithm == "EdgeTKC(PURE)") mode = Mode::PURE;
    else if (algorithm == "EdgeTKC(CC)") mode = Mode::CC;
    else if (algorithm == "EdgeTKC(PR)") mode = Mode::PR;
    else if (algorithm == "EdgeTKC(CC_PR)") mode = Mode::CC_PR;
    else throw std::invalid_argument("Unknown algorithm: " + algorithm);

    const auto Q = M / sizeof(tkc::Record);
    if (!d || d > Q / 2 || Q % (2 * d)) throw std::invalid_argument("Expected Q = 2 * w_a * d");
    const auto w_a = Q / (2 * d);
    return run(argv[1], EdgeTKC(w_a, d, L, mode, seed, params), H);
} catch (const std::exception& e) {
    std::cerr << e.what() << '\n';
    return 1;
}
