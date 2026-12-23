// C++17.  Example: g++ -O3 -march=native -std=c++17 -fopenmp sieve.cpp -o sieve
// Run ./sieve bounds.txt.  OpenMP is optional.  Each input row is k ell t.
// The interval is 2 <= x < 2^t.  Exit status 0 certifies no survivors,
// 1 reports surviving local candidates, and 2 indicates an error.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using Word = std::uint64_t;

struct Test {
    int p;
    std::vector<unsigned char> ok;
    int count;
    double cost;
};

static int power(int a, int b, int p) {
    int v = 1;
    for (; b; b >>= 1, a = a * a % p)
        if (b & 1) v = v * a % p;
    return v;
}

static std::vector<Test> local_tests(int k, int ell) {
    std::vector<Test> tests;
    for (int p = 3; p <= 1000; p += 2) {
        bool prime = true;
        for (int d = 3; d*d <= p; d += 2)
            if (p % d == 0) { prime = false; break; }
        if (!prime || k % (p-1) == 0 || ell % (p-1) == 0) continue;

        // Full blocks of p consecutive powers sum to zero modulo p.
        // Consequently S_j(z) = sum_{i<z} i^j depends only on z mod p.
        std::vector<unsigned char> image(p), ok(p);
        std::vector<int> f(p);
        int u = 0, v = 0;
        for (int x = 0; x < p; ++x) {
            image[v] = 1;                   // v = S_ell(x)
            v = (v + power(x, ell, p)) % p;
            f[x] = (u + v) % p;             // S_k(x) + S_ell(x+1)
            u = (u + power(x, k, p)) % p;
        }
        if (u || v) throw std::logic_error("nonperiodic power sum");
        int count = 0;
        for (int x = 0; x < p; ++x) count += (ok[x] = image[f[x]]);
        if (count < p)
            tests.push_back({p, ok, count, std::log(double(count))/std::log(double(p))});
    }
    // Ordering and choice of CRT modulus affect only the running time.
    std::sort(tests.begin(), tests.end(), [](const Test& a, const Test& b) {
        return a.cost != b.cost ? a.cost < b.cost : a.p < b.p;
    });
    return tests;
}

// For each allowed class b modulo M, test x = b + j*M in blocks of
// 64 values of j.  Each row of a mask table describes one b mod p.
constexpr int masks = 10;
constexpr int max_words = 128;
struct Plan {
    Word M = 1, classes = 1;
    std::vector<Test> crt, rest;
};

static Plan select_plan(const std::vector<Test>& tests, Word N) {
    Plan best;
    double score = std::numeric_limits<double>::infinity();
    for (Word target = 1; target <= 4096; target *= 2) {
        Plan a;
        for (const Test& z : tests) {
            if (a.M <= N / target / z.p) {
                a.M *= z.p;
                a.classes *= z.count;
                a.crt.push_back(z);
            } else a.rest.push_back(z);
        }
        const Word words = (1 + (N-1)/a.M + 63) / 64;
        if (words > max_words || a.rest.size() < masks) continue;
        const double estimate = double(a.classes) * (18.0 + words);
        if (estimate < score) { best = a; score = estimate; }
    }
    if (!std::isfinite(score)) throw std::runtime_error("no suitable CRT plan");
    std::sort(best.rest.begin(), best.rest.end(), [](const Test& a, const Test& b) {
        int diff = a.count*b.p - b.count*a.p;
        return diff ? diff < 0 : a.p < b.p;
    });
    return best;
}

// All additions have operands below M <= N <= 2^63.
static Word add_mod(Word a, Word b, Word M) {
    Word v = a + b;
    return v < M ? v : v - M;
}

// The CRT basis element for p is (M/p) times its inverse factor modulo p.
// Splitting the sum keeps storage close to the square root of the number
// of admissible classes.  Each pair of partial sums gives exactly one class.
static void extend(std::vector<Word>& sums, Word M, const Test& z) {
    const Word h = M / z.p;
    const int inv = power(int(h % z.p), z.p - 2, z.p);
    std::vector<Word> next;
    next.reserve(sums.size()*z.count);
    for (int a = 0; a < z.p; ++a) if (z.ok[a]) {
        const Word contribution = h * ((a * inv) % z.p);
        for (Word v : sums) next.push_back(add_mod(v, contribution, M));
    }
    sums.swap(next);
}

static Word sieve(int k, int ell, int t) {
    const Word N = Word(1) << t;
    Plan a = select_plan(local_tests(k, ell), N);
    const Word M = a.M, quotient = N/M, remainder = N%M;
    const int words = int((1 + (N-1)/M + 63) / 64);
    std::vector<Word> left{0}, right{0};
    for (const Test& z : a.crt)
        extend(left.size() <= right.size() ? left : right, M, z);
    if (left.size() < right.size()) left.swap(right);
    if (left.size()*right.size() != a.classes) throw std::logic_error("CRT class count");

    std::array<std::vector<Word>, masks> table;
    for (int i = 0; i < masks; ++i) {
        const Test& z = a.rest[i];
        table[i].resize(z.p * words);
        const int step = int(M % z.p);
        for (int b = 0; b < z.p; ++b) {
            int r = b;
            for (int j = 0; j < 64*words; ++j) {
                if (z.ok[r]) table[i][b*words + j/64] |= Word(1) << (j%64);
                r += step;
                if (r >= z.p) r -= z.p;
            }
        }
    }

    Word survivors = 0, first = N;
#ifdef _OPENMP
#pragma omp parallel for reduction(+:survivors) reduction(min:first) schedule(static)
#endif
    for (std::size_t i = 0; i < left.size(); ++i) {
        std::array<Word, max_words> bits;
        for (Word v : right) {
            const Word b = add_mod(left[i], v, M);
            const Word length = quotient + (b < remainder);
            const Word* row[masks];
            for (int h = 0; h < masks; ++h)
                row[h] = table[h].data() + (b % a.rest[h].p)*words;
            for (int w = 0; w < words; ++w) {
                Word z = ~Word(0);
                for (int h = 0; h < masks; ++h) z &= row[h][w];
                bits[w] = z;
            }
            for (int w = 0; w < words; ++w) {
                for (Word z = bits[w]; z; z &= z-1) {
                    const Word j = 64*w + __builtin_ctzll(z);
                    if (j >= length) continue;  // removes final padding before multiplication
                    const Word x = b + M*j;
                    if (x < 2) continue;
                    std::size_t h = masks;
                    while (h < a.rest.size() && a.rest[h].ok[x % a.rest[h].p]) ++h;
                    if (h == a.rest.size()) {
                        ++survivors;
                        if (x < first) first = x;
                    }
                }
            }
        }
    }
    std::cout << k << ' ' << ell << ' ' << t << "  survivors=" << survivors;
    if (survivors) std::cout << "  first=" << first;
    std::cout << std::endl;
    return survivors;
}

int main(int argc, char** argv) try {
    if (argc != 2) throw std::runtime_error("usage: sieve bounds.txt");
    std::ifstream input(argv[1]);
    if (!input) throw std::runtime_error("cannot open input file");
    bool any = false, clean = true;
    std::string line;
    while (std::getline(input, line)) {
        std::istringstream row(line);
        row >> std::ws;
        if (row.eof()) continue;
        int k, ell, t;
        std::string extra;
        if (!(row >> k >> ell >> t) || (row >> extra) ||
            k <= 0 || ell <= 0 || t < 0 || t > 63)
            throw std::runtime_error("expected positive k, ell and 0 <= t <= 63");
        any = true;
        if (sieve(k, ell, t) != 0) clean = false;
    }
    if (!input.eof() || !any) throw std::runtime_error("incomplete or empty input");
    return clean ? 0 : 1;
} catch (const std::exception& e) {
    std::cerr << "sieve: " << e.what() << '\n';
    return 2;
}
