// Independent zero-dependency ISO C++17 cross-check for PC-1729 (Theorems T1-T5).
// Compile: g++ -std=c++17 -O2 -Wall -Wextra -Werror cpp/crosscheck.cpp -o /tmp/crosscheck
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace {

constexpr double PI = 3.141592653589793238462643383279502884;

std::string read_file(const std::string& path) {
    std::ifstream ifs(path);
    if (!ifs) {
        throw std::runtime_error("Cannot open file: " + path);
    }
    std::ostringstream oss;
    oss << ifs.rdbuf();
    return oss.str();
}

// Extract numeric value of a unique key inside "cpp_reference" block.
double json_ref_double(const std::string& text, const std::string& key) {
    std::size_t blk = text.find("\"cpp_reference\"");
    if (blk == std::string::npos) {
        throw std::runtime_error("Missing cpp_reference block");
    }
    std::string needle = "\"" + key + "\"";
    std::size_t pos = text.find(needle, blk);
    if (pos == std::string::npos) {
        throw std::runtime_error("Missing key in cpp_reference: " + key);
    }
    pos = text.find(':', pos + needle.size());
    if (pos == std::string::npos) {
        throw std::runtime_error("Malformed JSON for key: " + key);
    }
    ++pos;
    while (pos < text.size() && (text[pos] == ' ' || text[pos] == '\t' || text[pos] == '\n' || text[pos] == '\r')) {
        ++pos;
    }
    std::size_t end = pos;
    while (end < text.size() && (std::isdigit(static_cast<unsigned char>(text[end])) || text[end] == '-' ||
                                 text[end] == '+' || text[end] == '.' || text[end] == 'e' || text[end] == 'E')) {
        ++end;
    }
    return std::stod(text.substr(pos, end - pos));
}

int json_ref_int(const std::string& text, const std::string& key) {
    return static_cast<int>(std::llround(json_ref_double(text, key)));
}

std::string json_ref_string(const std::string& text, const std::string& key) {
    std::size_t blk = text.find("\"cpp_reference\"");
    std::string needle = "\"" + key + "\"";
    std::size_t pos = text.find(needle, blk);
    if (pos == std::string::npos) throw std::runtime_error("Missing string key: " + key);
    pos = text.find(':', pos + needle.size());
    pos = text.find('"', pos + 1);
    std::size_t end = text.find('"', pos + 1);
    return text.substr(pos + 1, end - pos - 1);
}

// Symmetric Jacobi eigensolver returning sorted eigenvalues and eigenvectors (columns).
struct EigenResult {
    std::vector<double> vals;
    std::vector<std::vector<double>> vecs;  // vecs[k] = k-th eigenvector
};

EigenResult jacobi_eigen(const std::vector<std::vector<double>>& mat, int max_sweeps = 80) {
    const int n = static_cast<int>(mat.size());
    std::vector<std::vector<double>> A = mat;
    std::vector<std::vector<double>> V(n, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) V[i][i] = 1.0;

    for (int sweep = 0; sweep < max_sweeps; ++sweep) {
        double max_off = 0.0;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = std::abs(A[p][q]);
                if (apq > max_off) max_off = apq;
            }
        }
        if (max_off < 1e-13) break;
        for (int p = 0; p < n; ++p) {
            for (int q = p + 1; q < n; ++q) {
                double apq = A[p][q];
                if (std::abs(apq) < 1e-15) continue;
                double app = A[p][p];
                double aqq = A[q][q];
                double tau = (aqq - app) / (2.0 * apq);
                double t = (tau >= 0.0) ? (1.0 / (tau + std::sqrt(1.0 + tau * tau)))
                                        : (-1.0 / (-tau + std::sqrt(1.0 + tau * tau)));
                double c = 1.0 / std::sqrt(1.0 + t * t);
                double s = t * c;
                A[p][p] = app - t * apq;
                A[q][q] = aqq + t * apq;
                A[p][q] = A[q][p] = 0.0;
                for (int r = 0; r < n; ++r) {
                    if (r != p && r != q) {
                        double arp = A[r][p];
                        double arq = A[r][q];
                        A[r][p] = A[p][r] = c * arp - s * arq;
                        A[r][q] = A[q][r] = s * arp + c * arq;
                    }
                }
                for (int r = 0; r < n; ++r) {
                    double vrp = V[r][p];
                    double vrq = V[r][q];
                    V[r][p] = c * vrp - s * vrq;
                    V[r][q] = s * vrp + c * vrq;
                }
            }
        }
    }
    std::vector<int> order(n);
    for (int i = 0; i < n; ++i) order[i] = i;
    std::sort(order.begin(), order.end(), [&](int a, int b) { return A[a][a] < A[b][b]; });
    EigenResult res;
    res.vals.resize(n);
    res.vecs.assign(n, std::vector<double>(n, 0.0));
    for (int k = 0; k < n; ++k) {
        res.vals[k] = A[order[k]][order[k]];
        for (int r = 0; r < n; ++r) res.vecs[k][r] = V[r][order[k]];
    }
    return res;
}

double solve_linear_system(std::vector<std::vector<double>> A, std::vector<double> b, std::vector<double>& x) {
    const int n = static_cast<int>(b.size());
    for (int col = 0; col < n; ++col) {
        int piv = col;
        for (int r = col + 1; r < n; ++r) {
            if (std::abs(A[r][col]) > std::abs(A[piv][col])) piv = r;
        }
        std::swap(A[col], A[piv]);
        std::swap(b[col], b[piv]);
        double diag = A[col][col];
        if (std::abs(diag) < 1e-15) throw std::runtime_error("Singular matrix");
        for (int r = col + 1; r < n; ++r) {
            double f = A[r][col] / diag;
            for (int c = col; c < n; ++c) A[r][c] -= f * A[col][c];
            b[r] -= f * b[col];
        }
    }
    x.assign(n, 0.0);
    for (int r = n - 1; r >= 0; --r) {
        double s = b[r];
        for (int c = r + 1; c < n; ++c) s -= A[r][c] * x[c];
        x[r] = s / A[r][r];
    }
    double max_dx = 0.0;
    for (double v : x) max_dx = std::max(max_dx, std::abs(v));
    return max_dx;
}

// --- T1: Lambert W_{-1} Newton solver & product-state identities ---
double lambertw_m1(double z) {
    // Solve w * exp(w) = z for -1/e < z < 0, w < -1.
    double w = std::log(-z) - std::log(-std::log(-z));
    for (int it = 0; it < 60; ++it) {
        double ew = std::exp(w);
        double f = w * ew - z;
        double fp = ew * (w + 1.0);
        double dw = f / fp;
        w -= dw;
        if (std::abs(dw) < 1e-15 * (1.0 + std::abs(w))) break;
    }
    return w;
}

double check_t1(const std::string& data_dir) {
    std::string js = read_file(data_dir + "/results_t1.json");
    double c = json_ref_double(js, "c");
    double ell0 = json_ref_double(js, "ell0");
    double W = json_ref_double(js, "W");
    double eps_bar = json_ref_double(js, "eps_bar");
    double a = eps_bar / (4.0 * c * W * ell0);
    double w = lambertw_m1(-a);
    double n_star = std::exp(-w) / ell0;
    double n_ref = json_ref_double(js, "N_star");
    double err = std::abs(n_star - n_ref) / n_ref;

    double N1000 = 1000.0;
    double I_unif = 1.0 - std::exp(-2.0 * c * std::log(ell0 * N1000) / N1000);
    double sum_I = N1000 * I_unif;
    err = std::max(err, std::abs(sum_I - json_ref_double(js, "N_1000_sum_I")));
    double dE_b = 2.0 * c * W * std::log(ell0 * N1000);
    err = std::max(err, std::abs(dE_b - json_ref_double(js, "N_1000_dE_bound")));

    double gap = std::sqrt(1.0 + 4.0 * 0.5 * 0.5);
    err = std::max(err, std::abs(gap - json_ref_double(js, "dimer_gap")));
    err = std::max(err, std::abs(2.0 * gap * std::log(2.0) - json_ref_double(js, "dimer_2g_ln2")));
    return err;
}

// --- T2: Exact TPM Eqs. (4.2)-(4.3) minimization + finite FK ED vs TPM ---
std::pair<double, double> tpm_minima(int m, double alpha, int k_cut) {
    double Z = 2.0 * m + alpha * alpha;
    double d2 = 1.0 / Z;
    double d = std::sqrt(d2);
    double sk = std::sqrt(static_cast<double>(k_cut));
    struct Block { double p; int cnt; };
    std::vector<Block> blocks;
    if (alpha * alpha >= 1.0) {
        blocks.push_back({alpha * alpha / Z, 1});
        blocks.push_back({1.0 / Z, 1});
    } else {
        blocks.push_back({1.0 / Z, 1});
        blocks.push_back({alpha * alpha / Z, 1});
    }
    for (int r = 1; r < m; ++r) {
        blocks.push_back({std::pow(2.0, -r) / Z, 2 * (1 << r)});
    }
    blocks.push_back({std::pow(2.0, -m) / Z, 1 << m});
    double best_rho = 1e300;
    double best_nu = 1e300;
    double cum_p2 = 0.0;
    double cum_l1 = 0.0;
    for (const auto& bl : blocks) {
        int step_max = bl.cnt;
        for (int j = 1; j <= step_max; ++j) {
            if (bl.cnt > 64 && j != 1 && j != bl.cnt) continue;
            double p2 = std::min(1.0, cum_p2 + j * bl.p);
            double tau2 = std::max(0.0, 1.0 - p2);
            double l1 = cum_l1 + j * std::sqrt(bl.p);
            best_rho = std::min(best_rho, std::sqrt(tau2 / d2) + l1 / (d * sk));
            best_nu = std::min(best_nu, 2.0 * (tau2 / d2) + l1 / (d * sk));
        }
        cum_p2 += bl.cnt * bl.p;
        cum_l1 += bl.cnt * std::sqrt(bl.p);
    }
    return {best_rho, best_nu};
}

double check_t2(const std::string& data_dir) {
    std::string js = read_file(data_dir + "/results_t2.json");
    auto r1 = tpm_minima(4, 4.0, 16);
    auto r2 = tpm_minima(6, 16.0, 256);
    double err = std::max(std::abs(r1.first - json_ref_double(js, "m4_a4_k16_rho")),
                          std::abs(r1.second - json_ref_double(js, "m4_a4_k16_nu")));
    err = std::max(err, std::abs(r2.first - json_ref_double(js, "m6_a16_k256_rho")));
    err = std::max(err, std::abs(r2.second - json_ref_double(js, "m6_a16_k256_nu")));

    // Build m=3, alpha=4.0 biased FK Hamiltonian (dim = 7 * 8 = 56)
    const int m = 3;
    const int dw = 1 << m;
    const int T = 2 * m;
    const int dim = (T + 1) * dw;
    const double alpha = 4.0;
    auto h_gate = [&](int q) {
        std::vector<std::vector<double>> U(dw, std::vector<double>(dw, 0.0));
        double inv = 1.0 / std::sqrt(2.0);
        int bit = 1 << (m - 1 - q);
        for (int x = 0; x < dw; ++x) {
            int y = x ^ bit;
            U[x][x] += (x & bit) ? -inv : inv;
            U[y][x] += inv;
        }
        return U;
    };
    std::vector<std::vector<std::vector<double>>> gates;
    for (int q = 0; q < m; ++q) gates.push_back(h_gate(q));
    for (int q = 0; q < m; ++q) gates.push_back(h_gate(m - 1 - q));

    std::vector<std::vector<double>> H(dim, std::vector<double>(dim, 0.0));
    for (int x = 1; x < dw; ++x) H[x][x] += 1.0;
    for (int t = 1; t < T; ++t) {
        int o1 = (t - 1) * dw, o2 = t * dw;
        for (int i = 0; i < dw; ++i) {
            H[o1 + i][o1 + i] += 0.5;
            H[o2 + i][o2 + i] += 0.5;
            for (int j = 0; j < dw; ++j) {
                H[o2 + i][o1 + j] -= 0.5 * gates[t - 1][i][j];
                H[o1 + j][o2 + i] -= 0.5 * gates[t - 1][i][j];
            }
        }
    }
    double denom = 1.0 + alpha * alpha;
    int o1 = (T - 1) * dw, o2 = T * dw;
    for (int i = 0; i < dw; ++i) {
        H[o1 + i][o1 + i] += alpha * alpha / denom;
        H[o2 + i][o2 + i] += 1.0 / denom;
        for (int j = 0; j < dw; ++j) {
            H[o2 + i][o1 + j] -= (alpha / denom) * gates[T - 1][i][j];
            H[o1 + j][o2 + i] -= (alpha / denom) * gates[T - 1][i][j];
        }
    }
    EigenResult eig = jacobi_eigen(H, 60);
    double gap = eig.vals[1] - eig.vals[0];
    err = std::max(err, std::abs(gap - json_ref_double(js, "ed_m3_a4_gap")));

    auto run_tpm = [&](const std::vector<std::vector<double>>& Hm, double e0, int k_cut, int steps) {
        std::vector<double> v(dim, 0.0), w(dim, 0.0);
        v[0] = 1.0;
        for (int st = 0; st < steps; ++st) {
            for (int i = 0; i < dim; ++i) {
                double s = 4.0 * v[i];
                for (int j = 0; j < dim; ++j) s -= Hm[i][j] * v[j];
                w[i] = s;
            }
            if (k_cut < dim) {
                std::vector<int> idx(dim);
                for (int i = 0; i < dim; ++i) idx[i] = i;
                std::stable_sort(idx.begin(), idx.end(), [&](int a, int b) {
                    return std::abs(w[a]) > std::abs(w[b]);
                });
                std::vector<double> w2(dim, 0.0);
                for (int t = 0; t < k_cut; ++t) w2[idx[t]] = w[idx[t]];
                w.swap(w2);
            }
            double nrm = 0.0;
            for (double val : w) nrm += val * val;
            nrm = std::sqrt(nrm);
            for (int i = 0; i < dim; ++i) v[i] = w[i] / nrm;
        }
        double e = 0.0;
        for (int i = 0; i < dim; ++i) {
            double s = 0.0;
            for (int j = 0; j < dim; ++j) s += Hm[i][j] * v[j];
            e += v[i] * s;
        }
        return e - e0;
    };
    err = std::max(err, std::abs(run_tpm(H, eig.vals[0], 2, 40) - json_ref_double(js, "ed_m3_a4_tpm_k2_err")));
    err = std::max(err, std::abs(run_tpm(H, eig.vals[0], 4, 40) - json_ref_double(js, "ed_m3_a4_tpm_k4_err")));
    // Also cross-check nonzero output penalty mu = 0.5 (E0 > 0 strictly!)
    std::vector<std::vector<double>> Hmu = H;
    for (int i = 0; i < dw; ++i) Hmu[o2 + i][o2 + i] += 0.5;
    EigenResult eig_mu = jacobi_eigen(Hmu, 60);
    err = std::max(err, std::abs(eig_mu.vals[0] - json_ref_double(js, "ed_m3_a4_mu05_E0")));
    err = std::max(err, std::abs((eig_mu.vals[1] - eig_mu.vals[0]) - json_ref_double(js, "ed_m3_a4_mu05_gap")));
    err = std::max(err, std::abs(run_tpm(Hmu, eig_mu.vals[0], 2, 40) - json_ref_double(js, "ed_m3_a4_mu05_tpm_k2_err")));
    return err;
}

// --- T3: Exact GF(2) balanced cut-rank + Eckart-Young bound ---
int gf2_rank_mat(const std::vector<std::uint64_t>& rows_in) {
    std::vector<std::uint64_t> pivots;
    for (std::uint64_t r : rows_in) {
        for (std::uint64_t p : pivots) {
            int hb = 63 - __builtin_clzll(p);
            if ((r >> hb) & 1ULL) r ^= p;
        }
        if (r != 0) {
            pivots.push_back(r);
            std::sort(pivots.begin(), pivots.end(), std::greater<std::uint64_t>());
        }
    }
    return static_cast<int>(pivots.size());
}

int min_bal_cut_rank(const std::vector<std::vector<int>>& adj) {
    const int n = static_cast<int>(adj.size());
    const int m = n / 2;
    int best = m + 1;
    std::vector<int> sel(n - 1, 0);
    std::fill(sel.begin(), sel.begin() + (m - 1), 1);
    do {
        std::vector<int> A = {0}, B;
        for (int i = 1; i < n; ++i) {
            if (sel[i - 1]) A.push_back(i);
            else B.push_back(i);
        }
        std::vector<std::uint64_t> rows;
        rows.reserve(m);
        for (int a : A) {
            std::uint64_t mask = 0;
            for (int j = 0; j < m; ++j) {
                if (adj[a][B[j]]) mask |= (1ULL << j);
            }
            if (mask) rows.push_back(mask);
        }
        best = std::min(best, gf2_rank_mat(rows));
    } while (std::prev_permutation(sel.begin(), sel.end()));
    return best;
}

std::vector<std::vector<int>> seeded_gnp(int n, std::uint64_t seed) {
    std::vector<std::vector<int>> A(n, std::vector<int>(n, 0));
    std::uint64_t st = seed;
    for (int i = 0; i < n; ++i) {
        for (int j = i + 1; j < n; ++j) {
            st = 6364136223846793005ULL * st + 1442695040888963407ULL;
            int bit = static_cast<int>((st >> 63) & 1ULL);
            A[i][j] = A[j][i] = bit;
        }
    }
    return A;
}

double check_t3(const std::string& data_dir) {
    std::string js = read_file(data_dir + "/results_t3.json");
    double err = 0.0;
    // K33
    std::vector<std::vector<int>> K33(6, std::vector<int>(6, 0));
    for (int i = 0; i < 3; ++i) for (int j = 3; j < 6; ++j) K33[i][j] = K33[j][i] = 1;
    err = std::max(err, std::abs(double(min_bal_cut_rank(K33) - json_ref_int(js, "K33_min_rank"))));
    // Q3
    std::vector<std::vector<int>> Q3(8, std::vector<int>(8, 0));
    for (int u = 0; u < 8; ++u) for (int b = 0; b < 3; ++b) Q3[u][u ^ (1 << b)] = 1;
    err = std::max(err, std::abs(double(min_bal_cut_rank(Q3) - json_ref_int(js, "Q3_min_rank"))));
    // Petersen
    std::vector<std::pair<int, int>> pe = {
        {0, 1}, {1, 2}, {2, 3}, {3, 4}, {4, 0},
        {5, 7}, {7, 9}, {9, 6}, {6, 8}, {8, 5},
        {0, 5}, {1, 6}, {2, 7}, {3, 8}, {4, 9}
    };
    std::vector<std::vector<int>> PET(10, std::vector<int>(10, 0));
    for (auto e : pe) PET[e.first][e.second] = PET[e.second][e.first] = 1;
    int r_pet = min_bal_cut_rank(PET);
    err = std::max(err, std::abs(double(r_pet - json_ref_int(js, "Petersen_min_rank"))));
    // Parse seeds from gnp10_name / gnp12_name
    std::string g10 = json_ref_string(js, "gnp10_name");
    std::uint64_t s10 = std::stoull(g10.substr(g10.find("seed") + 4));
    err = std::max(err, std::abs(double(min_bal_cut_rank(seeded_gnp(10, s10)) - json_ref_int(js, "gnp10_min_rank"))));
    std::string g12 = json_ref_string(js, "gnp12_name");
    std::uint64_t s12 = std::stoull(g12.substr(g12.find("seed") + 4));
    err = std::max(err, std::abs(double(min_bal_cut_rank(seeded_gnp(12, s12)) - json_ref_int(js, "gnp12_min_rank"))));
    // Petersen D=2 bound
    double p_hold = 1.0 / 3.0;
    double bd2 = std::min(1.0, std::sqrt(1.0 - p_hold) + std::sqrt(p_hold * 2.0 / double(1 << r_pet)));
    err = std::max(err, std::abs(bd2 - json_ref_double(js, "pet_D2_bound")));
    // Explicit penalized T3 clock matrix: T=48 (Tc=16), mu=0.5 (E0 > 0 strictly!)
    const int Tc = 16;
    const int T = 3 * Tc;
    const int dclk = T + 1;
    std::vector<std::vector<double>> Lclk(dclk, std::vector<double>(dclk, 0.0));
    for (int t = 0; t < T; ++t) {
        Lclk[t][t] += 0.5;
        Lclk[t + 1][t + 1] += 0.5;
        Lclk[t][t + 1] -= 0.5;
        Lclk[t + 1][t] -= 0.5;
    }
    Lclk[T][T] += 0.5;
    EigenResult eclk = jacobi_eigen(Lclk, 120);
    double ph = 0.0;
    for (int t = 2 * Tc; t <= T; ++t) ph += eclk.vecs[0][t] * eclk.vecs[0][t];
    err = std::max(err, std::abs(eclk.vals[0] - json_ref_double(js, "T48_mu05_E0")));
    err = std::max(err, std::abs(ph - json_ref_double(js, "T48_mu05_p_hold")));
    return err;
}

// --- T4: Seniority-zero pairing FCI + Newton HF p-CCD ---
std::pair<double, double> solve_pairing(int M, double G) {
    int m = M / 2;
    std::vector<double> eps(M);
    for (int p = 0; p < M; ++p) eps[p] = (p + 1) - 0.5 * (M + 1);
    std::vector<int> states;
    for (int mask = 0; mask < (1 << M); ++mask) {
        if (__builtin_popcount(mask) == m) states.push_back(mask);
    }
    int dim = static_cast<int>(states.size());
    std::vector<int> idx(1 << M, -1);
    for (int i = 0; i < dim; ++i) idx[states[i]] = i;
    std::vector<std::vector<double>> H(dim, std::vector<double>(dim, 0.0));
    for (int r = 0; r < dim; ++r) {
        int s = states[r];
        double diag = -G * m;
        for (int p = 0; p < M; ++p) if ((s >> p) & 1) diag += 2.0 * eps[p];
        H[r][r] = diag;
        for (int p = 0; p < M; ++p) {
            if (!((s >> p) & 1)) continue;
            for (int q = 0; q < M; ++q) {
                if ((s >> q) & 1) continue;
                int s2 = (s ^ (1 << p)) | (1 << q);
                H[idx[s2]][r] -= G;
            }
        }
    }
    EigenResult eig = jacobi_eigen(H, 60);
    double e_fci = eig.vals[0];

    // Continuation Newton-Raphson for HF p-CCD
    int v = M - m;
    int nv = m * v;
    std::vector<double> t(nv, 0.0);
    auto eval_R = [&](const std::vector<double>& tv, double Gc) {
        std::vector<double> sr(m, 0.0), sc(v, 0.0);
        for (int i = 0; i < m; ++i) for (int a = 0; a < v; ++a) {
            sr[i] += tv[i * v + a];
            sc[a] += tv[i * v + a];
        }
        std::vector<double> R(nv, 0.0);
        for (int i = 0; i < m; ++i) for (int a = 0; a < v; ++a) {
            double tia = tv[i * v + a];
            R[i * v + a] = -Gc + 2.0 * (eps[a + m] - eps[i]) * tia - Gc * (sr[i] + sc[a]) + 2.0 * Gc * tia -
                           Gc * sr[i] * sc[a] + 2.0 * Gc * tia * (sr[i] + sc[a]) - 2.0 * Gc * tia * tia;
        }
        return R;
    };
    int nsteps = 25;
    for (int st = 1; st <= nsteps; ++st) {
        double Gc = G * st / nsteps;
        for (int it = 0; it < 30; ++it) {
            auto R = eval_R(t, Gc);
            double rn = 0.0;
            for (double val : R) rn = std::max(rn, std::abs(val));
            if (rn < 1e-13) break;
            std::vector<std::vector<double>> J(nv, std::vector<double>(nv, 0.0));
            const double h = 1e-7;
            for (int c = 0; c < nv; ++c) {
                auto tp = t, tm = t;
                tp[c] += h; tm[c] -= h;
                auto Rp = eval_R(tp, Gc), Rm = eval_R(tm, Gc);
                for (int r = 0; r < nv; ++r) J[r][c] = (Rp[r] - Rm[r]) / (2.0 * h);
            }
            std::vector<double> dx;
            std::vector<double> negR(nv);
            for (int r = 0; r < nv; ++r) negR[r] = -R[r];
            solve_linear_system(J, negR, dx);
            for (int i = 0; i < nv; ++i) t[i] += dx[i];
        }
    }
    double e_hf = -G * m;
    for (int i = 0; i < m; ++i) e_hf += 2.0 * eps[i];
    double sum_t = 0.0;
    for (double val : t) sum_t += val;
    double e_cc = e_hf - G * sum_t;
    return {e_fci, e_cc};
}

double check_t4(const std::string& data_dir) {
    std::string js = read_file(data_dir + "/results_t4.json");
    auto p4 = solve_pairing(4, 0.5);
    auto p6 = solve_pairing(6, 0.5);
    auto p8 = solve_pairing(8, 0.4);
    double err = std::max(std::abs(p4.first - json_ref_double(js, "m4_g05_E_fci")),
                          std::abs(p4.second - json_ref_double(js, "m4_g05_E_pccd")));
    err = std::max(err, std::abs(p6.first - json_ref_double(js, "m6_g05_E_fci")));
    err = std::max(err, std::abs(p6.second - json_ref_double(js, "m6_g05_E_pccd")));
    err = std::max(err, std::abs(p8.first - json_ref_double(js, "m8_g04_E_fci")));
    err = std::max(err, std::abs(p8.second - json_ref_double(js, "m8_g04_E_pccd")));
    return err;
}

// --- T5: Clock spectrum, NO-instance lowest eigenvalue, 2-site & 4-site Hubbard SW ---
double no_inst_e0(int T) {
    double p_acc = 1.0 / 3.0, p_rej = 2.0 / 3.0;
    double va0 = std::sqrt(p_acc), va1 = std::sqrt(p_rej);
    int dim = 2 * T;
    std::vector<std::vector<double>> H(dim, std::vector<double>(dim, 0.0));
    for (int t = 0; t < T - 1; ++t) {
        for (int s = 0; s < 2; ++s) {
            H[2 * t + s][2 * t + s] += 0.5;
            H[2 * (t + 1) + s][2 * (t + 1) + s] += 0.5;
            H[2 * t + s][2 * (t + 1) + s] -= 0.5;
            H[2 * (t + 1) + s][2 * t + s] -= 0.5;
        }
    }
    H[1][1] += 1.0;  // |0><0| x |1><1|
    int o = 2 * (T - 1);
    H[o][o] += 1.0 - va0 * va0;
    H[o][o + 1] += -va0 * va1;
    H[o + 1][o] += -va0 * va1;
    H[o + 1][o + 1] += 1.0 - va1 * va1;
    // Shifted inverse power iteration to avoid slow 128x128 Jacobi!
    // Solve H x = v with tight tolerance by Gaussian elimination (dim<=128, instant!).
    std::vector<double> v(dim, 1.0 / std::sqrt(static_cast<double>(dim)));
    std::vector<double> x;
    for (int it = 0; it < 40; ++it) {
        solve_linear_system(H, v, x);
        double nrm = 0.0;
        for (double val : x) nrm += val * val;
        nrm = std::sqrt(nrm);
        for (int i = 0; i < dim; ++i) v[i] = x[i] / nrm;
    }
    double e0 = 0.0;
    for (int i = 0; i < dim; ++i) {
        double s = 0.0;
        for (int j = 0; j < dim; ++j) s += H[i][j] * v[j];
        e0 += v[i] * s;
    }
    return e0;
}

std::pair<double, double> hubbard_sw_point(int nsites, const std::vector<std::pair<int, int>>& edges, double U) {
    int nu = nsites / 2;
    std::vector<std::pair<int, int>> basis;
    std::vector<int> ups, dns;
    for (int m = 0; m < (1 << nsites); ++m) {
        if (__builtin_popcount(m) == nu) { ups.push_back(m); dns.push_back(m); }
    }
    for (int u : ups) for (int d : dns) basis.push_back({u, d});
    int dim = static_cast<int>(basis.size());
    std::vector<std::vector<double>> idx(1 << nsites, std::vector<double>(1 << nsites, -1));
    for (int k = 0; k < dim; ++k) idx[basis[k].first][basis[k].second] = k;

    auto hop = [&](int mask, int i, int j) -> std::pair<int, int> {
        if (!((mask >> j) & 1) || ((mask >> i) & 1)) return {-1, 0};
        int lo = std::min(i, j), hi = std::max(i, j), btw = 0;
        for (int k = lo + 1; k < hi; ++k) btw += (mask >> k) & 1;
        return {(mask ^ (1 << j)) | (1 << i), (btw & 1) ? -1 : 1};
    };

    std::vector<std::vector<double>> H_fh(dim, std::vector<double>(dim, 0.0));
    std::vector<int> sing;
    for (int col = 0; col < dim; ++col) {
        int u = basis[col].first, d = basis[col].second;
        H_fh[col][col] += U * __builtin_popcount(u & d);
        if ((u & d) == 0) sing.push_back(col);
        for (auto e : edges) {
            int i = e.first, j = e.second;
            for (auto ab : std::vector<std::pair<int, int>>{{i, j}, {j, i}}) {
                auto ru = hop(u, ab.first, ab.second);
                if (ru.first >= 0) H_fh[static_cast<int>(idx[ru.first][d])][col] += -ru.second;
                auto rd = hop(d, ab.first, ab.second);
                if (rd.first >= 0) H_fh[static_cast<int>(idx[u][rd.first])][col] += -rd.second;
            }
        }
    }
    int ds = static_cast<int>(sing.size());
    std::vector<double> phase(ds, 1.0);
    std::vector<int> smap(dim, -1);
    for (int p = 0; p < ds; ++p) {
        smap[sing[p]] = p;
        int u = basis[sing[p]].first, d = basis[sing[p]].second, inv = 0;
        for (int sd = 0; sd < nsites; ++sd) if ((d >> sd) & 1)
            for (int su = sd + 1; su < nsites; ++su) if ((u >> su) & 1) ++inv;
        phase[p] = (inv & 1) ? -1.0 : 1.0;
    }
    double J = 4.0 / U;
    std::vector<std::vector<double>> H_heis(ds, std::vector<double>(ds, 0.0));
    for (int c = 0; c < ds; ++c) {
        int u = basis[sing[c]].first, d = basis[sing[c]].second;
        for (auto e : edges) {
            int i = e.first, j = e.second;
            int si = ((u >> i) & 1) ? 0 : 1, sj = ((u >> j) & 1) ? 0 : 1;
            if (si != sj) {
                H_heis[c][c] -= 0.5 * J;
                int u2 = u ^ (1 << i) ^ (1 << j);
                int d2 = d ^ (1 << i) ^ (1 << j);
                int r = smap[static_cast<int>(idx[u2][d2])];
                H_heis[r][c] += 0.5 * J * phase[r] * phase[c];
            }
        }
    }
    EigenResult efh = jacobi_eigen(H_fh, 80);
    EigenResult eh = jacobi_eigen(H_heis, 80);
    double ov = 0.0;
    for (int p = 0; p < ds; ++p) ov += efh.vecs[0][sing[p]] * eh.vecs[0][p];
    ov = std::abs(ov);
    double dist = std::sqrt(std::max(0.0, 2.0 * (1.0 - ov)));
    return {efh.vals[0], dist};
}

double check_t5(const std::string& data_dir) {
    std::string js = read_file(data_dir + "/results_t5.json");
    double lam1_64 = 2.0 * std::pow(std::sin(PI / 128.0), 2);
    double err = std::abs(lam1_64 - json_ref_double(js, "T64_lam1"));
    err = std::max(err, std::abs(no_inst_e0(32) - json_ref_double(js, "T32_E0_no")));
    err = std::max(err, std::abs(no_inst_e0(64) - json_ref_double(js, "T64_E0_no")));
    auto d2 = hubbard_sw_point(2, {{0, 1}}, 16.0);
    err = std::max(err, std::abs(d2.first - json_ref_double(js, "dimer_U16_E_fh")));
    err = std::max(err, std::abs(d2.second - json_ref_double(js, "dimer_U16_dist")));
    auto s4a = hubbard_sw_point(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, 16.0);
    auto s4b = hubbard_sw_point(4, {{0, 1}, {1, 2}, {2, 3}, {3, 0}}, 64.0);
    err = std::max(err, std::abs(s4a.first - json_ref_double(js, "sq4_U16_E_fh")));
    err = std::max(err, std::abs(s4a.second - json_ref_double(js, "sq4_U16_dist")));
    err = std::max(err, std::abs(s4b.second - json_ref_double(js, "sq4_U64_dist")));
    return err;
}

}  // namespace

int main(int argc, char** argv) {
    std::string data_dir = (argc > 1) ? argv[1] : "data";
    try {
        double e1 = check_t1(data_dir);
        double e2 = check_t2(data_dir);
        double e3 = check_t3(data_dir);
        double e4 = check_t4(data_dir);
        double e5 = check_t5(data_dir);
        std::cout << std::scientific << std::setprecision(3)
                  << "CPP_CROSSCHECK T1=" << e1 << " T2=" << e2 << " T3=" << e3
                  << " T4=" << e4 << " T5=" << e5 << "\n";
        const double tol = 1e-10;
        if (e1 > tol || e2 > tol || e3 > tol || e4 > tol || e5 > tol) {
            std::cerr << "FAIL: C++17 cross-check exceeded tolerance " << tol << "\n";
            return 1;
        }
        std::cout << "CPP_CROSSCHECK_PASS\n";
        return 0;
    } catch (const std::exception& ex) {
        std::cerr << "ERROR: " << ex.what() << "\n";
        return 2;
    }
}
