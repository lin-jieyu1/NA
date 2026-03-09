#include <vector>
#include <string>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <iostream>
#include "eigen-5.0.0/Eigen/Dense"
#include "eigen-5.0.0/Eigen/Sparse"
#include "eigen-5.0.0/Eigen/IterativeLinearSolvers"


using std::vector;
using std::string;


static inline int findSpan(int n, int p, double u, const vector<double>& U) {

    if (u >= U[n + 1]) return n;
    if (u <= U[p])     return p;

    int low = p, high = n + 1;
    int mid = (low + high) >> 1;
    while (u < U[mid] || u >= U[mid + 1]) {
        if (u < U[mid]) high = mid;
        else            low = mid;
        mid = (low + high) >> 1;
    }
    return mid;
}

static inline vector<double> basisFuns(int i, double u, int p, const vector<double>& U) {
    vector<double> N(p + 1, 0.0), left(p + 1, 0.0), right(p + 1, 0.0);
    N[0] = 1.0;

    for (int j = 1; j <= p; ++j) {
        left[j]  = u - U[i + 1 - j];
        right[j] = U[i + j] - u;

        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            double denom = right[r + 1] + left[j - r];
            double temp  = (denom == 0.0) ? 0.0 : (N[r] / denom);

            N[r] = saved + right[r + 1] * temp;
            saved = left[j - r] * temp;
        }
        N[j] = saved;
    }
    return N;
}


static inline vector<vector<double>> dersBasisFuns(int i, double u, int p, int nDer, const vector<double>& U) {
    if (nDer > p) nDer = p;

    vector<vector<double>> ders(nDer + 1, vector<double>(p + 1, 0.0));
    vector<vector<double>> ndu(p + 1, vector<double>(p + 1, 0.0));
    vector<double> left(p + 1, 0.0), right(p + 1, 0.0);

    ndu[0][0] = 1.0;

    for (int j = 1; j <= p; ++j) {
        left[j]  = u - U[i + 1 - j];
        right[j] = U[i + j] - u;

        double saved = 0.0;
        for (int r = 0; r < j; ++r) {
            ndu[j][r] = right[r + 1] + left[j - r];
            double denom = ndu[j][r];
            double temp  = (denom == 0.0) ? 0.0 : (ndu[r][j - 1] / denom);

            ndu[r][j] = saved + right[r + 1] * temp;
            saved     = left[j - r] * temp;
        }
        ndu[j][j] = saved;
    }

    for (int j = 0; j <= p; ++j) ders[0][j] = ndu[j][p];

    vector<vector<double>> a(2, vector<double>(p + 1, 0.0));

    for (int r = 0; r <= p; ++r) {
        int s1 = 0, s2 = 1;
        a[0][0] = 1.0;

        for (int k = 1; k <= nDer; ++k) {
            double d = 0.0;
            int rk = r - k;
            int pk = p - k;

            if (r >= k) {
                double denom = ndu[pk + 1][rk];
                a[s2][0] = (denom == 0.0) ? 0.0 : (a[s1][0] / denom);
                d = a[s2][0] * ndu[rk][pk];
            } else {
                a[s2][0] = 0.0;
            }

            int j1 = (rk >= -1) ? 1 : -rk;
            int j2 = (r - 1 <= pk) ? (k - 1) : (p - r);

            for (int j = j1; j <= j2; ++j) {
                double denom = ndu[pk + 1][rk + j];
                a[s2][j] = (denom == 0.0) ? 0.0 : ((a[s1][j] - a[s1][j - 1]) / denom);
                d += a[s2][j] * ndu[rk + j][pk];
            }

            if (r <= pk) {
                double denom = ndu[pk + 1][r];
                a[s2][k] = (denom == 0.0) ? 0.0 : (-a[s1][k - 1] / denom);
                d += a[s2][k] * ndu[r][pk];
            } else {
                a[s2][k] = 0.0;
            }

            ders[k][r] = d;
            std::swap(s1, s2);
        }
    }


    double r = (double)p;
    for (int k = 1; k <= nDer; ++k) {
        for (int j = 0; j <= p; ++j) ders[k][j] *= r;
        r *= (double)(p - k);
    }

    return ders;
}

static inline vector<double> buildClampedKnots(const vector<double>& t, int p) {
    if (t.size() < 2) throw std::invalid_argument("t must have at least 2 knots.");
    for (size_t i = 1; i < t.size(); ++i) {
        if (!(t[i] > t[i - 1])) throw std::invalid_argument("t must be strictly increasing.");
    }

    vector<double> U;
    U.reserve(t.size() + 2 * p);
    for (int i = 0; i <= p; ++i) U.push_back(t.front());
    for (size_t i = 1; i + 1 < t.size(); ++i) U.push_back(t[i]);
    for (int i = 0; i <= p; ++i) U.push_back(t.back());
    return U;
}

static inline double adjustEndpoint(double u, double l, double r) {
    if (u <= l) return std::nextafter(l, std::numeric_limits<double>::infinity());
    if (u >= r) return std::nextafter(r, -std::numeric_limits<double>::infinity());
    return u;
}



static inline double test_f(int func_id, double x) {
    if (func_id == 0) {
        if (x <= -1.0 || x >= 1.0) return 0.0;
        return std::exp(1.0 / (x * x - 1.0));
    }
    if (func_id == 1) {
        return std::sin(2.0 * x) + 0.6 * std::sin(4.0 * x) - 0.2 * std::sin(6.0 * x) + 0.1 * std::sin(8.0 * x);
    }
    // func_id == 2
    return 1.0 / (1.0 + 25.0 * x * x);
}

static inline double test_f_deriv(int func_id, double x, int d) {
    if (d == 0) return test_f(func_id, x);

    if (func_id == 0) {
        if (x <= -1.0 || x >= 1.0) return 0.0;
        if (d > 3) throw std::invalid_argument("func_id=0 derivatives implemented up to order 3.");

        double h = x * x - 1.0;
        double g = 1.0 / h;
        double f = std::exp(g);

        double gp  = -2.0 * x / (h * h);
        if (d == 1) return f * gp;

        double gpp = -2.0 / (h * h) + 8.0 * x * x / (h * h * h);
        if (d == 2) return f * (gpp + gp * gp);

        // d == 3
        double gppp = 24.0 * x / (h * h * h) - 48.0 * x * x * x / (h * h * h * h);
        return f * (gppp + 3.0 * gp * gpp + gp * gp * gp);
    }

    if (func_id == 1) {
        auto term = [&](double a, double w) {
            double wd = 1.0;
            for (int i = 0; i < d; ++i) wd *= w;
            return a * wd * std::sin(w * x + d * M_PI / 2.0);
        };
        return term(1.0, 2.0) + term(0.6, 4.0) + term(-0.2, 6.0) + term(0.1, 8.0);
    }

    
    if (d > 3) throw std::invalid_argument("func_id=2 derivatives implemented up to order 3.");

    double g = 1.0 + 25.0 * x * x;
    if (d == 1) return -50.0 * x / (g * g);
    if (d == 2) return -50.0 / (g * g) + 5000.0 * x * x / (g * g * g);
    return 15000.0 * x / (g * g * g) - 750000.0 * x * x * x / (g * g * g * g);
}



struct BSplineSpline {
    int p = 0;                 // degree
    vector<double> U;          // clamped knot vector
    Eigen::VectorXd c;         
    double l = 0.0, r = 0.0;   // domain ends

    double operator()(double x) const {
        if (c.size() == 0) return 0.0;

        if (x <= l) x = l;
        if (x >= r) x = r;
        double u = adjustEndpoint(x, l, r);

        int numBasis = (int)c.size();
        int n = numBasis - 1;

        int span = findSpan(n, p, u, U);
        vector<double> N = basisFuns(span, u, p, U);

        double val = 0.0;
        for (int j = 0; j <= p; ++j) {
            int col = span - p + j;
            if (0 <= col && col < numBasis) val += c[col] * N[j];
        }
        return val;
    }
};


auto getBSpline(
    int order,
    int func_id,
    const vector<double> &t,
    const string &bd_type)
{
    if (order < 1) throw std::invalid_argument("order must be >= 1");
    if (func_id < 0 || func_id > 2) throw std::invalid_argument("func_id must be 0/1/2");
    if (bd_type != "periodic" && bd_type != "derivatives")
        throw std::invalid_argument("bd_type must be \"periodic\" or \"derivatives\"");

    const int p = order;                
    const int nIntervals = (int)t.size() - 1;
    const int numBasis = nIntervals + p; // dim = n + k
    const double l = t.front(), r = t.back();

    vector<double> U = buildClampedKnots(t, p); // length = t.size() + 2p

    // Build constraints (square system)
    vector<Eigen::Triplet<double>> trips;
    trips.reserve((size_t)numBasis * (size_t)(p + 1) * 2);

    Eigen::VectorXd b(numBasis);
    b.setZero();

    auto add_value_row = [&](int row, double x, double rhs) {
        double u = adjustEndpoint(x, l, r);
        int n = numBasis - 1;
        int span = findSpan(n, p, u, U);
        vector<double> N = basisFuns(span, u, p, U);
        for (int j = 0; j <= p; ++j) {
            int col = span - p + j;
            if (0 <= col && col < numBasis) {
                double v = N[j];
                if (v != 0.0) trips.emplace_back(row, col, v);
            }
        }
        b[row] = rhs;
    };

    auto add_deriv_row = [&](int row, double x, int d, double rhs) {
        double u = adjustEndpoint(x, l, r);
        int n = numBasis - 1;
        int span = findSpan(n, p, u, U);
        auto ders = dersBasisFuns(span, u, p, d, U);
        for (int j = 0; j <= p; ++j) {
            int col = span - p + j;
            if (0 <= col && col < numBasis) {
                double v = ders[d][j];
                if (v != 0.0) trips.emplace_back(row, col, v);
            }
        }
        b[row] = rhs;
    };

    auto add_periodic_diff_row = [&](int row, int d) {
        // p^{(d)}(l) - p^{(d)}(r) = 0
        double ul = adjustEndpoint(l, l, r);
        double ur = adjustEndpoint(r, l, r);

        int n = numBasis - 1;

        int spanL = findSpan(n, p, ul, U);
        auto dersL = dersBasisFuns(spanL, ul, p, d, U);
        for (int j = 0; j <= p; ++j) {
            int col = spanL - p + j;
            if (0 <= col && col < numBasis) {
                double v = dersL[d][j];
                if (v != 0.0) trips.emplace_back(row, col, v);
            }
        }

        int spanR = findSpan(n, p, ur, U);
        auto dersR = dersBasisFuns(spanR, ur, p, d, U);
        for (int j = 0; j <= p; ++j) {
            int col = spanR - p + j;
            if (0 <= col && col < numBasis) {
                double v = dersR[d][j];
                if (v != 0.0) trips.emplace_back(row, col, -v);
            }
        }

        b[row] = 0.0;
    };

    int row = 0;

    // 1) Interpolation conditions
    if (p % 2 == 1) {
        // odd k: p(t_i)=f(t_i), i=0..n
        for (int i = 0; i <= nIntervals; ++i) {
            add_value_row(row++, t[i], test_f(func_id, t[i]));
        }
    } else {
        // even k: endpoints + midpoints
        add_value_row(row++, t.front(), test_f(func_id, t.front()));
        add_value_row(row++, t.back(),  test_f(func_id, t.back()));
        for (int i = 0; i < nIntervals; ++i) {
            double m = 0.5 * (t[i] + t[i + 1]);
            add_value_row(row++, m, test_f(func_id, m));
        }
    }

    // 2) Boundary conditions
    if (bd_type == "periodic") {
        int maxd = (p % 2 == 1) ? (p - 1) : (p - 2);
        for (int d = 1; d <= maxd; ++d) {
            add_periodic_diff_row(row++, d);
        }
    } else { // "derivatives"
        int m = (p % 2 == 1) ? ((p - 1) / 2) : ((p - 2) / 2);
        for (int d = 1; d <= m; ++d) {
            add_deriv_row(row++, t.front(), d, test_f_deriv(func_id, t.front(), d));
            add_deriv_row(row++, t.back(),  d, test_f_deriv(func_id, t.back(),  d));
        }
    }

    if (row != numBasis) {
        throw std::runtime_error("Constraint count mismatch: built " + std::to_string(row) +
                                 " rows, expected " + std::to_string(numBasis));
    }

    // Solve A c = b with sparse LU
    Eigen::SparseMatrix<double> A(numBasis, numBasis);
    A.setFromTriplets(trips.begin(), trips.end());
    A.makeCompressed();

    Eigen::SparseLU<Eigen::SparseMatrix<double>> solver;
    solver.analyzePattern(A);
    solver.factorize(A);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("Eigen SparseLU factorization failed.");
    }

    Eigen::VectorXd coef = solver.solve(b);
    if (solver.info() != Eigen::Success) {
        throw std::runtime_error("Eigen SparseLU solve failed.");
    }

    BSplineSpline sp;
    sp.p = p;
    sp.U = std::move(U);
    sp.c = std::move(coef);
    sp.l = l;
    sp.r = r;
    return sp;
}

// 请确保下面的代码能够在您本地编译通过
void compileTest() {
    vector<double> t = {-1, -0.5, 0, 0.5, 1};
    auto BSpline2 = getBSpline(2, 0, t, "derivatives");
    std::cout << BSpline2(0.2) << " " << BSpline2(0.8) << std::endl;
    auto BSpline3 = getBSpline(3, 0, t, "periodic");
    std::cout << BSpline3(0.2) << " " << BSpline3(0.8) << std::endl;
}

int main() {
    compileTest();
    return 0;
}