#include <vector>
#include <iostream>
#include <cmath>
#include <stdexcept>
using namespace std;

struct PolyMSP {
    int p;
    std::vector<double> coeff; // Legendre 系数 c_0..c_p
    double res;

    PolyMSP(int p_, std::vector<double> c,
            const std::vector<double>& xs,
            const std::vector<double>& ys)
        : p(p_), coeff(std::move(c)), res(0.0) {
        if (xs.size() != ys.size()) throw std::invalid_argument("x and y size mismatch");
        for (size_t i = 0; i < xs.size(); ++i) {
            double diff = ys[i] - (*this)(xs[i]);
            res += diff * diff;
        }
    }

    double operator()(double x) const {
        if (coeff.empty()) return 0.0;

        // f(x)= sum_{k=0}^p c_k P_k(x)，用 Legendre 递推算 P_k
        double Pkm1 = 1.0;                 // P0
        double s = coeff[0] * Pkm1;
        if (p == 0) return s;

        double Pk = x;                     // P1
        if ((int)coeff.size() > 1) s += coeff[1] * Pk;

        for (int k = 1; k < p; ++k) {
            double Pkp1 = ((2.0 * k + 1.0) * x * Pk - (double)k * Pkm1) / (double)(k + 1);
            if (k + 1 < (int)coeff.size()) s += coeff[k + 1] * Pkp1;
            Pkm1 = Pk;
            Pk = Pkp1;
        }
        return s;
    }

    double getRes() const { return res; }
};

static inline double dot(const std::vector<double>& a, const std::vector<double>& b) {
    double s = 0.0;
    for (size_t i = 0; i < a.size(); ++i) s += a[i] * b[i];
    return s;
}

static inline double norm2(const std::vector<double>& a) {
    return std::sqrt(dot(a, a));
}

auto getPolyMSP(int p,
                const std::vector<double> &x,
                const std::vector<double> &y) {
    if (p < 0) throw std::invalid_argument("p must be non-negative");
    if (x.size() != y.size()) throw std::invalid_argument("x and y size mismatch");

    const int n = (int)x.size();
    const int m = p + 1;

    // A_{i,k} = P_k(x_i)（Legendre 基），按“列”存
    std::vector<std::vector<double>> Acols(m, std::vector<double>(n, 0.0));
    for (int i = 0; i < n; ++i) {
        double P0 = 1.0;
        Acols[0][i] = P0;

        if (p >= 1) {
            double P1 = x[i];
            Acols[1][i] = P1;

            double Pkm1 = P0, Pk = P1;
            for (int k = 1; k < p; ++k) {
                double Pkp1 = ((2.0 * k + 1.0) * x[i] * Pk - (double)k * Pkm1) / (double)(k + 1);
                Acols[k + 1][i] = Pkp1;
                Pkm1 = Pk;
                Pk = Pkp1;
            }
        }
    }

    // QR：Modified Gram-Schmidt on columns
    std::vector<std::vector<double>> Qcols(m, std::vector<double>(n, 0.0));
    std::vector<std::vector<double>> R(m, std::vector<double>(m, 0.0));
    const double tol = 1e-12;

    for (int j = 0; j < m; ++j) {
        std::vector<double> v = Acols[j];
        for (int i = 0; i < j; ++i) {
            double rij = dot(Qcols[i], v);
            R[i][j] = rij;
            for (int t = 0; t < n; ++t) v[t] -= rij * Qcols[i][t];
        }
        double rjj = norm2(v);
        R[j][j] = rjj;
        if (rjj < tol) continue; 

        for (int t = 0; t < n; ++t) Qcols[j][t] = v[t] / rjj;
    }

    // b = Q^T y
    std::vector<double> b(m, 0.0);
    for (int j = 0; j < m; ++j) b[j] = dot(Qcols[j], y);

    
    std::vector<double> c(m, 0.0);
    for (int i = m - 1; i >= 0; --i) {
        if (std::abs(R[i][i]) < tol) { c[i] = 0.0; continue; }
        double s = b[i];
        for (int j = i + 1; j < m; ++j) s -= R[i][j] * c[j];
        c[i] = s / R[i][i];
    }

    return PolyMSP(p, std::move(c), x, y);
}

// 请确保下面的编译测试能够在本地编译通过
void compileTest() {
    vector<double> x = {-0.2, -0.5, 0, 0.5, 0.2};
    auto f = getPolyMSP(1, x, x);
    cout << f(0.1) << " " << f.getRes() << endl;
}
int main() {
    compileTest();
    return 0;
}