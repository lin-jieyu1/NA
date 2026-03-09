#include <vector>
#include <array>
#include <cmath>
#include <iostream>
using namespace std;

struct CubicSpline1D {
    vector<double> t;
   
    vector<double> a, b, c, d;

    CubicSpline1D() = default;
    CubicSpline1D(const vector<double>& tk, const vector<double>& y) {
        build(tk, y);
    }

    void build(const vector<double>& tk, const vector<double>& y) {
        t = tk;
        int N = (int)t.size();
        if (N < 2 || (int)y.size() != N) {
            a.clear(); b.clear(); c.clear(); d.clear();
            return;
        }
        int n = N - 1;
        vector<double> h(n);
        for (int i = 0; i < n; ++i) h[i] = t[i + 1] - t[i];

        vector<double> m(N, 0.0);

        if (N > 2) {
            int M = N - 2;           
            vector<double> lower(M), diag(M), upper(M), rhs(M);

            for (int i = 0; i < M; ++i) {
                double h_im1 = h[i];
                double h_i   = h[i + 1];
                lower[i] = h_im1;
                diag[i]  = 2.0 * (h_im1 + h_i);
                upper[i] = h_i;
                rhs[i]   = 6.0 * ((y[i + 2] - y[i + 1]) / h_i
                                - (y[i + 1] - y[i])     / h_im1);
            }


            for (int i = 1; i < M; ++i) {
                double w = lower[i] / diag[i - 1];
                diag[i] -= w * upper[i - 1];
                rhs[i]  -= w * rhs[i - 1];
            }
            m[N - 2] = rhs[M - 1] / diag[M - 1];
            for (int i = M - 2; i >= 0; --i) {
                m[i + 1] = (rhs[i] - upper[i] * m[i + 2]) / diag[i];
            }

        }

        a.resize(n);
        b.resize(n);
        c.resize(n);
        d.resize(n);
        for (int i = 0; i < n; ++i) {
            double hi = h[i];
            a[i] = y[i];
            b[i] = (y[i + 1] - y[i]) / hi - hi * (2.0 * m[i] + m[i + 1]) / 6.0;
            c[i] = m[i] / 2.0;
            d[i] = (m[i + 1] - m[i]) / (6.0 * hi);
        }
    }

    double operator()(double x) const {
        int N = (int)t.size();
        if (N == 0) return 0.0;
        if (N == 1) return a.empty() ? 0.0 : a[0];

        int n = N - 1;
        int i;
        if (x <= t[0]) i = 0;
        else if (x >= t[n]) i = n - 1;
        else {
            int low = 0, high = n;
            while (high - low > 1) {
                int mid = (low + high) / 2;
                if (x < t[mid]) high = mid;
                else           low  = mid;
            }
            i = low;
        }
        double s = x - t[i];
        return ((d[i] * s + c[i]) * s + b[i]) * s + a[i];
    }
};

static inline void curveXY(int func_id, double t, double &x, double &y) {
    const double sqrt3 = std::sqrt(3.0);
    if (func_id == 0) {
        // 圆：x=cos t, y=sin t
        x = std::cos(t);
        y = std::sin(t);
    } else {
        x = sqrt3 * std::cos(t);
        y = (2.0 / 3.0) * (sqrt3 * std::sin(t)
                        + std::sqrt(sqrt3 * std::fabs(std::cos(t))));
    }
}

struct CurveSpline {
    CubicSpline1D sx, sy;
    vector<double> knots;   

    CurveSpline() = default;

    CurveSpline(int func_id, double l, double r, int n, bool uniLen) {
        build(func_id, l, r, n, uniLen);
    }

    void build(int func_id, double l, double r, int n, bool uniLen) {
        if (n <= 0) return;
        knots.resize(n + 1);

        if (!uniLen) {
            // 参数等分：ti = l + i/n (r-l)
            for (int i = 0; i <= n; ++i)
                knots[i] = l + (r - l) * double(i) / double(n);
        } else {
           
            const int M = 4000;               
            vector<double> ts(M + 1);
            vector<double> xs(M + 1), ys(M + 1);
            vector<double> cum(M + 1);

            for (int j = 0; j <= M; ++j) {
                double tt = l + (r - l) * double(j) / double(M);
                ts[j] = tt;
                curveXY(func_id, tt, xs[j], ys[j]);
                if (j == 0) cum[j] = 0.0;
                else {
                    double dx = xs[j] - xs[j - 1];
                    double dy = ys[j] - ys[j - 1];
                    cum[j] = cum[j - 1] + std::hypot(dx, dy);
                }
            }
            double totalLen = cum[M];

            knots[0] = l;
            knots[n] = r;
            int j = 1;  

            for (int i = 1; i < n; ++i) {
                double target = totalLen * double(i) / double(n);
                while (j <= M && cum[j] < target) ++j;
                if (j > M) {
                    knots[i] = r;
                } else {
                    double s1 = cum[j - 1], s2 = cum[j];
                    double t1 = ts[j - 1],  t2 = ts[j];
                    double alpha = (s2 == s1) ? 0.0 : (target - s1) / (s2 - s1);
                    knots[i] = t1 + alpha * (t2 - t1);
                }
            }
        }


        vector<double> vx(n + 1), vy(n + 1);
        for (int i = 0; i <= n; ++i)
            curveXY(func_id, knots[i], vx[i], vy[i]);

        sx.build(knots, vx);
        sy.build(knots, vy);
    }

    std::array<double, 2> operator()(double tval) const {
        return { sx(tval), sy(tval) };
    }

    const vector<double>& getKnots() const {
        return knots;
    }
};


auto fitCurve(int func_id, double l, double r, int n, bool uniLen) {
    return CurveSpline(func_id, l, r, n, uniLen);
}


void compileTest(int func_id, int n, bool uniLen) {
    double l = (func_id == 0) ? 0 : -1.5 * M_PI;
    double r = (func_id == 0) ? 2 * M_PI : 0.5 * M_PI;
    auto pp = fitCurve(func_id, l, r, n, uniLen);
    
    // 使用小括号运算获取 (x(t), y(t))，并使用 [0] 和 [1] 来获取两个分量
    auto cordinate = pp(0.2);
    double x = cordinate[0], y = cordinate[1];
    
    // 使用 getKnots() 成员函数来获取插值节点 l = t0 < t1 < ... < tn = r
    auto knots = pp.getKnots();
    for (int i = 0; i < knots.size(); i++)
        cout << knots[i] << " ";
}

int main() {
    compileTest(0, 5, false);  
    cout << endl;
    compileTest(1, 5, true);   
    return 0;
}