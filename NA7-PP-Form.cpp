#include "eigen-5.0.0/Eigen/Dense"
#include <algorithm> 
#include <cmath>
#include <functional> 
#include <iomanip>
#include <iostream>
#include <limits>
#include <random> 
#include <stdexcept>
#include <string>
#include <type_traits>
#include <utility>
#include <vector>

using namespace std;
using namespace Eigen;

#ifndef SPLINE_WRAPPER
#define SPLINE_WRAPPER
#include <memory>

// SplineWrapper 用于将您返回的自定义 class 包装为标准接口，可以接收的返回类型包括：普通类对象、派生类对象、lambda 函数。
class SplineWrapper {
    struct Concept {
        virtual ~Concept() = default;
        virtual double eval(double) const = 0;
    };

    template <class T>
    struct Model final : Concept {
        T impl;
        explicit Model(T x) : impl(std::move(x)) {}
        double eval(double x) const override { return impl(x); }
    };

    std::shared_ptr<const Concept> self;

public:
    SplineWrapper() = default;

    template <class T>
    SplineWrapper(T &&x)
        : self(std::make_shared<Model<std::decay_t<T>>>(std::forward<T>(x))) {}

    double operator()(double x) const { return self->eval(x); }
    explicit operator bool() const { return static_cast<bool>(self); }
};
#endif

SplineWrapper getCubicSpline(
    const vector<double> &t,
    const vector<double> &f,
    const string &bdType,
    const vector<double> &bdVal = {}) {

    class polynomial {
    private:
        vector<double> a;
        vector<double> x;

    public:
        polynomial() = default;
        polynomial(const vector<double> &a, const vector<double> &x) : a(a), x(x) {}

        double operator()(double b) const {
            int n = a.size();
            double res = a[n - 1];
            for (int i = n - 2; i >= 0; i--) {
                res = res * (b - x[i]) + a[i];
            }
            return res;
        }
    };

    class CubicSpline {
    private:
        int n;
        vector<double> t;
        vector<polynomial> P;

    public:
        CubicSpline(const vector<double> &t, const vector<double> &f, const string &bdType, const vector<double> &bdVal) {
            int n = t.size();
            this->n = n;
            this->t = t;
            this->P.resize(n - 1);
            vector<double> m(n, 0.0);
            vector<double> M(n, 0.0);
            vector<double> lamda(n, 0.0);
            vector<double> mu(n, 0.0);
            vector<double> b(n, 0.0);

            for (int i = 1; i < n - 1; i++) {
                double hi = t[i] - t[i - 1];
                double hi1 = t[i + 1] - t[i];
                lamda[i] = hi1 / (hi + hi1);
                mu[i] = hi / (hi + hi1);
            }

            for (int i = 2; i < n - 2; i++) {
                double fi1 = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                double fi = (f[i] - f[i - 1]) / (t[i] - t[i - 1]);
                b[i] = 3 * (mu[i] * fi1 + lamda[i] * fi);
            }
            if (bdType == "Complete") {
                if (bdVal.size() != 2) throw std::invalid_argument("Complete 需要提供两端一阶导");
                m[0] = bdVal[0];
                m[n - 1] = bdVal[1];
                b[1] = 3 * (mu[1] * (f[2] - f[1]) / (t[2] - t[1]) + lamda[1] * (f[1] - f[0]) / (t[1] - t[0])) - lamda[1] * bdVal[0];
                b[n - 2] = 3 * (mu[n - 2] * (f[n - 1] - f[n - 2]) / (t[n - 1] - t[n - 2]) + lamda[n - 2] * (f[n - 2] - f[n - 3]) / (t[n - 2] - t[n - 3])) - mu[n - 2] * bdVal[1];
              
                MatrixXd A = MatrixXd::Zero(n - 2, n - 2);
                for (int i = 1; i <= n - 2; ++i) {
                    int r = i - 1;
                    A(r, r) = 2.0;
                    if (i > 1) A(r, r - 1) = lamda[i];
                    if (i < n - 2) A(r, r + 1) = mu[i];
                }
                VectorXd B(n - 2);
                for (int i = 1; i <= n - 2; ++i)
                    B(i - 1) = b[i];

                VectorXd X = A.colPivHouseholderQr().solve(B);
                for (int i = 1; i <= n - 2; ++i)
                    m[i] = X(i - 1);

                for (int i = 0; i < n - 1; ++i) {
                    double h = t[i + 1] - t[i];
                    double Ki = (f[i + 1] - f[i]) / h;
                    P[i] = polynomial(
                        {f[i],
                         m[i],
                         (Ki - m[i]) / h,
                         (m[i] + m[i + 1] - 2.0 * Ki) / (h * h)},
                        {t[i], t[i], t[i + 1]});
                }
            }

            if (bdType == "Natural") {
                M[0] = 0.0;
                M[n - 1] = 0.0;
                // 构造方程组并解出 M 向量
                MatrixXd A = MatrixXd::Zero(n, n);
                for (int i = 0; i < n; i++) {
                    A(i, i) = 2;
                    if (i == 0) {
                        A(i, i) = 1;
                    } else if (i == n - 1) {
                        A(i, i) = 1;
                    } else {
                        A(i, i + 1) = lamda[i];
                        A(i, i - 1) = mu[i];
                    }
                }
                VectorXd B(n);
                for (int i = 0; i < n; i++) {
                    if (i == 0 || i == n - 1) {
                        B(i) = 0;
                    } else {
                        double fi1 = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                        double fi = (f[i] - f[i - 1]) / (t[i] - t[i - 1]);
                        double fi2 = (fi1 - fi) / (t[i + 1] - t[i - 1]);
                        B(i) = 6.0 * fi2;
                    }
                }
                VectorXd X = A.colPivHouseholderQr().solve(B);
                for (int i = 0; i < n; i++) {
                    M[i] = X(i);
                }
                for (int i = 0; i < n - 1; i++) {
                    double fi;
                    if (i == n - 1) {
                        fi = (f[i] - f[i - 1]) / (t[i] - t[i - 1]);
                    } else {
                        fi = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                    }

                    P[i] = polynomial({f[i], fi - (1.0 / 6.0) * (M[i + 1] + 2.0 * M[i]) * (t[i + 1] - t[i]), M[i] / 2.0, (M[i + 1] - M[i]) / (6.0 * (t[i + 1] - t[i]))}, {t[i], t[i], t[i]});
                }
            }
            if (bdType == "Second-Derivatives") {
                if (bdVal.size() != 2) throw std::invalid_argument("Second-Derivatives 需要提供两端二阶导");
                M[0] = bdVal[0];
                M[n - 1] = bdVal[1];
                // 构造方程组并解出 M 向量
                MatrixXd A = MatrixXd::Zero(n - 2, n - 2);
                for (int i = 1; i < n - 1; i++) {
                    A(i - 1, i - 1) = 2;
                    if (i == 1) {
                        A(i - 1, i) = mu[1];
                        continue;
                    }
                    if (i == n - 2) {
                        A(i - 1, i - 2) = lamda[n - 2];
                        continue;
                    }
                    A(i - 1, i - 2) = lamda[i];
                    A(i - 1, i) = mu[i];
                }
                VectorXd B(n - 2);
                for (int i = 1; i < n - 1; i++) {
                    double fi1 = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                    double fi = (f[i] - f[i - 1]) / (t[i] - t[i - 1]);
                    B(i - 1) = 6 * ((fi1 - fi) / (t[i + 1] - t[i - 1]));
                }
                B(0) -= lamda[1] * bdVal[0];
                B(n - 3) -= mu[n - 2] * bdVal[1];
                VectorXd X = A.colPivHouseholderQr().solve(B);
                for (int i = 1; i < n - 1; i++) {
                    M[i] = X(i - 1);
                }
                for (int i = 0; i < n - 1; i++) {
                    double Ki = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                    P[i] = polynomial({f[i], Ki - (2.0 * M[i] + M[i + 1]) * (t[i + 1] - t[i]) / 6.0, M[i] / 2.0, (M[i + 1] - M[i]) / (6.0 * (t[i + 1] - t[i]))}, {t[i], t[i], t[i]});
                }
            }
            if (bdType == "Periodic") {
                // 构造方程组并解出 M 向量
                MatrixXd A = MatrixXd::Zero(n, n);
                for (int i = 0; i < n; i++) {
                    if (i == 0) {
                        A(i, 0) = 1.0;
                        A(i, n - 1) = -1.0;
                        continue;
                    }
                    if (i == n - 1) {
                        
                        A(i, i - 1) = (t[n - 1] - t[n - 2]) / 6.0;
                        A(i, 0) = (t[1] - t[0] + t[n - 1] - t[n - 2]) / 3.0;
                        A(i, 1) = (t[1] - t[0]) / 6.0;
                        continue;
                    }
                    A(i, i) = 2.0;
                    A(i, i + 1) = mu[i];
                    A(i, i - 1) = lamda[i];
                }
                VectorXd B(n);
                for (int i = 0; i < n; i++) {
                    if (i == 0) {
                        B(i) = 0.0;
                        continue;
                    }
                    if (i == n - 1) {
                       
                        B(i)= (f[1] - f[0]) / (t[1] - t[0]) - (f[n - 1] - f[n - 2]) / (t[n - 1] - t[n - 2]);
                        continue;
                    }
                    double fi1 = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                    double fi = (f[i] - f[i - 1]) / (t[i] - t[i - 1]);
                    B(i) = 6.0 * ((fi1 - fi) / (t[i + 1] - t[i - 1]));
                }
                VectorXd X = A.colPivHouseholderQr().solve(B);
                for (int i = 0; i < n; i++) {
                    M[i] = X(i);
                }
                for (int i = 0; i < n - 1; i++) {
                    double Ki = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                    P[i] = polynomial({f[i], Ki - (2.0 * M[i] + M[i + 1]) * (t[i + 1] - t[i]) / 6.0, M[i] / 2.0, (M[i + 1] - M[i]) / (6.0 * (t[i + 1] - t[i]))}, {t[i], t[i], t[i]});
                }
            }

            if (bdType == "Not-A-Knot") {
                // 构造方程组并解出 M 向量
                MatrixXd A = MatrixXd::Zero(n, n);
                for (int i = 0; i < n; i++) {
                    if (i == 0) {
                        A(i, 0) = (t[2] - t[1]);
                        A(i, 1) = -(t[2] - t[1]) - (t[1] - t[0]);
                        A(i, 2) = (t[1] - t[0]);
                        continue;
                    }
                    if (i == n - 1) {
                        A(i, n - 3) = (t[n - 1] - t[n - 2]);
                        A(i, n - 2) = -(t[n - 1] - t[n - 2]) - (t[n - 2] - t[n - 3]);
                        A(i, n - 1) = (t[n - 2] - t[n - 3]);
                        continue;
                    }
                    A(i, i) = 2;
                    A(i, i + 1) = mu[i];
                    A(i, i - 1) = lamda[i];
                }
                VectorXd B(n);
                for (int i = 0; i < n; i++) {
                    if (i == 0) {
                        B(i) = 0;
                        continue;
                    }
                    if (i == n - 1) {
                        B(i) = 0;
                        continue;
                    }
                    double fi1 = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                    double fi = (f[i] - f[i - 1]) / (t[i] - t[i - 1]);
                    B(i) = 6.0 * ((fi1 - fi) / (t[i + 1] - t[i - 1]));
                }
                VectorXd X = A.colPivHouseholderQr().solve(B);
                for (int i = 0; i < n; i++) {
                    M[i] = X(i);
                }
                for (int i = 0; i < n - 1; i++) {
                    double Ki = (f[i + 1] - f[i]) / (t[i + 1] - t[i]);
                    P[i] = polynomial({f[i], Ki - (2.0 * M[i] + M[i + 1]) * (t[i + 1] - t[i]) / 6.0, M[i] / 2.0, (M[i + 1] - M[i]) / (6.0 * (t[i + 1] - t[i]))}, {t[i], t[i], t[i]});
                }
            }
            if (bdType != "Complete" && bdType != "Natural" && bdType != "Second-Derivatives" && bdType != "Periodic" && bdType != "Not-A-Knot") {
                throw std::invalid_argument("不支持的边界条件类型");
            }
        }

        double operator()(double x) const {
            if (x < t.front() || x > t.back())
                return std::numeric_limits<double>::quiet_NaN();
            if (x == t.back())
                return P.back()(x);

            for (int i = 0; i < n - 1; ++i) {
                if (x >= t[i] && x < t[i + 1]) {
                    return P[i](x);
                }
            }
            return std::numeric_limits<double>::quiet_NaN();
        }
    };

    CubicSpline spline(t, f, bdType, bdVal);
    return spline;

    // 请将您自定义的样条对象（需要支持小括号运算）直接作为此函数的返回值，SplineWrapper 会自动将您的返回对象包装成标准接口
}

int main(){
    // 您可以在此处添加一些简单的测试代码，但评测系统不会使用 main 函数进行测试
    // 11个节点，均匀节点，mollifier 函数，Complete 条件
    vector<double> t(11), f(11);
    for (int i = 0; i < 11; ++i) {
        t[i] = i / 10.0;  // 均匀节点
        f[i] = sin(t[i]); // 示例函数
    }
    SplineWrapper spline = getCubicSpline(t, f, "Complete", {1.0, cos(1.0)});
    cout << "Spline at 0.5: " << spline(0.5) << endl;
    return 0;
}