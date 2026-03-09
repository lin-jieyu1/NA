#include<iostream>
#include<vector>
#include<stdexcept>
#include <vector>
using namespace std;


   
class SplineBasis {
private:
    int k;   // 样条阶数
    int i;   // 基函数下标
    vector<double> t;   // 插值节点
public:
    SplineBasis(int k, int i, const vector<double> &t) : k(k), i(i), t(t) {}

    double operator()(double x) const {
        if (k == 0) {
            int t_size=t.size();
            if (x == t.back() && i + 1 == t_size - 1) return 1.0;
            return (x >= t[i] && x < t[i+1]) ? 1.0 : 0.0;
        }
        if (k > 0) {
            double denom1=t[i+k]-t[i];
            double denom2=t[i+k+1]-t[i+1];
            return (denom1==0?0:((x - t[i]) / denom1) * SplineBasis(k - 1, i, t)(x)) +
                   (denom2==0?0:((t[i + k+1] - x) / denom2) * SplineBasis(k - 1, i+1, t)(x));

        }
        throw invalid_argument("Invalid spline order");
    }

            double diff(int order, double x) const {
                if (order < 0) {
                    throw invalid_argument("Invalid derivative order");
                }
                if (order > k) {
                    return 0.0;
                } 
                if(k==0){
                    return 0.0;
                }
                if (order == 0) {
                    return (*this)(x);
                }else{
                    double denom1=t[i+k]-t[i];
                    double denom2=t[i+k+1]-t[i+1];
                    double term1=(denom1==0?0:k/ denom1 * SplineBasis(k - 1, i, t).diff(order - 1, x));
                    double term2=(denom2==0?0:k/ denom2 * SplineBasis(k - 1, i+1, t).diff(order - 1, x));
                    return term1 - term2;
                }
            
            }
 };
auto getBSplineBasis(
    int k,   // 样条阶数
    int i,   // 基函数下标
    const vector<double> &t)   // 插值节点
{
    return SplineBasis(k, i, t);
};



// 下面是编译测试，给您用作接口参考，您需要确保下面的代码在您的本地环境中能够编译通过。若本地编译通过，但提交显示编译错误，请钉钉联系助教。
void compileTest() {
    vector<double> t = {0, 1, 2, 3, 4, 5, 6}; 
    auto B3 = getBSplineBasis(3, 2, t);
    cout << B3(1.5) << " " << B3.diff(1, 1.5) << endl;
    auto B4 = getBSplineBasis(4, 2, t);
    cout << B4(1.5) << " " << B4.diff(3, 2.5) << endl;
}
int main() {
    compileTest();
    return 0;
}