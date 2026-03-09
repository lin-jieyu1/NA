#include <vector>
#include <cmath>
#include<iostream>
using namespace std;


class polynomial{
    private:
       vector<double> a;
       vector<double> x;
    public:
    polynomial(const vector<double> &a,const vector<double> &x):a(a),x(x){}
    double operator ()(double b){
        double res=0;
        for(int i=a.size()-1;i>=0;i--){
            res=res*(b-x[i])+a[i];
              }
        return res;
    }
    
     double diff(double t) const {        // P'(t)
        int n = (int)a.size();
        double y  = a[n-1];              // 当前值
        double dy = 0.0;                  // 当前导数
        for (int i = n-2; i >= 0; --i) {
            dy = dy * (t - x[i]) + y;     // y'new = y'*(t-x_i) + y
            y  = y  * (t - x[i]) + a[i];  // ynew  = y*(t-x_i)  + a[i]
        }
        return dy;
    }

};


auto hermiteInterp(const vector<double> &x,
                   const vector<double> &y,
                   const vector<double> &z)
{
    int n=x.size();
    vector<double> a(2*n);
    vector<double> X(2*n);
    for(int i=0;i<n;i++){
        a[i*2]=y[i];
        a[i*2+1]=y[i];
        X[i*2]=x[i];
        X[i*2+1]=x[i];
    }
    for (int j=1;j<2*n;j++){
        vector<double> temp(2*n-j);
        for(int i=0;i<n*2-j;i++){
            if((X[i+j]==X[i])&&j==1) temp[i]=z[i/2];
            else temp[i]=(a[i+j]-a[i+j-1])/(X[i+j]-X[i]);
        }
        for(int i=0;i<2*n-j;i++){
            a[i+j]=temp[i];
        }
    }
    return polynomial(a, X);

    // 请完成你的代码，可以自行添加函数、class、变量
    // 你的返回类型应为一个 class，支持小括号运算、diff 运算
}


// 下面是评测系统使用的测试函数
class Func{
public:
    double operator () (const double &x) const{
        double tt = (x == 0) ? 0 : pow(x, 1.1) * log(x);
        return sin(M_PI * x) + sin(M_PI * 4 * (x - 0.2)) + tt;
    }
    double diff (const double &x) const{
        double tt = (x == 0) ? 0 : 1.1 * pow(x,0.1) * log(x);
        return M_PI * cos(M_PI * x) + 4 * M_PI * cos(M_PI * 4 * (x - 0.2)) + (tt + pow(x,0.1));
    }
} f;


int main(){
    int n=10;

    vector<double> x(n+1);
    vector<double> y(n+1);
    vector<double> z(n+1);
    Func f;
    for(int i=0;i<=n;i++){
        x[i]=1.0*i/n;
        y[i]=f(x[i]);
        z[i]=f.diff(x[i]);
    }
    auto p = hermiteInterp(x,y,z);
    double x0 = 1.5;
    cout<<p(x0)<<endl;
    cout<<p.diff(x0)<<endl;
    return 0;
}

/*
auto p = hermiteInterp(x, y, z);
// 你需要确保评测系统可以用这种方式使用你的返回对象：通过小括号运算，获取你的插值多项式在 x0 处的取值。
double f0 = p(x0);
// 通过 diff 函数，获取你的插值多项式在 x0 处的导数值。
double df0 = p.diff(x0);
*/