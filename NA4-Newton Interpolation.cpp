#include <vector>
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

};
    // Newton form coefficients

auto newtonInterp(const vector<double> &x,
                  const vector<double> &y)
{
    vector<double> a = y; 
    int n=x.size();
    for (int j=1;j<n;j++){
        vector<double> temp(n-j);
        for(int i=0;i<n-j;i++){
            temp[i]=(a[i+j]-a[i+j-1])/(x[i+j]-x[i]);
        }
        for(int i=0;i<n-j;i++){
            a[i+j]=temp[i];
        }
    }
    return(polynomial(a, x));
};

class Func1{
    public:
      double operator()(double x){
        return 1/(x*x+1);
      }
};

int main(){
    int n=10;

    vector<double> x(n+1);
    vector<double> y(n+1);
    Func1 f;
    for(int i=0;i<=n;i++){
        x[i]=-5+10*i/n;
        y[i]=f(x[i]);
    }
    auto p = newtonInterp(x, y);
    double x0 = 1.5;
    cout<<p(x0)<<endl;
    return 0;
}

/*
auto p = newtonInterp(x, y);
// 你需要确保评测系统可以用这种方式使用你的返回对象：通过小括号运算，获取你的插值多项式在 x0 处的取值。
double f0 = p(x0);
*/