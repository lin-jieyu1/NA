#include <vector>
#include <cmath>
#include<iostream>
using namespace std;

class Func{
public:
    double operator () (const double &x) const{
        return 1.0 / (1.0 + 25.0 * x * x);
    }
} g;


// 生成 n 阶插值所需的 n+1 个第一类切比雪夫节点
vector<double> cheb1_nodes(int n) {
    vector<double> x(n+1);
    for (int k = 0; k <= n; ++k) {
        x[k] = cos(M_PI * (2.0*k + 1) / (2.0*(n+1)));
    }
    return x;
}
// 映射到 [a,b]
vector<double> map_to_interval(const vector<double>& x, double a, double b) {
    vector<double> z = x;
    for (double &t : z) t = (a+b)/2.0 + (b-a)*t/2.0;
    return z;
}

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

auto interpRungeFunction(int n) {
     vector<double> x=map_to_interval(cheb1_nodes(n),-1,1);
     vector<double> y(n+1);
     for(int i=0;i<=n;i++){
        y[i]=g(x[i]);
     }
     return newtonInterp(x,y);
    
}

int main(){
    int n=10;
    auto p=interpRungeFunction(n);
    double x0=0.8;
    cout<<p(x0)<<endl;
    return 0;
}

