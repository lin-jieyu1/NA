#include<iostream>
#include<cmath>
using namespace std;

class Function {
public:
    virtual double operator () (double x) = 0;
};

class BisectionSolver {
protected:
    Function &F;
public:
    BisectionSolver(Function & F) : F(F) {}
    double solve(double l, double r) {
        // 在这里实现你的二分法，将答案返回
        double h=r-l;
        double f_l=F(l),f_r=F(r);

        if (abs(f_l)<1e-12) return l;
        if (abs(f_r)<1e-12) return r;
        if (f_l * f_r > 0) {cout<<"F(l) and F(r) should have different signs!"<<endl; return NAN;}
        int max_iter=37;
        double mid=(l+r)/2;
        for(int i=0;i<max_iter;i++){
            double f_mid=F(mid);
            if(abs(f_mid)<1e-12) {
                cout<<i<<" "; 
                return mid;
            }
            h=h/2;
            if(h<1e-9) return mid;
            if(f_mid*f_l<0) {
                r=mid; 
                f_r=f_mid;
            }
            else {
                l=mid;
                 f_l=f_mid;
            }
            mid=(l+r)/2;
        }
        if(abs(F(mid))<1e-12) return mid;
        else {cout<<"Cannot find the root in the given interval!"<<endl; return NAN;}
        
    }
};

class Func1 : public Function {
public:
    double operator () (double x) {
        return x*x-4*x+3;
    }
};

int main() {
    Func1 func;
    BisectionSolver solver(func);
    double x = solver.solve(2, 100);
    cout << x << endl;
    return 0;
}