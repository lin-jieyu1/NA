
/* 具体来说，你需要完成 class NewtonSolver 里面的函数 solve，该函数传入一个迭代初值 x0，你需要从这个初值出发，利用 Newton 迭代法计算出 
 的零点，并将零点 
 返回。

你可以使用 F(x) 来获取函数在 
 处的取值，调用次数不得超过 5
你可以使用 F.d(x) 来获取导函数的取值，调用次数不得超过 5
你的最终答案与精确解相差不得超过 1e-9
你可以自行添加函数与变量，但请勿修改原有代码 */


#include<iostream>
#include<cmath>
using namespace std;

class Function {
public:
    virtual double operator () (double x) = 0;
    virtual double d(double x) = 0;
};

class NewtonSolver {
protected:
    Function &F;
public:
    NewtonSolver(Function & F) : F(F) {}
    double solve(double x0) {
        double x=x0;
        double f_x=F(x);
        if(abs(f_x)<1e-12) return x;
        int max_iter=4;
        double d;
        double f_d;
        for(int i=0;i<max_iter;i++){
            f_d=F.d(x);
            if(abs(f_d)<1e-12) {cout<<"Derivative is too small!"<<endl; return NAN;}
            d=abs(f_x/f_d);
            x=x-f_x/f_d;
            f_x=F(x);
            if(d<0.99*(1e-9)) return x;
            if(abs(f_x)<1e-12) return x;
        }
        f_d=F.d(x);
        d=abs(f_x/f_d);
        x=x-f_x/f_d;
        if(d<0.99*(1e-9)) return x;
        else {cout<<"Cannot find the root from the given initial guess!"<<endl;
        return NAN;}
    }
};

class Func1 : public Function {
public:
    double operator () (double x) {
        return x - tan(x);
    }
    double d(double x) {
        return 1 - 1 / pow(cos(x), 2);
    }
};

int main() {
    Func1 func;
    NewtonSolver solver(func);
    double x = solver.solve(4.5);
    cout << x << endl;
    return 0;
}