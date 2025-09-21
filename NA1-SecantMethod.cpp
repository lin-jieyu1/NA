/* 请完善右边的代码，以实现割线法。

具体来说，你需要完成 class SecantSolver 里面的函数 solve，该函数传入迭代初值 
，你需要利用割线法计算出 
 的零点，并将零点 
 返回。

你可以使用 F(x) 来获取函数在 处的取值，调用次数不得超过 30次
你可以自行添加函数与变量，但请勿修改原有代码
设你的 solve 返回值为 x_ans，精确解为 x_exact，则你的答案被视为正确，当且仅当：
 |F(x_ans)| < 1e-12 或 |x_ans - x_exact| < 1e-9。

提示
 并不代表 
，因此如果你要用 (xk-xk-1) 来判定收敛性，请把 tolerance 适当调小。 */
#include<iostream>
#include<cmath> 
using namespace std;

class Function {
public:
    virtual double operator () (double x) = 0;
};

class SecantSolver {
protected:
    Function &F;
public:
    SecantSolver(Function & F) : F(F) {}
    double solve(double x0, double x1) {
        // 在这里实现你的割线法，将答案返回
        double x_k1=x1;
        double x_k0=x0;
        int max_iter=28;
        double f_x=F(x0),f_x1=F(x1);
        if(abs(f_x)<1e-12) return x0;
        if(abs(f_x1)<1e-12) return x1;
        if(abs(x_k1-x_k0)<0.99*(1e-9)) {return x_k1;}
        double s=0;
        for (int i=0;i<max_iter;i++){
            s=(x_k1-x_k0)/(f_x1-f_x);
            x_k0=x_k1;
            f_x=f_x1;
            x_k1=x_k1-s*f_x1;
            if(abs(x_k1-x_k0)<0.99*(1e-9)) {return x_k1;}
            f_x1=F(x_k1);
            if(abs(f_x1)<1e-12) {return x_k1;}
        }
        return NAN;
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
    SecantSolver solver(func);
    double x = solver.solve(4, 5);
    cout << x << endl;
    return 0;
}