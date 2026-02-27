#include <bits/stdc++.h>
#include <iostream>
#include <cmath>
#include <fstream>

using namespace std;

#define gamma 1.4
#define u1 0.0
#define rho1 1.0
#define p1 1.0
#define u2 0.0
#define rho2 0.125
#define p2 0.1
#define t 0.14

double c1 = sqrt(gamma * p1 / rho1);
double c2 = sqrt(gamma * p2 / rho2);
double u_star = 0;
double p_star = (p1+p2)/2;
double rho3 = 0, rho4 = 0;
double z1_head = 0, z1_tail = 0;
double z2_head = 0, z2_tail = 0;

// 定义f(p*,pi,rhoi)
double func_f(double p, double pi, double rhoi) {
    double ci = sqrt(gamma * pi / rhoi);
    if (p > pi) {
        return (p - pi) / (rhoi * ci * sqrt(((gamma + 1) * p) / (2 * gamma * pi) + (gamma - 1) / (2 * gamma)));
    } else {
        return 2 * ci / (gamma - 1) * (pow(p / pi, (gamma - 1) / (2 * gamma)) - 1);
    }
}

// 定义f'(p*,pi,rhoi)
double func_ff(double p, double pi, double rhoi){
    double ci = sqrt(gamma * pi / rhoi);
    if (p > pi) {
        return func_f(p, pi, rhoi) / (p - pi) + func_f(p , pi, rhoi) / 2 / pi / (p / pi + (gamma - 1)/(gamma + 1));  
    } else {
        return sqrt(gamma / pi / rhoi) * pow(pi / p, (gamma + 1) / 2 / gamma);
    }
}

// 定义F(p*)
double func_F(double p){
    return func_f(p, p1, rho1) + func_f(p, p2, rho2);
}

// 定义F'(p*)
double func_FF(double p){
    return func_ff(p, p1, rho1) + func_ff(p, p2, rho2);
}

// 牛顿迭代法解p*,u*
void Newton(){
    double p_old = -1;
    while(abs(p_star - p_old)>1e-5){
        p_old = p_star;
        p_star = p_old - (func_F(p_old) - (u1 - u2)) / func_FF(p_old);
        cout << p_star << endl;
    }
    u_star = u1 - func_f(p_star, p1, rho1);
}

//3,4区状态求解
void function_wave(){
    if(p_star > p1){
        z1_head = z1_tail = u1 - (p_star - p1) / rho1 / (u1 - u_star);
        rho3 = rho1 * (p_star - p1) / (p_star - p1 - rho1 * pow(u1 - u_star, 2));
    }
    else{
        z1_head = u1 - c1;
        rho3 = rho1 * pow(p_star/p1, 1/gamma);
        double c3 = sqrt(gamma * p_star / rho3);
        z1_tail = u_star - c3;
    }
    if(p_star > p2){
        z2_head = z2_tail = u2 - (p_star - p2) / rho2 / (u2 - u_star);
        rho4 = rho2 * (p_star - p2) / (p_star - p2 - rho2 * pow(u2 - u_star, 2));
    }
    else{
        z2_head = u2 + c2;
        rho4 = rho2 * pow(p_star/p2, 1/gamma);
        double c4 = sqrt(gamma * p_star / rho3);
        z2_tail = u_star + c4;
    }
    if(p_star <= 0){
        z1_tail = u1 - 2 * sqrt(gamma * p1 / rho1) / (gamma - 1);
        z2_tail = u2 - 2 * sqrt(gamma * p2 / rho2) / (gamma - 1);
    }
}


//中心稀疏波声速，dir=1：左行，dir=0：右行
double func_rare_c(double x, int dir){
    if(dir)
        return ((gamma - 1)*(u1 - x / t) + 2 * sqrt(gamma * p1 / rho1)) / (gamma + 1);
    else 
        return ((gamma - 1)*(x / t - u2) + 2 * sqrt(gamma * p2 / rho2)) / (gamma + 1);
} 


void func_output(){
    
    ofstream outputFile("SOD_Results.txt");
    if (!outputFile.is_open()) {
        cerr << "Failed to open file!\n";
        return;
    }
    if(z1_head == z1_tail){
        outputFile << "The left wave is shock, z1 = " << z1_head << endl;
    }
    else{
        outputFile << "The left wave is centered rarefaction wave, z1_head = " << z1_head << "z1_tail = " << z1_tail << endl;
    }
    if(z2_head == z2_tail){
        outputFile << "The right wave is shock, z2 = " << z2_head << endl;
    }
    else{
        outputFile << "The right wave is centered rarefaction wave, z2_head = " << z2_head << "z2_tail = " << z2_tail << endl;
    }
    outputFile << "x " << "u " << "rho " << "p" << endl;
    double interval = u_star * t;
    double x1head = z1_head * t;
    double x1tail = z1_tail * t;
    double x2head = z2_head * t;
    double x2tail = z2_tail * t;
    // 循环x从-1遍历到1，步进0.001
    double x = -1;
    double dx = 1e-5;
    while(x<=x1head){
        outputFile << x << ' ' << u1 << ' ' << rho1 << ' ' << p1 << endl;
        cout << "01x = " << x << endl;
        x+=dx;
    }
    // 此时x若能进入此循环，肯定是稀疏波
    while(x<x1tail){
        double cl = func_rare_c(x,1);
        double ul = cl + x / t;
        double pl = p1 * pow(cl / c1, 2*gamma/(gamma-1));
        double rhol = gamma * pl / cl / cl;
        outputFile << x << ' ' << ul << ' ' << rhol << ' ' << pl << endl;
        cout << "11x = " << x << endl;
        x+=dx;
    }

    while(x <= interval){
        outputFile << x << ' ' << u_star << ' ' << rho3 << ' ' << p_star << endl;
        cout << "12x = " << x << endl;
        x+=dx;
    }

    while(x <= x2tail){
        outputFile << x << ' ' << u_star << ' ' << rho4 << ' ' << p_star << endl;
        cout << "23x = " << x << endl;
        x+=dx;
    }

    // 此时x若能进入此循环，肯定是稀疏波
    while(x < x2head){
        double cr = func_rare_c(x,0);
        double ur = cr + x / t;
        double pr = p2 * pow(cr / c2, 2*gamma/(gamma-1));
        double rhor = gamma * pr / cr / cr;
        outputFile << x << ' ' << ur << ' ' << rhor << ' ' << pr << endl;
        cout << "33x = " << x << endl;
        x+=dx;
    }

    while(x<=1){
        outputFile << x << ' ' << u2 << ' ' << rho2 << ' ' << p2 << endl;
        cout << "34x = " << x << endl;
        x+=dx;
    }
    // 关闭输出文件
    outputFile.close();

    cout << "成功计算并保存结果到SOD_Results.txt 文件中。\n";
}

int main() {
    Newton();
    function_wave();
    func_output();
    return 0;
}