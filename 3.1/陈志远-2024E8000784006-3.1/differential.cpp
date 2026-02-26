#include <bits/stdc++.h>
#include <iostream>
#include <cmath>
#include <fstream>

using namespace std;

#define T 20.0
#define N 20
#define dt 0.01

#define pi 3.14159265358979323846
const double dx = 2 * pi / N;

double t = dt;
double u[N+10];
double u_1[N+10];
double u_2[N+10];
double err[N+10];

const double para[10] = {0,1.0/30.0/dx,-1.0/4.0/dx,1.0/dx,-1.0/3.0/dx,-1.0/2.0/dx,1/20.0/dx};
int idx[10];

void ini() {
    for (int i = 1; i <= N; i++)
        u[i] = u_1[i] = u_2[i] = sin(double(i) / double(N) * 2 * pi);
}

double L(double *u_arr, int i) {
    idx[1] = i - 3 < 1 ? N - 1 + i - 3 : i - 3;
    idx[2] = i - 2 < 1 ? N - 1 + i - 2 : i - 2;
    idx[3] = i - 1 < 1 ? N - 1 + i - 1 : i - 1;
    idx[4] = i;
    idx[5] = i + 1 > N ? i + 1 - N + 1 : i + 1;
    idx[6] = i + 2 > N ? i + 2 - N + 2 : i + 2;
    double re = 0;
    for(int i = 1; i<=6; i++)
        re += para[i]*u_arr[idx[i]];
    return re;
}

void RK(){
    while(t<=T){
        cout << "t = " << t << endl;
        for(int i = 1; i <= N; i++)
            u_1[i] = u[i] + dt * L(u, i);
        for(int i = 1; i <= N; i++)
            u_2[i] = (3.0/4.0)*u[i] + (u_1[i] + dt * L(u_1,i))/4.0;
        for(int i = 1; i <= N; i++)
            u[i] = (1.0/3.0)*u[i] + (2.0/3.0)*(u_2[i] + dt * L(u_2,i));
        t+=dt;
    }
}

double L2(){
    double Err = 0.0;
    for(int i = 1; i <= N; i++){
        err[i] = pow(u[i] - sin(double(i) / double(N) * 2 * pi - T), 2);
        Err += err[i];
    }
    return sqrt(Err*dx);
}

void output(){
    std::string filename = "differential_Results_" + std::to_string(T) + "_new_cfl.txt";
    std::ofstream outputFile(filename);
    if (!outputFile.is_open()) {
        cerr << "Failed to open file!\n";
        return;
    }
    outputFile << "x " << "u(x," << T << ") " << "sin(x-" << T << ") " << "err"<<endl;
    for(int i = 1; i <= N; i++)
        outputFile << i*dx << ' ' << u[i] << ' ' << sin(double(i) / double(N) * 2 * pi - T) << ' ' << err[i] <<endl;
    outputFile.close();
    cout << "成功计算并保存结果到differential_Results.txt 文件中。\n";
}

int main()
{
    ini();
    RK();
    double Err = L2();
    cout << "L2范数为：" << Err << endl;
    output();
    return 0;
}