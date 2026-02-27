#include <bits/stdc++.h>
#include <iostream>
#include <cmath>
#include <fstream>

using namespace std;

#define T 1.8
#define N 2000
#define dt 1e-3
#define epsilon 1e-6

#define gamma 1.4
#define U1 2.629
#define rho1 3.857
#define P1 10.333
#define U2 0.0
#define rho2 1.0
#define A 0.3
#define Omega 5.0
#define P2 1.0

#define C1 0.1
#define C2 0.6
#define C3 0.3
#define P 2.0

double t = dt;
double rho[N+10] = {0};
double u[N+10] = {0};
double p[N+10] = {0};

struct Values{
    double rho;
    double u;
    double p;
    double c;
    double E;
    double u1;
    double u2;
    double u3;
    double f1;
    double f2;
    double f3;
}UF[N+10],UF1[N+10],UF2[N+10],FP[N+10],FM[N+10];

void ini(){
    for(int i = 1; i <= N/10; i++){
        UF[i].rho = rho1;
        UF[i].u = U1;
        UF[i].p = P1;
        UF[i].c = sqrt(gamma * P1 / rho1);
        UF[i].E = P1/(gamma - 1) + rho1 * U1 * U1 / 2;
        UF[i].u1 = rho1;
        UF[i].u2 = rho1 * U1;
        UF[i].u3 = UF[i].E;
        UF[i].f1 = rho1 * U1;
        UF[i].f2 = rho1 * U1 * U1 + P1;
        UF[i].f3 = U1 * (UF[i].E + UF[i].p);
    }
    for(int i = N/10 + 1; i <= N; i++){
        UF[i].rho = rho2+A*sin(Omega*(double(i)/double(N)*10.0-5.0));
        UF[i].u = U2;
        UF[i].p = P2;
        UF[i].c = sqrt(gamma * P2 / UF[i].rho);
        UF[i].E = P2/(gamma - 1) + UF[i].rho * U2 * U2 / 2;
        UF[i].u1 = UF[i].rho;
        UF[i].u2 = UF[i].rho * U2;
        UF[i].u3 = UF[i].E;
        UF[i].f1 = UF[i].rho * U2;
        UF[i].f2 = UF[i].rho * U2 * U2 + P2;
        UF[i].f3 = U2 * (UF[i].E + UF[i].p);
    }
    for(int i = 1; i <= N; i++)
    {
        UF1[i] = UF[i];
        UF2[i] = UF[i];
    }
}

void Steger_Warming(Values* u, char pm){
    for(int i = 1; i <= N; i++){
        double lambda1 = u[i].u;
        double lambda2 = u[i].u - u[i].c;
        double lambda3 = u[i].u + u[i].c;
        if(pm == 'p'){
            lambda1 = (lambda1 + sqrt(lambda1*lambda1 + epsilon*epsilon)) / 2.0;
            lambda2 = (lambda2 + sqrt(lambda2*lambda2 + epsilon*epsilon)) / 2.0;
            lambda3 = (lambda3 + sqrt(lambda3*lambda3 + epsilon*epsilon)) / 2.0;
        }
        else if(pm == 'm'){
            lambda1 = (lambda1 - sqrt(lambda1*lambda1 + epsilon*epsilon)) / 2.0;
            lambda2 = (lambda2 - sqrt(lambda2*lambda2 + epsilon*epsilon)) / 2.0;
            lambda3 = (lambda3 - sqrt(lambda3*lambda3 + epsilon*epsilon)) / 2.0;
        }
        double w = (3.0-gamma)*(lambda2+lambda3)*u[i].c*u[i].c/2.0/(gamma-1.0);
        u[i].f1 = u[i].rho/2.0/gamma * (2.0*(gamma-1.0)*lambda1 + lambda2 + lambda3);
        u[i].f2 = u[i].rho/2.0/gamma * (2.0*(gamma-1.0)*lambda1*u[i].u + lambda2*(u[i].u-u[i].c) + lambda3*(u[i].u+u[i].c));
        u[i].f3 = u[i].rho/2.0/gamma * ((gamma-1.0)*lambda1*u[i].u*u[i].u + lambda2*pow((u[i].u-u[i].c),2)/2.0 + lambda3*pow((u[i].u+u[i].c),2)/2.0+ w);
    }
}

double weno(int j, Values *fw, int fn, char pm){
    double f[N+10],f1,f2,f3,IS1,IS2,IS3,alpha1,alpha2,alpha3,omega0,omega1,omega2,omega3;
    if(fn == 1)
        for(int i = j - 2; i <= j + 2; i++)
            if(i >= 1 && i <= N)
                f[i] = fw[i].f1;
    if(fn == 2)
        for(int i = j - 2; i <= j + 2; i++)
            if(i >= 1 && i <= N)
                f[i] = fw[i].f2;
    if(fn == 3)
        for(int i = j - 2; i <= j + 2; i++)
            if(i >= 1 && i <= N)
                f[i] = fw[i].f3;
        
    if(pm == 'p'){
        if(j - 2 >= 1){
            f1 = f[j-2]/3.0 - 7.0/6.0*f[j-1] + 11.0/6.0*f[j];
            IS1 = pow((f[j-2] - 4*f[j-1] + 3*f[j]),2) / 4.0 + 13.0/12.0*pow((f[j-2] - 2*f[j-1] + f[j]), 2);
            alpha1 = C1/pow((epsilon+IS1),P);
        }
        else{
            f1 = 0;
            IS1 = 0;
            alpha1 = 0;
        }
        if(j-1 >= 1 && j + 1 <= N){
            f2 = -f[j-1]/6.0 + 5.0/6.0*f[j] + f[j+1]/3.0;
            IS2 = pow((f[j-1] - f[j+1]), 2) / 4.0 + 13.0/12.0*pow((f[j-1] - 2*f[j] + f[j+1]), 2);
            alpha2 = C2/pow((epsilon+IS2), P);
        }
        else{
            f2 = 0;
            IS2 = 0;
            alpha2 = 0;
        }
        if(j+2 <= N){
            f3 = f[j]/3.0 + 5.0/6.0*f[j+1] -f[j+2]/6.0;
            IS3 = pow((3.0*f[j] - 4.0*f[j+1] + f[j+2]), 2) / 4.0 + 13.0/12.0*pow((f[j] - 2*f[j+1] + f[j+2]), 2);
            alpha3 = C3/pow((epsilon+IS3), P);
        }
        else{
            f3 = 0;
            IS3 = 0;
            alpha3 = 0;
        }
    }
    
    else{
        if(j + 2 <= N){
            f1 = f[j+2]/3.0 - 7.0/6.0*f[j+1] + 11.0/6.0*f[j];
            IS1 = pow((f[j+2] - 4*f[j+1] + 3*f[j]),2) / 4.0 + 13.0/12.0*pow((f[j+2] - 2*f[j+1] + f[j]), 2);
            alpha1 = C1/pow((epsilon+IS1),P);
        }
        else{
            f1 = 0;
            IS1 = 0;
            alpha1 = 0;
        }
        if(j+1 <= N && j - 1 >= 1){
            f2 = -f[j+1]/6.0 + 5.0/6.0*f[j] + f[j-1]/3.0;
            IS2 = pow((f[j+1] - f[j-1]), 2) / 4.0 + 13.0/12.0*pow((f[j+1] - 2*f[j] + f[j-1]), 2);
            alpha2 = C2/pow((epsilon+IS2), P);
        }
        else{
            f2 = 0;
            IS2 = 0;
            alpha2 = 0;
        }
        if(j-2 >= 1){
            f3 = f[j]/3.0 + 5.0/6.0*f[j-1] - f[j-2]/6.0;
            IS3 = pow((3.0*f[j] - 4.0*f[j-1] + f[j-2]), 2) / 4.0 + 13.0/12.0*pow((f[j] - 2*f[j-1] + f[j-2]), 2);
            alpha3 = C3/pow((epsilon+IS3), P);
        }
        else{
            f3 = 0;
            IS3 = 0;
            alpha3 = 0;
        } 
    }

    omega0 = alpha1 + alpha2 + alpha3;
    omega1 = alpha1 / omega0;
    omega2 = alpha2 / omega0;
    omega3 = alpha3 / omega0;

    return omega1*f1 + omega2*f2 + omega3*f3;
}

double WENO(int j, Values *fw, int fn, char pm){
    if(pm == 'p')
        return (weno(j, fw, fn, pm) - weno(j-1, fw, fn, pm))*double(N)/10.0;
    else
        return (weno(j+1, fw, fn, pm) - weno(j, fw, fn, pm))*double(N)/10.0;
}

void UPdate_u(Values* u){
    for(int i = 1; i <= N; i++){
        u[i].rho = u[i].u1;
        u[i].u = u[i].u2/u[i].u1;
        u[i].E = u[i].u3;
        u[i].p = (gamma - 1)*(u[i].E - u[i].rho*u[i].u*u[i].u/2.0);
        u[i].c = sqrt(gamma * u[i].p / u[i].rho);
        u[i].f1 = u[i].u2;
        u[i].f2 = u[i].u2 * u[i].u + u[i].p;
        u[i].f3 = u[i].u * (u[i].E + u[i].p);
    }
}

void RK(){

    while(t<=T){
        cout << "t = " << t << endl;

        Steger_Warming(UF, 'p');
        for(int i = 1; i<=N; i++)
            FP[i] = UF[i];
        Steger_Warming(UF, 'm');
        for(int i = 1; i<=N; i++)
            FM[i] = UF[i];
        for(int i = 4; i<=N-3; i++){
            UF1[i].u1 = UF[i].u1 - dt * (WENO(i, FP, 1, 'p') + WENO(i, FM, 1, 'm'));
            UF1[i].u2 = UF[i].u2 - dt * (WENO(i, FP, 2, 'p') + WENO(i, FM, 2, 'm'));
            UF1[i].u3 = UF[i].u3 - dt * (WENO(i, FP, 3, 'p') + WENO(i, FM, 3, 'm'));
        }

        UPdate_u(UF1);
        Steger_Warming(UF1, 'p');
        for(int i = 1; i<=N; i++)
            FP[i] = UF1[i];
        Steger_Warming(UF1, 'm');
        for(int i = 1; i<=N; i++)
            FM[i] = UF1[i];
        for(int i = 4; i<=N-3; i++){
            UF2[i].u1 = (3.0/4.0)*UF[i].u1 + (UF1[i].u1 - dt * (WENO(i, FP, 1, 'p') + WENO(i, FM, 1, 'm')))/4.0;
            UF2[i].u2 = (3.0/4.0)*UF[i].u2 + (UF1[i].u2 - dt * (WENO(i, FP, 2, 'p') + WENO(i, FM, 2, 'm')))/4.0;
            UF2[i].u3 = (3.0/4.0)*UF[i].u3 + (UF1[i].u3 - dt * (WENO(i, FP, 3, 'p') + WENO(i, FM, 3, 'm')))/4.0;
        }
        
        UPdate_u(UF2);
        Steger_Warming(UF2, 'p');
        for(int i = 1; i<=N; i++)
            FP[i] = UF2[i];
        Steger_Warming(UF2, 'm');
        for(int i = 1; i<=N; i++)
            FM[i] = UF2[i];
        for(int i = 4; i<=N-3; i++){
            UF[i].u1 = (1.0/3.0)*UF[i].u1 + (2.0/3.0)*(UF2[i].u1 - dt * (WENO(i, FP, 1, 'p') + WENO(i, FM, 1, 'm')));
            UF[i].u2 = (1.0/3.0)*UF[i].u2 + (2.0/3.0)*(UF2[i].u2 - dt * (WENO(i, FP, 2, 'p') + WENO(i, FM, 2, 'm')));
            UF[i].u3 = (1.0/3.0)*UF[i].u3 + (2.0/3.0)*(UF2[i].u3 - dt * (WENO(i, FP, 3, 'p') + WENO(i, FM, 3, 'm')));
        }
        UPdate_u(UF);
        t+=dt;
    }

}

void output(){
    string filename = "Shu_Osher_Results_T=" + to_string(T) + "_dx=" + to_string(double(10)/double(N)) + "_dt=" + to_string(dt) + ".txt";
    ofstream outputFile(filename);
    if (!outputFile.is_open()) {
        cerr << "Failed to open file!\n";
        return;
    }
    outputFile << "x " << "rho " << "u " << "p" << endl;
    for(int i = 1; i <= N; i++)
        outputFile << double(i)/double(N)*10.0-5.0 << ' ' << UF[i].rho << ' ' << UF[i].u << ' ' << UF[i].p << endl;
    outputFile.close();
    cout << "成功计算并保存结果到Shu_Osher_Results_T=" + to_string(T) + ".txt文件中。\n";
}

int main(){
    ini();
    RK();
    output();
    return 0;
}