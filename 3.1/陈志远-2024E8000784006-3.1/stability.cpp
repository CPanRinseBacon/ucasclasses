#include <bits/stdc++.h>
#include <iostream>
#include <cmath>
#include <fstream>

using namespace std;

#define pi 3.14159265358979323846
#define da 2*pi/20

double sigma = 1e10;
double lim = 0;
double A(double a){
    return -cos(3.0*a)/30.0+cos(2.0*a)/5.0-cos(a)/2.0+1.0/3.0;
}

double B(double a){
    return sin(3.0*a)/30.0-sin(2.0*a)*3.0/10.0-sin(a)/2.0;
}

void find(){
    int cnt = 0;
    for(double i = 0; i <= 2*pi-da; i+= da){
        cnt++;
        cout << "step: " << cnt << " i = " << i << endl;
        lim = 2 * A(i) / (A(i)*A(i) + B(i)*B(i));
        if(lim < sigma){
            sigma = lim;
            cout << A(i) << endl;
            cout << "new sigma is " << sigma << endl;    
        }
    }
    cout <<"The sigma should be less than "<< sigma << endl;
}

int main(){
    find();

    return 0;
}