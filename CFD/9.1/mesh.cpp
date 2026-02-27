#include <bits/stdc++.h>
#include <iostream>
#include <cmath>
#include <fstream>

using namespace std;

#define ll long double
#define M 301
#define third 100
#define wall_domain 100
#define half 151
#define N 100
#define pi 3.14159265358979323846
#define R 3.0
#define L 6.0
ll x[M+1][N+1] = {0}, y[M+1][N+1] = {0};
ll x_new[M+1][N+1] = {0}, y_new[M+1][N+1] = {0};
ll A, b;
ll dx, dy, dx_away;
ll CD1, CD2, CD3;
ll Alpha, Beta, Gamma;
ll x_xi, x_eta, y_xi, y_eta;
ll phi, psi, P, Q, J;
ll res = 100;

// Using Newton's method to calculate A and b
ll func_F(ll b, ll k){
    return exp(b) - 1 - k *(exp(b/(ll)(N-1)) - 1.0);
}

ll func_FF(ll b, ll k){
    return exp(b) - k/(ll)(N-1)*exp(b/(ll)(N-1));
}

void get_wall_A_b(ll h2, ll hn){
    A = b = 100;
    ll b_old = 1;
    ll k = hn/h2;
    while(abs(b - b_old)>1e-10){
        b_old = b;
        b = b_old - func_F(b_old, k) / func_FF(b_old, k);
    }
    A = hn / (exp(b) - 1);
    cout << "A = " << A << ", b = " << b << endl;
}

void ini(){    

    // inlet
    dx = (L + 1.0)/ ((ll)(third));
    for(int i = 1; i <= third; i++){
        x[i][N] = x[M + 1 - i][N] = L + 1 - dx * (ll)(i - 1);
        y[i][N] = R;
        y[M + 1 - i][N] = -R;
    }
    for(int i = third + 1; i < half; i++){
        x[i][N] = x[M + 1 - i][N] = R * cos(((ll)(i - third - 1)/((ll)(third))+0.5)*pi);
        y[i][N] = R * sin(((ll)(i - third - 1)/((ll)(third))+0.5)*pi);
        y[M + 1 - i][N] = -y[i][N];
    }
    x[half][N] = -R;
    y[half][N] = 0;


    // outlet
    ll h2 = 1e-3*R;
    ll hn = R;
    get_wall_A_b(h2, hn);
    ll s_i;
    for(int i = 1; i <= N - 1; i++){
        x[1][i] = x[M][i] = L + 1;
        s_i = (ll)(i-1)/(ll)(N-1);
        y[1][i] =  A*(exp(b*s_i) - 1.0);
        y[M][i] = -y[1][i];
	}
    
    // wall 
    // behind the airfoil
    dx_away = L / (ll)(wall_domain);
    for(int i = 2; i  <= wall_domain; i++){
        x[i][1] = x[M + 1 - i][1] = L + 1 - dx_away * (ll)(i - 1);
        y[i][1] = y[M + 1 - i][1] = 0;
    }
    // on the airfoil
    // head Mesh refinement
    ll head = 1e-3;
    ll xn = 1;
    get_wall_A_b(head, xn);
    for(int i = wall_domain + 1; i < half; i++){
        s_i = (ll)(half - i)/(ll)(half - wall_domain - 1);
        x[i][1] = x[M + 1 - i][1] = A*(exp(b*s_i) - 1.0);
        if(x[i][1] <= 1)
            y[i][1] = 0.1781*sqrt(x[i][1]) \
                    -0.0756*x[i][1] \
                    -0.2122*x[i][1]*x[i][1] \
                    +0.1705*x[i][1]*x[i][1]*x[i][1] \
                    -0.0608*x[i][1]*x[i][1]*x[i][1]*x[i][1];
        else 
            y[i][1] = 0;
        y[M + 1 - i][1] = - y[i][1];
    }
    // straight head
    x[half][1] = 0;
    y[half][1] = 0;
    
    // ALl zones
    for(int i = 2; i < M; i++){
		dx=(x[i][N]-x[i][1])/(ll)(N-1.0);
		dy=(y[i][N]-y[i][1])/(ll)(N-1.0);
		for(int j = 2; j < N; j++){
			x[i][j] = x[i][1] + dx * (j-1);
			y[i][j] = y[i][1] + dy * (j-1);
		}
	}
}

void SGS(){
    int loop = 0;
	while(1){
		for(int i = half; i < M; i++){
			for(int j = 2; j < N; j++){
				x_xi=(x[i+1][j]-x[i-1][j])/2.0;
				x_eta=(x[i][j+1]-x[i][j-1])/2.0;
				y_xi=(y[i+1][j]-y[i-1][j])/2.0;
				y_eta=(y[i][j+1]-y[i][j-1])/2.0;
				Alpha=x_eta*x_eta+y_eta*y_eta;
				Beta=-(x_xi*x_eta+y_xi*y_eta);
				Gamma=x_xi*x_xi+y_xi*y_xi;
				CD1=Alpha+2*Beta;
				CD2=Gamma+2*Beta;
				CD3=2*Alpha+2*Gamma+8*Beta;
				J=1/(x_xi*y_eta-y_xi*x_eta);
				P=0;
				Q=0;
				phi=-(P*x_xi+Q*x_eta)/J/J;
				psi=-(P*y_xi+Q*y_eta)/J/J;
				x_new[i][j]=(CD1*(x[i+1][j]+x[i-1][j])+CD2*(x[i][j+1]+x[i][j-1])-phi)/CD3;
				y_new[i][j]=(CD1*(y[i+1][j]+y[i-1][j])+CD2*(y[i][j+1]+y[i][j-1])-psi)/CD3;
                ll tmpres1 = fabs(x_new[i][j]-x[i][j]);
                ll tmpres2 = fabs(y_new[i][j]-y[i][j]);
				if(res<tmpres1)
					res=tmpres1;
				if(res<tmpres2)
					res=tmpres2;
                x[i][j] = x_new[i][j];
                y[i][j] = y_new[i][j];
                x[M+1-i][j]=x_new[i][j];
				y[M+1-i][j]=-y_new[i][j];
			}
		}
        loop++;
        printf("loop = %d, res = %Lf\n", loop, res);
		if(res<1e-5)
			break;
		else
			res=0;
		
	}
}
void output(){
    string filename = "mesh_" + to_string(M) + "_" + to_string(N) + ".dat";
    ofstream outputFile(filename);
    if (!outputFile.is_open()) {
        cerr << "Failed to open file!\n";
        return;
    }
    outputFile << " variables = x,y\n zone i = " << M << "j = " << N << endl;
    for(int j = 1; j <= N; j++)
        for(int i = 1; i <= M; i++)
                outputFile << x[i][j] << ' ' << y[i][j] << endl;
    outputFile.close();
    cout << "成功计算并保存结果到mesh_" + to_string(M) + "_" + to_string(N) + ".dat文件中。\n";
}

int main()
{
    ini();
    SGS();
    output();
    return 0;
}
