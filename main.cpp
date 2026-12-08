#include <bits/stdc++.h>
using namespace std;
#define rep(s,i,m) for(int i=(s);i<m;i++)
using ll=long long;

// Sutherlandの式による粘性係数 [Pa s] (T=293K)
const double mu=1.716e-5*pow(293/273.15,1.5)*(273.15+110.4)/(293+110.4);
// 密度 [kg/m^3] (p=1013hPa=101300Pa, R=287, T=293K)
const double ro=1013e2/(287*293);
const double nu=mu/ro;

int main() {
    int n, m;
    //縦横格子数 (i:壁垂直方向 n点, j:流れ方向 m点)
    cin>>n>>m;
    vector<vector<double>> u(n,vector<double>(m,0)),v(n,vector<double>(m,0));
    double U_inf;
    cin>>U_inf;
    rep(0,i,n){
        u[i][0]=U_inf;
        v[i][0]=0;
    }
    rep(0,i,m){
        u[n-1][i]=U_inf;
        u[0][i]=0;
        v[0][i]=0;
    }
    //初期条件
    double dx=0.02/n;   // 壁垂直方向の格子幅
    double dy=0.5/m;   // 流れ方向の格子幅
    rep(1,j,m){
        rep(1,i,n-1){
            // u du/dy + v du/dx = nu d2u/dx2 を前進差分で流れ方向に進める
            u[i][j]=u[i][j-1]+dy/u[i][j-1]*(nu*(u[i+1][j-1]-2*u[i][j-1]+u[i-1][j-1])/(dx*dx)-v[i][j-1]*(u[i+1][j-1]-u[i-1][j-1])/(2*dx));
            // 連続の式 dv/dx = -du/dy を台形則で壁から積分
            v[i][j]=v[i-1][j]-((u[i][j]-u[i][j-1])/dy+(u[i-1][j]-u[i-1][j-1])/dy)*dx/2;
        }
        // 外縁の v も連続の式から
        int i=n-1;
        v[i][j]=v[i-1][j]-((u[i][j]-u[i][j-1])/dy+(u[i-1][j]-u[i-1][j-1])/dy)*dx/2;
    }

    // 出力: 1行目に n m dx dy、以降 i j x(流れ方向) y(壁垂直) u v
    cout<<setprecision(10);
    cout<<n<<" "<<m<<" "<<dx<<" "<<dy<<"\n";
    const double Cf=mu*(u[1][m-1]-u[0][m-1])*2/(ro*U_inf*U_inf);
    cout<<"局所表面摩擦係数 : "<<Cf<<endl;
    const double delta = 5.26*0.5/sqrt(U_inf*0.5/nu);
    cout<<"境界層厚さ : "<<delta<<endl;    
    rep(0,i,n) rep(0,j,m){
        cout<<i<<" "<<j<<" "<<j*dy<<" "<<i*dx<<" "<<u[i][j]<<" "<<v[i][j]<<"\n";
    }



    return 0;

}
