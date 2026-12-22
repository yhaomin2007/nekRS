"""Check the actual bubble-basis filter matrix used by the case.

Compile filterMatrix from explicitFilter.hpp with a small serial matrix
inverse stub (no NekRS installation required). The GPU tensor launcher,
gather/scatter and fluid/scalar callbacks still require a NekRS run.
"""
from pathlib import Path
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
src = (root / "explicitFilter.hpp").read_text()
matrix = src[src.index("inline std::vector<dfloat> filterMatrix"):
             src.index("inline void explicitFilterApply")]
cpp = r'''
#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <iostream>
#include <vector>
using dfloat=double;
using namespace std;
#define EXIT_FAILURE 1
#define nekrsCheck(condition, ...) do { if (condition) abort(); } while(0)
struct LA {
  // Independent serial Gauss-Jordan inverse, row-major.
  vector<double> matrixInverse(int n,const vector<double>& v) {
    vector<double> a=v,b(n*n);
    for(int i=0;i<n;i++) b[i*n+i]=1.;
    for(int j=0;j<n;j++) {
      int pivot=j;
      for(int i=j+1;i<n;i++) if(abs(a[i*n+j])>abs(a[pivot*n+j])) pivot=i;
      for(int k=0;k<n;k++) {
        swap(a[j*n+k],a[pivot*n+k]); swap(b[j*n+k],b[pivot*n+k]);
      }
      double d=a[j*n+j]; if(abs(d)<1e-14) abort();
      for(int k=0;k<n;k++) {a[j*n+k]/=d;b[j*n+k]/=d;}
      for(int i=0;i<n;i++) if(i!=j) {
        double c=a[i*n+j];
        for(int k=0;k<n;k++) {a[i*n+k]-=c*a[j*n+k];b[i*n+k]-=c*b[j*n+k];}
      }
    }
    return b;
  }
}; struct Dummy {LA* linAlg;}; LA la; Dummy owner{&la}; Dummy* platform=&owner;
''' + matrix + r'''
double P(int n,double x) {
  if(n==0)return 1.;
  double a=1.,b=x;
  for(int k=2;k<=n;k++){double c=((2*k-1)*x*b-(k-1)*a)/k;a=b;b=c;}
  return b;
}
double basis(int n,double x){return n<2?P(n,x):P(n,x)-P(n-2,x);}
vector<double> gll(int N) {
  vector<double> x(N+1);x[0]=-1.;x[N]=1.;
  for(int i=1;i<N;i++){
    double u=-cos(acos(-1.)*i/N);
    for(int k=0;k<40;k++){
      // Roots of P_N': Newton step using Legendre ODE.
      double pn=P(N,u),pm=P(N-1,u);
      double dp=N*(pm-u*pn)/(1-u*u);
      double ddp=(2*u*dp-N*(N+1)*pn)/(1-u*u);
      double du=dp/ddp;u-=du;if(abs(du)<1e-15)break;
    }
    x[i]=u;
  }
  return x;
}
void near(double a,double b){
  if(!isfinite(a)||abs(a-b)>2e-11*max(1.,abs(b))){cerr<<a<<" != "<<b<<endl;abort();}
}
int main(){
  int count=0;
  for(int N=2;N<=9;N++){
    auto x=gll(N);int q=N+1;
    for(int nm=1;nm<N;nm++)for(double s:{0.,.005,.05,1.}){
      auto F=filterMatrix(x,nm,s);
      // Every modal eigenvector; low modes preserved, high modes damped.
      for(int k=0;k<q;k++){
        double r=k<q-nm?0.:(k-(q-nm)+1.)/nm;
        for(int i=0;i<q;i++){
          double y=0.;for(int j=0;j<q;j++)y+=F[i*q+j]*basis(k,x[j]);
          near(y,(1-s*r*r)*basis(k,x[i]));
        }
      }
      // An arbitrary polynomial keeps end-point values exactly in 1D.
      for(int j=0;j<q;j++){near(F[j],j==0?1.:0.);near(F[N*q+j],j==N?1.:0.);}
      // Test the tensor filter's documented transposed storage convention.
      vector<double> ft(q*q);
      for(int i=0;i<q;i++)for(int j=0;j<q;j++)ft[i*q+j]=F[j*q+i];
      int modes[3]={N,1,N};
      double r=1-s,dt=1e-5;
      for(int i=0;i<q;i++)for(int j=0;j<q;j++)for(int k=0;k<q;k++){
        double ux=0.,uy=0.,uz=0.;
        for(int l=0;l<q;l++){
          ux+=ft[l*q+i]*basis(modes[0],x[l]);
          uy+=ft[l*q+j]*basis(modes[1],x[l]);
          uz+=ft[l*q+k]*basis(modes[2],x[l]);
        }
        double old=basis(N,x[i])*x[j]*basis(N,x[k]);
        double filt=ux*uy*uz;
        near(filt,r*r*old);
        // UM relaxation for BDF1/EXT1, without other momentum terms.
        near(old+dt*((filt-old)/dt),filt);
      }
      count++;
    }
  }
  cout<<"PASS "<<count<<" actual filter matrices, all modal eigenvalues, endpoints, 3D tensor factors and BDF1 relaxation\n";
}
'''
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    (p / "test.cpp").write_text(cpp)
    subprocess.run(["g++", "-std=c++17", "-O2", str(p / "test.cpp"),
                    "-o", str(p / "test")], check=True)
    subprocess.run([str(p / "test")], check=True)
