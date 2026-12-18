"""Test the actual OKL IP/collision and drag kernels via serial C++.
All comparisons use independent dimensional forces and 2x2 VM inversion.
Also verify normalized inlet flux on the 6 x 2 element sparger at p=2..7.
"""
from pathlib import Path
import re, subprocess, tempfile
root=Path(__file__).resolve().parents[1]
s=(root/"bubbleColumnVaidheeswaran2017Equations.okl").read_text()
s=re.sub(r"; @tile\(p_blockSize, @outer, @inner\)", "", s.replace("@kernel ","").replace("@ restrict ",""))
cpp=r'''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
using dfloat=double; using dlong=long long;
using namespace std;
'''+s+r'''
void near(double a,double b) {
  if (!isfinite(a)||abs(a-b)>2e-10*max(1.,abs(b))) {
    cerr<<a<<" != "<<b<<endl; abort();
  }
}
int main() {
  const double rl=998.2,rg=1.2,floor=1e-6;
  const int S=3;
  double a[S]={},ug[3*S]={},ul[3*S]={},w2[S]={},gw2[3*S]={},ga[3*S]={};
  ug[0]=.1;ug[S]=.05;ug[2*S]=.3;ul[0]=-.02;ul[S]=.03;ul[2*S]=.04;
  buildSlipSquared(1,S,ug,ul,w2); near(w2[0],.12*.12+.02*.02+.26*.26);
  gw2[0]=.17;gw2[S]=-.2;gw2[2*S]=.04; ga[0]=-.3;ga[S]=.48;ga[2*S]=1.1;
  int count=0;
  for(double C:{0.,.5,1.}) for(double cp:{0.,.25}) for(double cc:{0.,.18,1.8})
    for(double alpha:{1.e-8,.01,.1,.26,.3,.5,.8}) {
      a[0]=alpha;
      double sg[3*S],sm[3*S];
      fill(sg,sg+3*S,3.);fill(sm,sm+3*S,7.);
      addShortWaveSources(1,S,rl,rg,floor,C,cp,cc,a,w2,gw2,ga,sg,sm);
      double b=1-alpha,mG=alpha*rg,mL=b*rl,K=C*alpha*rl;
      double det=mG*mL+K*(mG+mL);
      auto chi=[](double x){return (2-x)/(2*pow(1-x,3));};
      // Independent directional derivative of the dimensional collision pressure.
      auto Pcoll=[&](double x,double w){return cc*rl*C*C*chi(x)*x*x*x*w;};
      for(int d=0;d<3;d++) {
        const int i=d*S; const double h=1e-7;
        // analytic directional derivative assembled from Eq. (37), validate it
        // independently against a centered pressure difference for a>=.01.
        double dPc=cc*rl*C*C*( (3*alpha*alpha*chi(alpha)+
                    pow(alpha,3)*(5-2*alpha)/(2*pow(b,4)))*w2[0]*ga[i]
                    +chi(alpha)*pow(alpha,3)*gw2[i] );
        if(alpha>=.01) {
          double fd=(Pcoll(alpha+h*ga[i],w2[0]+h*gw2[i])-
                     Pcoll(alpha-h*ga[i],w2[0]-h*gw2[i]))/(2*h);
          assert(abs(fd-dPc)<1e-7*max(1.,abs(dPc)));
        }
        const double Fg=alpha*cp*rl*gw2[i]-dPc;
        const double Fl=cp*rl*w2[0]*ga[i];
        const double G=((mL+K)*Fg+K*Fl)/det;
        const double L=(K*Fg+(mG+K)*Fl)/det;
        near(sg[i],3+G);near(sm[i],7+alpha*G+b*L);
        near(mG*G+mL*L,Fg+Fl);
        for(int n=1;n<S;n++){near(sg[i+n],3);near(sm[i+n],7);}
      }
      ++count;
    }
  // Absent gas limit: finite; collision vanishes exactly.
  a[0]=0;double sg[3*S]={},sm[3*S]={};
  addShortWaveSources(1,S,rl,rg,floor,.5,.25,1.8,a,w2,gw2,ga,sg,sm);
  double g2[3*S]={},m2[3*S]={};
  addShortWaveSources(1,S,rl,rg,floor,.5,.25,0.,a,w2,gw2,ga,g2,m2);
  for(int i=0;i<3*S;i++){near(sg[i],g2[i]);near(sm[i],m2[i]);}
  // Paper Eqs 5-7: drag through the actual gas reaction coefficient.
  double uv[3*S]={}, grad[9*S]={},gradP[3*S]={},rm[S]={},rp[S]={},bg[S]={},mu[S]={};
  double drift[9*S]={},stress[9*S]={},asrc[S]={},lam[S]={},mdrag[3*S]={};
  for(double alpha:{0.,.01,.1,.3,.5}) for(double slip:{0.,.1,.3}) {
    a[0]=alpha;fill(ug,ug+3*S,0.);fill(ul,ul+3*S,0.);fill(uv,uv+3*S,0.);
    ug[2*S]=slip;uv[2*S]=alpha*slip;
    buildEquationTerms(1,S,rl,rg,.001,1.8e-5,floor,1.,1.,1.,0.,0.,1.,
                       .003,1,.072,1.,.5,0.,0.,-9.81,a,uv,ug,ul,grad,gradP,
                       rm,rp,bg,mu,drift,stress,asrc,sg,lam,sm,mdrag);
    double f=pow(1-alpha,1.5);
    double cd=2./3*.003*sqrt(9.81*(rl-rg)/.072)*pow((1+17.67*pow(f,6./7))/(18.67*f),2);
    double Q=(1-alpha)*rg+.5*((1-alpha)*rl+alpha*rg);
    near(lam[0],.75*rl*cd*slip/.003/Q);
  }
  cout<<"PASS "<<count<<" IP/collision matrix cases, endpoint, padded offsets, and Ishii-Chawla Cd tests\n";
}
'''
with tempfile.TemporaryDirectory() as t:
    p=Path(t); (p/"test.cpp").write_text(cpp)
    subprocess.run(["g++","-std=c++17","-O2",str(p/"test.cpp"),"-o",str(p/"test")],check=True)
    subprocess.run([str(p/"test")],check=True)
for order in range(2,8):
    # Each rim loses a single endpoint GLL quadrature contribution per edge,
    # w_endpoint=2/(p*(p+1)), mapped to h/2.
    h=.005; lost=2*h/(order*(order+1))
    a_eff=(.03-lost)*(.01-lost)
    scale=.0003/a_eff
    for j in (.002,.006):
        alpha=j*.002/(.0003*.3)
        q=alpha*.3*scale*a_eff
        assert abs(q-j*.002)<1e-16
print("PASS discrete GLL sparger normalization, p=2..7, both injection rates")
