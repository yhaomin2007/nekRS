"""Compile the actual OKL kernels as serial C++ and check the Vreman
coefficient, phase-volume momentum flux, and VM-inverted source terms.
These tests do not exercise the native NekRS scalar/pressure solvers.
"""
from pathlib import Path
import re
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
source = (root / "bubbleColumnVaidheeswaran2017Equations.okl").read_text()
source = re.sub(r"; @tile\(p_blockSize, @outer, @inner\)", "",
                source.replace("@kernel ", "").replace("@ restrict ", ""))
cpp = r'''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
using namespace std;
using dfloat=double; using dlong=long long;
''' + source + r'''
void near(double a, double b, double tol=2e-9) {
  if (!isfinite(a) || abs(a-b)>tol*max(1e-12,abs(b))) {
    cerr << a << " != " << b << endl; abort();
  }
}
int main() {
  const double rl=998.2, rg=1.2, mu=.001, d=.003, sigma=.072, g=9.81, floor=1e-6;
  constexpr int S=5; // two active nodes, three padding nodes
  double a[S]={}, ug[3*S]={}, ul[3*S]={}, eta[S]={};
  // Independently evaluate the original force coefficient gamma, not Ki.
  auto forcePerVolumeFractionProduct = [&](double w,double alpha,int model) {
    double b=1-alpha, Re=rl*d*w/mu, cd;
    if (model==1) {
      double f=pow(b,1.5);
      cd=2./3*d*sqrt(g*(rl-rg)/sigma)*pow((1+17.67*pow(f,6./7))/(18.67*f),2);
    } else {
      cd=Re<1000 ? 24/Re*(1+.15*pow(Re,.687)) : .44;
    }
    return .75*rl*cd*w*w/(d*b);
  };
  int count=0;
  for (int model:{0,1}) for(double ce:{0.,.1,.3,1.})
    for(double alpha:{.00001,.01,.0444444444,.1,.5,.9})
      for(double w:{.001,.1,.25,.5}) {
        a[0]=alpha; a[1]=.2;
        fill(ug,ug+3*S,0.); fill(ul,ul+3*S,0.);
        // Non-axis-aligned slip; common translation must not affect eta.
        ug[0]=.6*w+.2; ug[S]=.8*w-.3; ul[0]=.2; ul[S]=-.3;
        fill(eta,eta+S,-7.);
        buildVremanDiffusivity(2,S,rl,rg,mu,d,sigma,g,model,floor,ce,a,ug,ul,eta);
        double h=1e-5*w;
        double tangent=(forcePerVolumeFractionProduct(w+h,alpha,model)-
                        forcePerVolumeFractionProduct(w-h,alpha,model))/(2*h);
        double expect=ce*alpha*(1-alpha)*(rl*(1-alpha)+rg*alpha)*w*w/tangent;
        near(eta[0],expect,2e-8); near(eta[1],0.);
        for(int n=2;n<S;++n) near(eta[n],-7.);
        ++count;
      }
  cout<<"PASS "<<count<<" diffusivity/tangent cases (both drag laws, zero Ceta, Galilean invariance and padding)\n";
  // Rest and pure phase endpoints, including clipped input.
  for(int model:{0,1}) for(double alpha:{-.01,0.,1.,1.01}) {
    a[0]=alpha; ug[0]=.25; ul[0]=0.;
    buildVremanDiffusivity(1,S,rl,rg,mu,d,sigma,g,model,floor,.1,a,ug,ul,eta);
    near(eta[0],0.);
  }
  double ga[3*S]={}, gg[9*S]={}, gl[9*S]={}, flux[9*S]={}, div[3*S]={};
  double sg[3*S]={}, sm[3*S]={};
  for(int j=0;j<3;++j) {
    ga[j*S]=.5*(j+1);
    for(int i=0;i<3;++i) {
      gg[(3*i+j)*S]=.1*(i+1)*(j+1);
      gl[(3*i+j)*S]=-.2*(i+1)*(j+1);
    }
  }
  count=0;
  for(double alpha:{.001,.01,.1,.5,.9}) for(double C:{0.,.1,.5,1.}) {
    a[0]=alpha; double b=1-alpha;
    fill(ug,ug+3*S,0.); fill(ul,ul+3*S,0.);
    for(int i=0;i<3;++i) { ug[i*S]=.2*(i+1); ul[i*S]=-.1*(i+1); }
    buildVremanDiffusivity(1,S,rl,rg,mu,d,sigma,g,1,floor,.3,a,ug,ul,eta);
    fill(flux,flux+9*S,-9.);
    buildVremanMomentumFlux(1,S,eta,ga,ug,ul,flux);
    double divJ=.023; // manufactured divergence of RHS mass diffusion flux
    for (int i=0;i<3;++i) {
      double gradWdotJ=0.;
      for(int j=0;j<3;++j) {
        near(flux[(3*i+j)*S],(ug[i*S]-ul[i*S])*eta[0]*ga[j*S]);
        gradWdotJ += eta[0]*ga[j*S]*(gg[(3*i+j)*S]-gl[(3*i+j)*S]);
        for(int n=1;n<S;++n) near(flux[(3*i+j)*S+n],-9.);
      }
      div[i*S]=gradWdotJ+(ug[i*S]-ul[i*S])*divJ;
    }
    fill(sg,sg+3*S,3.); fill(sm,sm+3*S,7.);
    addVremanMomentumSources(1,S,rl,rg,floor,C,a,eta,ga,gg,gl,div,sg,sm);
    double mg=alpha*rg, ml=b*rl, K=C*alpha*rl;
    double det=mg*ml+K*(mg+ml);
    for(int i=0;i<3;++i) {
      double fg=0.,fl=0.;
      for(int j=0;j<3;++j) {
        fg+=rg*eta[0]*ga[j*S]*gg[(3*i+j)*S];
        fl-=rl*eta[0]*ga[j*S]*gl[(3*i+j)*S];
      }
      double G=((ml+K)*fg+K*fl)/det, L=(K*fg+(mg+K)*fl)/det;
      near(sg[i*S],3.+G);
      near(sm[i*S],7.+alpha*G+b*L+(ug[i*S]-ul[i*S])*divJ);
      near(mg*G+ml*L,fg+fl);
      for(int n=1;n<S;++n) {near(sg[i*S+n],3.);near(sm[i*S+n],7.);}
    }
    ++count;
  }
  cout<<"PASS "<<count<<" momentum matrix and conservative UM flux cases (including Cvm=0)\n";
  // No-slip rest with arbitrary grad(alpha) and velocity gradients gives zero AV.
  fill(ug,ug+3*S,0.); fill(ul,ul+3*S,0.);
  fill(div,div+3*S,0.); fill(sg,sg+3*S,0.); fill(sm,sm+3*S,0.);
  for(double alpha:{0.,1e-10,.1,1.-1e-10,1.}) {
    a[0]=alpha;
    buildVremanDiffusivity(1,S,rl,rg,mu,d,sigma,g,1,floor,1.,a,ug,ul,eta);
    addVremanMomentumSources(1,S,rl,rg,floor,.5,a,eta,ga,gg,gl,div,sg,sm);
    near(eta[0],0.);
    for(int i=0;i<3;++i){near(sg[i*S],0.);near(sm[i*S],0.);}
  }
  cout<<"PASS rest and absent-phase limits\n";
}
'''
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    (p / "test.cpp").write_text(cpp)
    subprocess.run(["g++", "-std=c++17", "-O2", str(p / "test.cpp"),
                    "-o", str(p / "test")], check=True)
    subprocess.run([str(p / "test")], check=True)
