"""Serial C++ tests of actual 2017 LES/lift/phase-stress OKL kernels.
No native NekRS/GPU required. Use independent dimensional VM matrix inversion.
"""
from pathlib import Path
import configparser
import re
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
src = (root / "bubbleColumnVaidheeswaran2017Equations.okl").read_text()
src = re.sub(r"; @tile\(p_blockSize, @outer, @inner\)", "",
             src.replace("@kernel ", "").replace("@ restrict ", ""))
terms = (root / "bubbleColumnVaidheeswaran2017Terms.hpp").read_text()
par = configparser.ConfigParser(interpolation=None)
par.read_string("[global]\n" + (root / "bubbleColumnVaidheeswaran2017.par").read_text())
case = par["CASEDATA"]
for key in ("liftEnabled", "satoEnabled", "smagorinskyEnabled", "nearWallAveragingEnabled"):
    assert case.getint(key) == 1
assert case.getfloat("satoCoefficient") == 0.6
assert case.getfloat("smagorinskyCoefficient") == 0.1
for key in ("vremanDiffusionEnabled", "subtractAlphaDiffusion", "mixtureDragRampEnabled",
            "outletDampingFactor", "gasVelocityClipEnabled", "gasPressureInletMaskEnabled"):
    assert key not in case, key
assert "dfloat mixtureViscousCorrectionEnabled = 1.0;" in terms
assert "int vremanDiffusionEnabled = 0;" in terms
assert "0.835*p.bubbleDiameter" in terms
assert "std::cbrt(volume)/mesh->N" in terms
for section in ("FLUID VELOCITY","SCALAR ALPHA","SCALAR UGX","SCALAR UGY","SCALAR UGZ"):
    assert par[section]["regularization"] == "hpfrt+nmodes=1+scalingCoeff=500"

cpp = r'''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
using namespace std;
using dfloat=double; using dlong=long long;
''' + src + r'''
void near(double x,double y) {
  if (!isfinite(x) || abs(x-y)>3e-10*max(1e-12,abs(y))+1e-12) {
    cerr<<x<<" != "<<y<<endl; abort();
  }
}
int main() {
  const double rl=998.2, rg=1.2, mul=.001, mug=1.8e-5, d=.003,
      sigma=.072, g=9.81, floor=1e-6;
  constexpr int S=5, N=2;
  double a[S]={}, ug[3*S]={}, ul[3*S]={}, grad[9*S]={}, delta[S]={},
      wall[S]={}, rp[S]={}, bit[S]={}, sgs[S]={}, nueff[S]={},
      mum[S]={}, gas[3*S]={}, mix[3*S]={}, ls[9*S]={}, bs[9*S]={};
  int cases=0;
  for(double C:{0.,.5,1.}) for(double aa:{.0001,.05,.26,.45,.8,.95})
    for(double mask:{0.,1.}) for(double lift:{0.,1.})
    for(double cbi:{0.,.6}) for(double cs:{0.,.1}) {
      for(int n=0;n<N;++n) {
        a[n]=aa; delta[n]=.005/4.; wall[n]=mask;
        ul[n]=.04; ul[n+S]=-.01; ul[n+2*S]=.02;
        ug[n]=.14; ug[n+S]=.02; ug[n+2*S]=.27;
        // deliberately non-symmetric gradient, nonzero curl and trace
        const double D[9]={1.,-2.,3.,4.,-.5,6.,-7.,8.,.2};
        for(int k=0;k<9;++k)grad[n+k*S]=D[k];
        double b=1-aa, mg=aa*rg,ml=b*rl,K=C*aa*rl;
        const double det=mg*ml+K*(mg+ml);
        const double pg=((ml+K)*aa+K*b)/det;
        const double pl=(K*aa+(mg+K)*b)/det;
        rp[n]=1/(aa*pg+b*pl);
      }
      fill(bit,bit+S,-9.);fill(sgs,sgs+S,-9.);fill(nueff,nueff+S,-9.);
      fill(mum,mum+S,-9.);
      fill(gas,gas+3*S,0.);fill(mix,mix+3*S,0.);
      buildPaperClosures(N,S,rl,rg,mul,mug,floor,C,d,sigma,g,
        lift,cbi,cs,1.,a,ug,ul,grad,delta,wall,rp,
        bit,sgs,nueff,mum,gas,mix);
      buildMixtureStressCorrection(N,S,rl,a,nueff,mum,grad,grad,ls,bs);
      for(int n=0;n<N;++n) {
        const double b=1-aa, mg=aa*rg,ml=b*rl,K=C*aa*rl,det=mg*ml+K*(mg+ml);
        const double w[3]={.1,.03,.25};
        const double slip=sqrt(.1*.1+.03*.03+.25*.25);
        // Independent explicit strain components.
        const double ss=1.+.25+.04+2*(1.+4.+49.);
        const double expectBit=mask*cbi*aa*d*slip;
        const double expectSgs=pow(cs*.00125,2)*sqrt(2*ss);
        const double nu=mul/rl+expectBit+expectSgs;
        near(bit[n],expectBit);near(sgs[n],expectSgs);near(nueff[n],nu);
        // Compute common-velocity phase acceleration from dimensional
        // force densities alpha*mu_g and beta*mu_l^eff independently.
        const double G=aa*mug,L=b*rl*nu;
        const double ag=((ml+K)*G+K*L)/det;
        const double al=(K*G+(mg+K)*L)/det;
        near(mum[n]/rp[n],aa*ag+b*al);
        // Eq. (9), 3 mm bubble: evaluate lift vector and inverse independently.
        const double re=rl*d*slip/mul;
        const double eo=g*(rl-rg)*d*d/sigma;
        const double eop=eo*pow(1.+.163*pow(eo,.757),2./3.);
        const double cl=min(.288*tanh(.121*re),
                .00104*pow(eop,3)-.0159*eop*eop-.0204*eop+.474);
        const double curl[3]={2.,10.,6.};
        for(int i=0;i<3;++i) {
          int j=(i+1)%3,k=(i+2)%3;
          const double F=-aa*rl*mask*lift*cl*(w[j]*curl[k]-w[k]*curl[j]);
          const double agLift=((ml+K)*F-K*F)/det;
          const double alLift=(K*F-(mg+K)*F)/det;
          near(gas[n+i*S],agLift); near(mix[n+i*S],aa*agLift+b*alLift);
          near(mg*agLift+ml*alLift,0.);
          for(int j=0;j<3;++j) {
            const double sym=grad[n+(3*i+j)*S]+grad[n+(3*j+i)*S];
            near(ls[n+(3*i+j)*S],b*rl*nu*(sym-(i==j?2./3.*.7:0.)));
            near(bs[n+(3*i+j)*S],mum[n]*sym);
          }
        }
        // Check the actual phase-stress correction with a manufactured
        // divergence input containing both liquid and gas stress loads.
        double dg[3*S]={},dl[3*S]={},db[3*S]={},sg[3*S]={},sm[3*S]={};
        for(int i=0;i<3;++i) {dg[n+i*S]=aa*(i+1)*mug;dl[n+i*S]=b*rl*nu*(i+2);db[n+i*S]=mum[n]*(i+3);}
        for(int i=0;i<3;++i) {
          addGasStress(N,floor,rl,rg,C,a,dg+i*S,dl+i*S,sg+i*S);
        }
        addMixtureStressCorrection(N,S,1.,rl,rg,floor,C,a,rp,dg,dl,db,sm);
        for(int i=0;i<3;++i) {
          const int id=n+i*S;
          const double ags=((ml+K)*dg[id]+K*dl[id])/det;
          const double als=(K*dg[id]+(mg+K)*dl[id])/det;
          near(sg[id],ags);
          near(sm[id]+db[id]/rp[n],aa*ags+b*als);
        }
      }
      for(int n=N;n<S;++n){near(bit[n],-9.);near(sgs[n],-9.);near(nueff[n],-9.);near(mum[n],-9.);
        for(int i=0;i<3;++i){near(gas[n+i*S],0.);near(mix[n+i*S],0.);}}
      ++cases;
    }
  // Pure liquid and pure gas limits, plus zero slip/rest. No NaN at alpha=0/1.
  for(double C:{0.,.5}) for(double aa:{0.,1.}) {
    a[0]=aa; delta[0]=.00125; wall[0]=1.; rp[0]=aa==0.?rl:rg;
    fill(ug,ug+3*S,0.); fill(ul,ul+3*S,0.); fill(grad,grad+9*S,0.);
    fill(gas,gas+3*S,0.);fill(mix,mix+3*S,0.);
    buildPaperClosures(1,S,rl,rg,mul,mug,floor,C,d,sigma,g,
      1.,.6,.1,1.,a,ug,ul,grad,delta,wall,rp,bit,sgs,nueff,mum,gas,mix);
    near(bit[0],0); near(sgs[0],0);near(nueff[0],mul/rl);
    near(mum[0],aa==0.?mul:mug);
    for(int i=0;i<3;++i){near(gas[i*S],0);near(mix[i*S],0);}
  }
  cout<<"PASS "<<cases<<" lift/SGS/BIT/VM stress matrix cases, wall mask, padded offsets and endpoint tests\n";
}
'''
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    (p/"test.cpp").write_text(cpp)
    subprocess.run(["g++","-std=c++17","-O2",str(p/"test.cpp"),"-o",str(p/"test")], check=True)
    subprocess.run([str(p/"test")], check=True)
