"""Compile and test the actual pointwise OKL kernels as serial C++.
Requires Python 3 and a C++ compiler; no NekRS mesh/GPU required.
"""
from pathlib import Path
import subprocess
import tempfile
import re

root = Path(__file__).resolve().parents[1]
okl = (root / 'bubbleColumnVaidheeswaran2017Equations.okl').read_text()
terms = (root / 'bubbleColumnVaidheeswaran2017Terms.hpp').read_text()
udf = (root / 'bubbleColumnVaidheeswaran2017.udf').read_text()
par = (root / 'bubbleColumnVaidheeswaran2017.par').read_text()
for old in ('updateVirtualMassHistory','virtualMassRelativeAcceleration','liquidAcceleration',
            'addLaminarDispersion','laminarDispersionEnabled'):
    assert old not in okl + terms + udf + par, old
assert 'copyFrom(o_rhoPressure)' in terms
assert 'o_gasPressureMobility,' in terms
assert 'virtualMassEnabled = 1' in par and 'timeStepper = tombo1' in par
serial = okl.replace('@kernel ', '').replace('@ restrict ', '')
serial = re.sub(r'; @tile\(p_blockSize, @outer, @inner\)', '', serial)
cpp = '''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
using dfloat=double; using dlong=long long;
using namespace std;
''' + serial + r'''
static void near_impl(double actual,double expected,int line) {
    if (!isfinite(actual) || abs(actual-expected)>2e-10*max(1.,abs(expected))) {
        cerr << "line " << line << ": " << actual << " != " << expected << endl; abort();
    }
}
#define near(x,y) near_impl((x),(y),__LINE__)
int main(){
    constexpr double rg=1.2,rl=998.2,mu=.001,d=.003, floor=1e-6;
    constexpr double g=-9.81;
    constexpr int stride=2;
    double alpha[2]={},um[6]={},ug[6]={},ul[6]={},grad[18]={},gp[6]={};
    double rm[2]={},rp[2]={},bg[2]={},mm[2]={},drift[18]={},stress[18]={};
    double asrc[2]={},gsrc[6]={},lambda[2]={},macc[6]={},mdrag[6]={};
    auto run=[&](double C,double drag=1.0) {
        buildEquationTerms(1,stride,rl,rg,mu,1.8e-5,floor,
            1.,drag,1.,0.,0.,1.,d,0,.072,1.,C,0.,0.,g,alpha,um,ug,ul,grad,gp,
            rm,rp,bg,mm,drift,stress,asrc,gsrc,lambda,macc,mdrag);
    };
    for(double C:{0.,.1,.5,1.}) for(double a:{1e-9,1e-6,.001,.05,.5,.95,.99998}) {
        alpha[0]=a; const double b=1-a;
        ug[4]=.3; ul[4]=-.04; um[4]=a*ug[4]+b*ul[4]; gp[4]=321.;
        run(C);
        const double mg=a*rg,ml=b*rl,k=C*a*rl,det=mg*ml+k*(mg+ml);
        const double slip=ug[4]-ul[4],re=rl*d*abs(slip)/mu;
        const double cdre=re<1000?24*(1+.15*pow(re,.687)):.44*re;
        const double kd=a*.75*cdre*mu/(d*d);
        // Independent direct inversion of the dimensional matrix including gravity.
        const double Rg=-a*gp[4]-kd*slip+mg*g;
        const double Rl=-b*gp[4]+kd*slip+ml*g;
        const double ag=((ml+k)*Rg+k*Rl)/det,al=(k*Rg+(mg+k)*Rl)/det;
        const double am=a*ag+b*al;
        near(bg[0],((ml+k)*a+k*b)/det);
        near(1/rp[0],(a*((ml+k)*a+k*b)+b*(k*a+(mg+k)*b))/det);
        near(gsrc[4]-lambda[0]*ug[4],ag);
        near(-gp[4]/rp[0]+g+macc[4],am);
        near(macc[4],mdrag[4]);
        near(drift[16],a*b*slip*slip);
        // Check transformed stress contributions against matrix inverse.
        if(a>=floor) {
          double dsG[6]={},dsL[6]={},dsB[6]={},source[6]={},force[6]={};
          dsG[0]=a*4.; dsL[0]=b*7.; dsB[0]=2.;
          addGasStress(1,floor,rl,rg,C,alpha,dsG,dsL,source);
          addMixtureStressCorrection(1,stride,1.,rl,rg,floor,C,alpha,rp,dsG,dsL,dsB,force);
          const double sg=((ml+k)*dsG[0]+k*dsL[0])/det;
          const double sl=(k*dsG[0]+(mg+k)*dsL[0])/det;
          near(source[0],sg);
          near(force[0]+dsB[0]/rp[0],a*sg+b*sl);
        }
        // Drag-only zero-dimensional total momentum identity.
        gp[4]=0.; run(C);
        const double dragG=gsrc[4]-lambda[0]*ug[4]-g;
        const double dragL=(macc[4]-a*dragG)/b;
        assert(abs(mg*dragG+ml*dragL)/(1.+abs(mg*dragG)+abs(ml*dragL))<1e-8);
        run(C,0.); near(lambda[0],0.); near(macc[4],0.);
    }
    // Numerically absent phase: no 0/0, no infinite pressure mobility.
    for(double C:{0.,.5}) for(double a:{0.,1.}) {
        alpha[0]=a; ug[4]=ul[4]=um[4]=.3;
        run(C); assert(isfinite(lambda[0]) && isfinite(bg[0]) && rp[0]>0);
        near(macc[4],0.);
        if(a==0.) near(rp[0],rl);
    }
    // Isolate the case's IMEX BDF1 split at a frozen physical drag coefficient.
    // This split is first-order accurate, not exactly momentum conserving.
    const double a=.05,b=1-a,C=.5,Kd=10.,mg=a*rg,ml=b*rl,k=C*a*rl;
    const double Q=b*rg+C*(mg+ml),lg=Kd/(a*Q),lm=a*lg*(1-rg/rl);
    const double tau=(mg*ml/(mg+ml)+k)/Kd;
    auto relaxation=[&](int n){
        const double dt=1./n;
        double gas=.3,mix=a*gas;
        for(int i=0;i<n;++i){
            const double gNext=(gas+dt*lg*mix)/(1+dt*lg);
            const double mNext=mix-dt*lm*(gas-mix);
            gas=gNext;mix=mNext;
        }
        const double liquid=(mix-a*gas)/b;
        const double exact=.3*exp(-1./tau);
        return std::make_pair(abs(gas-liquid-exact),abs(mg*gas+ml*liquid-mg*.3));
    };
    auto coarse=relaxation(100),fine=relaxation(200);
    assert(fine.first<.55*coarse.first && fine.second<.55*coarse.second);
    cout << "28 phase-matrix/pressure/drag checks, stress inverse, endpoint checks passed\n";
    cout << "BDF1 IMEX slip error " << coarse.first << " -> " << fine.first
         << "; momentum error " << coarse.second << " -> " << fine.second << "\n";
}
'''
with tempfile.TemporaryDirectory() as td:
    path=Path(td)
    (path/'test.cpp').write_text(cpp)
    subprocess.run(['g++','-std=c++17','-O2',str(path/'test.cpp'),'-o',str(path/'test')],check=True)
    subprocess.run([str(path/'test')],check=True)
