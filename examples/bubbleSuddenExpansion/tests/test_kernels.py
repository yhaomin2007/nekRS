#!/usr/bin/env python3
"""Compile the actual OKL point kernels as serial C++ and verify their math."""
from pathlib import Path
import re, subprocess, tempfile
root=Path(__file__).resolve().parents[1]
code="\n".join((root/f).read_text() for f in ["bubbleSuddenExpansionEquations.okl","bubbleSuddenExpansionTurbulence.okl"])
code=code.replace("@kernel ","").replace("@ restrict ","")
code=re.sub(r";\s*@tile\(p_blockSize,\s*@outer,\s*@inner\)", "",code)
cpp=r'''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
using namespace std;
using dfloat=double; using dlong=long long;
'''+code+r'''
void near(double a,double b) {
    if (!isfinite(a)||abs(a-b)>1e-10*max(1.,abs(b))) {
        cerr<<a<<" != "<<b<<"\n";abort();
    }
}
int main() {
    constexpr double rl=998.2,rg=1.2,af=1e-6,nu=.001/rl,K=.012,T=.0175;
    const int n=1,o=2;
    double alpha[2]={},k[2]={K},tau[2]={T},ga[6]={.5,0,-.2,0,1.5},
           ul[6]={0,0,0,0,1.8},gu[18]={},gk[6]={},gt[6]={},grt[6]={},
           nut[2]={},dk[2]={},dt[2]={},sk[2]={},st[2]={},yk[2]={},yt[2]={},
           g[6]={},m[6]={},mag[2]={};
    // Three independent force components, multiple void fractions and Cvm.
    for(double a:{1e-5,.01,.12,.6,.98}) for(double C:{0.,.1,.5,1.}) {
        alpha[0]=a;
        for(auto& x:g)x=0;for(auto& x:m)x=0;
        const double b=1-a,mg=a*rg,ml=b*rl,vm=C*a*rl,D=mg*ml+vm*(mg+ml);
        addTurbulentDispersion(n,o,rl,rg,C,2.,af,alpha,k,ga,g,m,mag);
        double f2=0;
        for(int i=0;i<3;i++){
            const double F=-2*rl*K*ga[i*o];
            const double ag=((ml+vm)*F-vm*F)/D;
            const double al=(vm*F-(mg+vm)*F)/D;
            near(g[i*o],ag); near(m[i*o],a*ag+b*al);
            near(mg*ag+ml*al,0.); f2+=F*F;
        }
        near(mag[0],sqrt(f2));
        addTurbulentDispersion(n,o,rl,rg,C,0.,af,alpha,k,ga,g,m,mag);
        near(mag[0],0.);
    }
    for(double a:{0.,1.,1e-12,1.-1e-12}) {
        alpha[0]=a; for(auto& x:g)x=0;for(auto& x:m)x=0;
        addTurbulentDispersion(n,o,rl,rg,.5,2.,af,alpha,k,ga,g,m,mag);
        assert(isfinite(g[0])&&isfinite(m[0]));
        if(a==0||a==1) near(mag[0],0.);
    }
    // Pure shear production with the same closure constants as the native
    // KTAU variant; no phase-volume gradient or scalar gradients.
    alpha[0]=.12; gu[2*o]=10.;
    liquidKTau(n,o,1,nu,af,alpha,k,tau,ul,gu,ga,gk,gt,grt,nut,dk,dt,sk,st,yk,yt);
    near(nut[0],K*T); near(dk[0],nu+.6*K*T); near(dt[0],nu+.5*K*T);
    near(sk[0],K*T*100.);near(yk[0],.09/(T+1e-8));
    near(st[0],.0708);near(yt[0],.52*T*100.);
    // Verify liquid advection and normalized volume-weighted diffusion term.
    gk[4]=3.;gt[4]=.01;
    liquidKTau(n,o,0,nu,af,alpha,k,tau,ul,gu,ga,gk,gt,grt,nut,dk,dt,sk,st,yk,yt);
    near(nut[0],0);near(sk[0],-(1.8+nu*1.5/.88)*3);
    near(st[0],-(1.8+nu*1.5/.88)*.01);near(yk[0],0);near(yt[0],0);
    // Turbulent liquid stress and the native implicit base stress.
    double rhoP[2]={1000},gg[18]={},gm[18]={},ls[18]={},bs[18]={};
    double nt[2]={K*T};gm[2*o]=4;
    buildMixtureStressCorrection(n,o,rl,rg,.001,1.8e-5,alpha,rhoP,nt,k,1,gu,gg,gm,ls,bs);
    near(ls[2*o],.88*(.001+rl*K*T)*10);
    near(ls[0],-2./3*.88*rl*K);
    near(bs[2*o],1000*(.88*(nu+K*T)+.12*1.8e-5/rg)*4);
    // The full same VM transformation of stress sources as parent case.
    const double a=.12,b=.88,C=.5,mg=a*rg,ml=b*rl,vm=C*a*rl,D=mg*ml+vm*(mg+ml);
    double dsG[6]={a*3},dsL[6]={b*7},dsB[6]={2},force[6]={},source[6]={};
    addGasStress(n,af,rl,rg,C,alpha,dsG,dsL,source);
    addMixtureStressCorrection(n,o,1.,rl,rg,af,C,alpha,rhoP,dsG,dsL,dsB,force);
    const double ag=((ml+vm)*dsG[0]+vm*dsL[0])/D,al=(vm*dsG[0]+(mg+vm)*dsL[0])/D;
    near(source[0],ag);near(force[0]+dsB[0]/rhoP[0],a*ag+b*al);
    double ak[2]={-1},at[2]={-2};positiveKTau(n,ak,at);near(ak[0],0);near(at[0],0);
    cout<<"PASS TD phase-force inversion, dormant phase, KTAU shear/source split, liquid advection, turbulent stress and VM transformation\n";
}
'''
with tempfile.TemporaryDirectory() as t:
    f=Path(t)/"test.cpp"; f.write_text(cpp)
    subprocess.run(["g++","-std=c++17","-O2",str(f),"-o",str(Path(t)/"test")],check=True)
    subprocess.run([str(Path(t)/"test")],check=True)
