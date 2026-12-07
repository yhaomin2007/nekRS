"""Check production Method2 P-LD against physical phase-force balances."""
from pathlib import Path
import re,subprocess,tempfile
case=Path(__file__).resolve().parents[1]
eq=(case/'bubbleColumn2Equations.okl').read_text()
def extract(name):
 s=eq[eq.index('@kernel void '+name+'('):].split('@kernel',2)[1]
 s=s.replace('@ restrict ','')
 return re.sub(r';\s*@tile\(p_blockSize,\s*@outer,\s*@inner\)','',s)
cpp=r'''
#include <cassert>
#include <cmath>
#include <algorithm>
#include <initializer_list>
using dfloat=double;using dlong=int;
bool near(double a,double b){return std::abs(a-b)<1e-11*(1+std::abs(a)+std::abs(b));}
'''+extract('addLaminarDispersion')+extract('buildMixtureForce')+r'''
int main(){
 constexpr int N=8,O=11;
 const double rl=998.2,mu=.001,d=.003,cd=4.545;
 const double raw[O]={-.2,0,1e-12,.016667,.25,.95,1,1.2};
 double a[O],ug[3*O],ul[3*O],grad[3*O],g[3*O],m[3*O],drift[3*O]={},force[3*O];
 std::copy(raw,raw+O,a);
 for(double rg:{1.2,100.,998.2})for(double cvm:{0.,.001,.5})
 for(double scale:{0.,1e-10,.3,1.})for(double cdis:{0.,cd}){
  for(int c=0;c<3;++c)for(int n=0;n<O;++n){
   ul[n+c*O]=.02*(c+1);ug[n+c*O]=ul[n+c*O]+scale*(c+1);
   grad[n+c*O]=.4*(c-1);g[n+c*O]=.123;m[n+c*O]=-.456;
  }
  addLaminarDispersion(N,O,rl,rg,mu,d,cvm,cdis,a,ug,ul,grad,g,m);
  buildMixtureForce(N,O,1e-6,1.,0.,0.,-9.81,a,drift,m,force);
  for(int n=0;n<N;++n){
   double ac=std::max(0.,std::min(1.,a[n])),beta=1-ac,speed=0;
   for(int c=0;c<3;++c)speed+=std::pow(ug[n+c*O]-ul[n+c*O],2);
   speed=std::sqrt(speed);
   double re=rl*d*speed/mu;
   // Independent physical-volume force: form Cd directly away from zero slip.
   double CD=speed==0?0:(re<1000?24/re*(1+.15*std::pow(re,.687)):.44);
   double pressure=.75*cdis*rl*CD*speed*speed*(1-1.166*ac+.5*ac*ac);
   for(int c=0;c<3;++c){int id=n+c*O;
    double F=-pressure*ac*beta*grad[id];
    double dg=g[id]-.123,dm=m[id]+.456;
    assert(std::isfinite(dg) && std::isfinite(dm));
    assert(near(dg,-pressure*beta*grad[id]/(rg+cvm*rl)));
    assert(near(ac*(rg+cvm*rl)*dg,F));
    assert(near(dm,F/rg-F/rl));
    // Actual UM assembly must retain the LD increment alongside gravity.
    assert(near(force[id],-.456+dm+(c==2?-9.81:0)));
    if(ac>0 && beta>0 && cvm==0){
     double liquidAcceleration=(dm-ac*dg)/beta;
     assert(near(beta*rl*liquidAcceleration,-F));
    }
    if(rg==rl)assert(near(dm,0)); // mass/volume averages coincide
    if(speed==0 || cdis==0 || beta==0)assert(g[id]==.123 && m[id]==-.456);
   }
  }
  for(int c=0;c<3;++c)for(int n=N;n<O;++n){assert(g[n+c*O]==.123);assert(m[n+c*O]==-.456);}
 }
 // Force points down grad(alpha), independently of slip direction.
 for(int n=0;n<N;++n){a[n]=.05;ug[n]=.3;ul[n]=0;ug[n+O]=ug[n+2*O]=ul[n+O]=ul[n+2*O]=0;
  grad[n]=1;grad[n+O]=grad[n+2*O]=0;}
 std::fill(g,g+3*O,0);std::fill(m,m+3*O,0);
 addLaminarDispersion(N,O,rl,1.2,mu,d,0,cd,a,ug,ul,grad,g,m);
 for(int n=0;n<N;++n){assert(g[n]<0 && m[n]<0);assert(g[n+O]==0 && g[n+2*O]==0);}
}
'''
with tempfile.TemporaryDirectory() as t:
 p=Path(t)/'check.cpp';p.write_text(cpp)
 subprocess.run(['g++','-std=c++17','-Wall','-Wextra','-Werror','-Wno-unused-parameter',str(p),'-o',str(p.with_suffix(''))],check=True)
 subprocess.run([str(p.with_suffix(''))],check=True)
h=(case/'bubbleColumn2Terms.hpp').read_text();udf=(case/'bubbleColumn2.udf').read_text();par=(case/'bubbleColumn2.par').read_text()
pointwise=h.split('inline void evaluatePointwiseTerms()')[1].split('inline void evaluateNativeAlphaAdvection')[0]
assert pointwise.count('addLaminarDispersionKernel(')==1
assert pointwise.index('buildEquationTermsKernel(')<pointwise.index('addLaminarDispersionKernel(')
assert pointwise.index('opSEM::strongGrad(mesh, offset, alpha, o_gradAlphaLD)')<pointwise.index('addLaminarDispersionKernel(')
ld=pointwise.split('if (p.laminarDispersionEnabled)')[1].split('evaluateGasCubatureTransport')[0]
assert 'virtualMassRampFactor(nrs->tstep)' in ld
assert 'o_ugSource, o_mixtureInterphaseAcceleration' in ld
assert 'o_mixtureDragSource' not in ld and 'o_alphaSource' not in ld
assert 'laminardispersionenabled' in udf and 'laminardispersioncoefficient' in udf
assert 'laminarDispersionEnabled = 1' in par and 'laminarDispersionCoefficient = 4.545' in par
assert 'virtualMassEnabled = 0' in par
print('Production P-LD: physical force/phase reaction and volume UM balance, both SN Re branches, VM inertia/ramp routing, sign, alpha endpoints/clamping, zero slip/coefficient, unequal/equal density and padding passed.')

# Optional real OKL execution: covers OCCA's variadic launch ABI as well as math.
import os
occa=Path(os.environ.get('OCCA_DIR',case.parents[1]/'3rd_party/occa'))
if (occa/'lib/libocca.so').exists():
 code=r'''
#include <occa.hpp>
#include <cassert>
#include <cmath>
int main(int argc,char**argv){
 assert(argc==2);occa::device d;d.setup(std::string("{mode:'Serial'}"));occa::properties p;
 p["defines/dfloat"]="double";p["defines/dlong"]="int";p["defines/p_blockSize"]=256;
 p["headers"].asArray();p["headers"]+="#include <math.h>";
 auto k=d.buildKernel(argv[1],"addLaminarDispersion",p);
 double a[1]={.02},g[3]={0,0,.3},l[3]={},grad[3]={1,2,3},gas[3]={},mix[3]={};
 auto A=d.malloc<double>(1,a),G=d.malloc<double>(3,g),L=d.malloc<double>(3,l),
      GA=d.malloc<double>(3,grad),S=d.malloc<double>(3,gas),M=d.malloc<double>(3,mix);
 k(1,1,998.2,1.2,.001,.003,.5,4.545,A,G,L,GA,S,M);
 S.copyTo(gas);M.copyTo(mix);
 double re=998.2*.003*.3/.001,cd=24/re*(1+.15*std::pow(re,.687));
 double pressure=.75*cd*4.545*998.2*.3*.3*(1-.02)*(1-1.166*.02+.5*.02*.02);
 for(int c=0;c<3;++c){
  double F=-pressure*.02*grad[c];
  assert(std::abs(gas[c]-F/(.02*(1.2+.5*998.2)))<1e-12);
  assert(std::abs(mix[c]-F*(1/1.2-1/998.2))<1e-12);
 }
}
'''
 with tempfile.TemporaryDirectory() as t:
  p=Path(t);(p/'occa.cpp').write_text(code)
  subprocess.run(['g++','-std=c++17',str(p/'occa.cpp'),'-I'+str(occa/'include'),'-L'+str(occa/'lib'),'-Wl,-rpath,'+str(occa/'lib'),'-locca','-o',str(p/'occa')],check=True)
  subprocess.run([str(p/'occa'),str(case/'bubbleColumn2Equations.okl')],check=True,env=dict(os.environ,OCCA_CACHE_DIR=str(p/'cache')))
  with (p/'equations.cu').open('w') as out:
   subprocess.run([str(occa/'bin/occa'),'translate','-m','CUDA','-D','p_blockSize=256','-D','dfloat=double','-D','dlong=int',str(case/'bubbleColumn2Equations.okl')],stdout=out,check=True)
 print('Actual P-LD OKL executed with OCCA Serial; full equations translated for CUDA.')
else:
 print('OCCA runtime/translation checks skipped: set OCCA_DIR to a built checkout.')
