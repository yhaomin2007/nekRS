"""Exercise fresh-domain initialization and the actual smooth-alpha-inlet boundary code."""
from pathlib import Path
import subprocess,tempfile
case=Path(__file__).resolve().parents[1]
h=(case/'bubbleColumn2Terms.hpp').read_text();u=(case/'bubbleColumn2.udf').read_text()
a=h.index('inline void initializeEmptyColumn()');b=h.index('inline void initializeHistory()',a)
initializer=h[a:b]
bc=(case/'bubbleColumn2Boundary.oudf').read_text()
cpp=r'''
#include <cassert>
#include <cmath>
#include <cstring>
#include <algorithm>
#include <initializer_list>
using dlong=int;using dfloat=double;
constexpr int N=3,O=5;
double scalars[4][O],velocity[3*O],pressure[O];
struct Mem {double* p;};
struct Mesh {int Nlocal=N;} mesh;
struct Scalar {Mem o_solution(const char* name){
 const char* names[]={"alpha","ugx","ugy","ugz"};
 for(int i=0;i<4;++i)if(!strcmp(name,names[i]))return {scalars[i]};
 assert(false);return {nullptr};
}} scalar;
struct Fluid {Mem o_U{velocity},o_P{pressure};} fluid;
struct Nrs {int fieldOffset=O;Mesh* meshV=&mesh;Scalar* scalar=&::scalar;Fluid* fluid=&::fluid;} app;auto nrs=&app;
struct LA {void fill(int n,double value,Mem m){std::fill(m.p,m.p+n,value);}} la;
struct Platform {LA* linAlg=&la;} env;auto platform=&env;
struct Parameters {double ugInitial=0;} p;
#define p_ALPHA_INLET .016667
#ifndef p_ALPHA_INLET_RAMP_TIME
#define p_ALPHA_INLET_RAMP_TIME .05
#endif
#define p_UG_INLET .3
struct bcData {const char* fieldName;int id,idxVol;double* usrwrk;double time;
 double uxFluid,uyFluid,uzFluid,nx,ny,nz,pFluid,sScalar;};
#define isField(name) (!strcmp(bc->fieldName,name))
'''+initializer+bc+r'''
int main(){
 for(auto &s:scalars)std::fill(s,s+O,123);
 std::fill(velocity,velocity+3*O,456);std::fill(pressure,pressure+O,789);
 for(double speed:{0.,.3,-.2}){
 p.ugInitial=speed;initializeEmptyColumn();
 for(int c=0;c<4;++c){auto &s=scalars[c];for(int n=0;n<N;++n)assert(s[n]==(c==3?speed:0));for(int n=N;n<O;++n)assert(s[n]==123);}
 }
 for(double v:velocity)assert(v==0);
 for(int n=0;n<N;++n)assert(pressure[n]==0);
 for(int n=N;n<O;++n)assert(pressure[n]==789);
 double mask[]={1,0};bcData b{};b.usrwrk=mask;b.id=1;
 for(double t:{-1.,0.,1e-5,.0125,.025,.0375,.05,.5})for(int idx:{0,1}){
  b.time=t;b.idxVol=idx;
  double x=p_ALPHA_INLET_RAMP_TIME>0?std::max(0.,std::min(1.,t/p_ALPHA_INLET_RAMP_TIME)):1.;
  double fraction=x*x*(3-2*x);
  b.fieldName="scalar alpha";udfDirichlet(&b);assert(std::abs(b.sScalar-p_ALPHA_INLET*fraction)<1e-15);
  b.fieldName="scalar ugz";udfDirichlet(&b);double gas=b.sScalar;assert(gas==mask[idx]*p_UG_INLET);
  for(const char* name:{"scalar ugx","scalar ugy"}){b.fieldName=name;udfDirichlet(&b);assert(b.sScalar==0);}
  b.fieldName="fluid velocity";udfDirichlet(&b);assert(b.uxFluid==0 && b.uyFluid==0);
  assert(std::abs(b.uzFluid-p_ALPHA_INLET*fraction*gas)<1e-15); // zero reconstructed inlet UL
 }
 b.id=3;b.idxVol=1;b.fieldName="scalar ugz";udfDirichlet(&b);assert(b.sScalar==0);
 b.fieldName="fluid velocity";udfDirichlet(&b);assert(b.uxFluid==0 && b.uyFluid==0 && b.uzFluid==0);
}
'''
with tempfile.TemporaryDirectory() as t:
 p=Path(t)/'init.cpp';p.write_text(cpp)
 for duration in (0,.05):
  subprocess.run(['g++','-std=c++17','-Wall','-Wextra','-Werror',f'-Dp_ALPHA_INLET_RAMP_TIME={duration}',str(p),'-o',str(p.with_suffix(''))],check=True)
  subprocess.run([str(p.with_suffix(''))],check=True)
start=u.index('  if (platform->options.getArgs("RESTART FILE NAME").empty())')
block=u[start:u.index('  bubbleColumn2::initializeHistory()',start)]
assert block.count('bubbleColumn2::initializeEmptyColumn();')==1
assert u.count('initializeEmptyColumn();')==1
for text in (h,u,(case/'bubbleColumn2.par').read_text()):
 for old in ('initializePlumeKernel','initialPlumeHeight','initialPlumeThickness'):
  assert old not in text,old
assert u.index('p.ugInitial = p.ugInlet')<u.index('"gasinitialvelocity", p.ugInitial')
assert 'std::isfinite(p.ugInitial)' in u
assert 'gasInitialVelocity = 0.3' in (case/'bubbleColumn2.par').read_text()
assert '#include "bubbleColumn2Boundary.oudf"' in (case/'bubbleColumn2.oudf').read_text()
print('Actual empty-column initializer and ramped inlet passed: zero alpha/UM/pressure, uniform configurable UGz, smooth alpha/UM ramp or zero-duration step, constant UG and zero liquid inlet velocity, wall-rim precedence, strides and restart guard.')
