"""Compile actual boundary function and check inlet/wall agreement at rim."""
from pathlib import Path
import subprocess
import tempfile
root=Path(__file__).resolve().parents[1]
source=(root/'bubbleColumn2Boundary.oudf').read_text()
pre='''#include <cmath>
#include <cstring>
#include <cassert>
using dfloat=double;
#define p_ALPHA_INLET .016667
#define p_ALPHA_INLET_RAMP_TIME .05
#define p_RHO_LIQUID 998.2
#define p_RHO_GAS 1.2
#define p_UG_INLET .3
struct bcData { const char *fieldName; int id,idxVol; double *usrwrk;
 double time,uxFluid,uyFluid,uzFluid,nx,ny,nz,pFluid,sScalar; };
#define isField(name) (!strcmp(bc->fieldName,name))
'''
main='''int main() {
 double mask[2]={0,1}; bcData b{}; b.time=1.;b.usrwrk=mask;
 for(const char *field: {"scalar ugz", "fluid velocity"}) {
   b.fieldName=field;b.idxVol=0;b.id=1;udfDirichlet(&b);
   double inlet=(!strcmp(field,"scalar ugz"))?b.sScalar:b.uzFluid;
   b.id=3;udfDirichlet(&b);
   double wall=(!strcmp(field,"scalar ugz"))?b.sScalar:b.uzFluid;
   assert(inlet==0 && wall==inlet);
   b.id=1;b.idxVol=1;udfDirichlet(&b);
   double interior=(!strcmp(field,"scalar ugz"))?b.sScalar:b.uzFluid;
   double expected=(!strcmp(field,"scalar ugz"))?p_UG_INLET:
     p_ALPHA_INLET*p_UG_INLET;
   assert(std::abs(interior-expected)<1e-14);
 }
 b.fieldName="scalar alpha";b.id=1;b.idxVol=0;udfDirichlet(&b);
 assert(b.sScalar==p_ALPHA_INLET);
}
'''
with tempfile.TemporaryDirectory() as t:
 p=Path(t);(p/'test.cpp').write_text('#include <initializer_list>\n'+pre+source+main)
 subprocess.run(['g++','-std=c++17',str(p/'test.cpp'),'-o',str(p/'test')],check=True)
 subprocess.run([str(p/'test')],check=True)
print('Actual boundary function: inlet and wall agree at rim for UG and mixture; inlet interior and alpha values preserved.')
