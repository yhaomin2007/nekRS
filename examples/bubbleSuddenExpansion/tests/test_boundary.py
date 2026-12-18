#!/usr/bin/env python3
"""Exercise the actual user BC as C++ without NekRS."""
from pathlib import Path
import subprocess,tempfile
s=(Path(__file__).resolve().parents[1]/"bubbleSuddenExpansionBoundary.oudf").read_text()
cpp=r'''
#include <cmath>
#include <string>
#include <cassert>
#include <iostream>
using namespace std;
using dfloat=double;
constexpr double p_ALPHA_INLET=.12,p_UG_INLET=2.5,p_UL_INLET=1.57/.88,p_K_INLET=.012,p_TAU_INLET=.0175;
struct bcData { int id=1,idxVol=0; double usrwrk[1]={1.};
    double uxFluid=0,uyFluid=0,uzFluid=0,pFluid=0,sScalar=0; };
string field;
bool isField(const char* x){return field==x;}
'''+s+r'''
void near(double a,double b){assert(abs(a-b)<1e-12);}
int main(){
    bcData bc;
    field="fluid velocity";udfDirichlet(&bc);near(bc.uzFluid,1.87);
    field="scalar ugz";udfDirichlet(&bc);near(bc.sScalar,2.5);
    field="scalar alpha";udfDirichlet(&bc);near(bc.sScalar,.12);
    field="scalar k";udfDirichlet(&bc);near(bc.sScalar,.012);
    field="scalar tau";udfDirichlet(&bc);near(bc.sScalar,.0175);
    bc.usrwrk[0]=0;
    field="fluid velocity";udfDirichlet(&bc);near(bc.uzFluid,0.);
    field="scalar ugz";udfDirichlet(&bc);near(bc.sScalar,0.);
    field="scalar tau";udfDirichlet(&bc);near(bc.sScalar,0.);
    bc.id=3;bc.usrwrk[0]=1;
    field="fluid velocity";udfDirichlet(&bc);near(bc.uzFluid,0.);
    field="scalar ugz";udfDirichlet(&bc);near(bc.sScalar,0.);
    field="scalar k";udfDirichlet(&bc);near(bc.sScalar,0.);
    field="scalar tau";udfDirichlet(&bc);near(bc.sScalar,0.);
    cout<<"PASS phase-consistent inlet, wall/rim precedence, k/tau boundary values\n";
}
'''
with tempfile.TemporaryDirectory() as t:
    p=Path(t)/"test.cpp";p.write_text(cpp)
    subprocess.run(["g++","-std=c++17",str(p),"-o",str(Path(t)/"test")],check=True)
    subprocess.run([str(Path(t)/"test")],check=True)
