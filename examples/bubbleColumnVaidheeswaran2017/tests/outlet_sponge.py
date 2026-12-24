"""Check the actual outlet-ramp OKL kernel in serial and its case wiring."""
from pathlib import Path
import configparser
import re
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
prefix = "bubbleColumnVaidheeswaran2017"
par = configparser.ConfigParser(interpolation=None)
par.read_string("[global]\n" + (root / (prefix+".par")).read_text())
case = par["CASEDATA"]
assert case.getfloat("zRampBottom") == 0.58
assert case.getfloat("zRampTop") == 0.59
assert case.getfloat("outletDampingFactor") == 100
assert case.getfloat("alphaRampBottom") == 0.58
assert case.getfloat("alphaRampTop") == 0.59
assert case.getfloat("alphaDampingFactor") == 100
assert par["SCALAR ALPHA"].getfloat("diffusionCoeff") == 1e-5
udf = (root / (prefix+".udf")).read_text()
for key in ("alphaRampBottom", "alphaRampTop", "alphaDampingFactor"):
    assert f'"{key.lower()}", p.{key}' in udf
assert "p.alphaRampBottom = p.zRampBottom;" in udf
assert "p.alphaRampTop = p.zRampTop;" in udf
assert "dfloat alphaDampingFactor = 1.0;" in (root / (prefix+"Terms.hpp")).read_text()
terms = (root / (prefix+"Terms.hpp")).read_text()
# Physical VM stress subtraction precedes both numerical sponges.
begin = terms.index("  buildMixtureStressCorrectionKernel(mesh->Nlocal")
ramp = terms.index("  buildOutletRampFactorKernel(mesh->Nlocal", begin)
end = terms.index("  // Lag eta", ramp)
assert begin < ramp < end
block = terms[ramp:end]
assert block.count("buildOutletRampFactorKernel(") == 2
assert "o_outletRampFactor, o_muM" in block
assert "auto alphaDiffusion = nrs->scalar->o_diffusionCoeff" in block
assert "alphaDiffusion.copyFrom(o_scalarDiffusionBase, mesh->Nlocal, 0, 0)" in block
assert block.index("p.outletDampingFactor") < block.index("p.alphaDampingFactor")
# Actual gas balance diagnostic uses the live variable coefficient.
assert 'auto alphaDiffusion = nrs->scalar->o_diffusionCoeff("alpha");' in terms[terms.index("inline ValidationState computeValidationState"):]
src = (root / (prefix+"Equations.okl")).read_text()
src = src[src.index("@kernel void buildOutletRampFactor"):src.index("@kernel void buildEquationTerms")]
src = re.sub(r"; @tile\(p_blockSize, @outer, @inner\)", "", src.replace("@kernel ", "").replace("@ restrict ", ""))
cpp = r'''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <string>
using dfloat=double; using dlong=long long;
''' + src + r'''
// Execute the actual host wiring with a minimal serial mock of device APIs.
// Offsets are padded to catch accidental writes into neighboring fields.
constexpr int N=7, offset=9;
struct Mem {
  double *v;
  void copyFrom(Mem source, int n, int dst, int src) {
    std::copy_n(source.v+src,n,v+dst);
  }
};
struct LinAlg {
  void axmy(int n,double a,Mem x,Mem y) {
    for(int i=0;i<n;++i) y.v[i]*=a*x.v[i];
  }
} linAlg;
struct Platform { LinAlg *linAlg; } platformData{&linAlg};
Platform *platform=&platformData;
struct Mesh { int Nlocal; Mem o_z; };
struct Scalar {
  double field[4][offset]{};
  Mem o_diffusionCoeff(const char* name) {
    const std::string s(name);
    int i=s=="alpha"?0:s=="ugx"?1:s=="ugy"?2:3;
    return {field[i]};
  }
} scalar;
struct Nrs { Scalar *scalar; } nrsData{&scalar};
Nrs *nrs=&nrsData;
struct Parameters {
  double zRampBottom=.58, zRampTop=.59, outletDampingFactor=100;
  double alphaRampBottom=.58, alphaRampTop=.59, alphaDampingFactor=100;
} p;
double base[4*offset], mu[offset], fRamp[offset];
Mem o_scalarDiffusionBase{base}, o_muM{mu}, o_outletRampFactor{fRamp};
void buildOutletRampFactorKernel(int n,double zb,double zt,double f,Mem z,Mem ramp) {
  buildOutletRampFactor(n,zb,zt,f,z.v,ramp.v);
}
void applySponges(Mesh *mesh) {
''' + block + r'''
}
void near(double a,double b) {
  assert(std::abs(a-b)<1e-10);
}
void testWiring() {
  double z[offset]={0.,.29,.3,.4,.58,.585,.6,9.,9.};
  Mesh mesh{N,{z}};
  for(int i=0;i<4;++i)
    for(int n=0;n<offset;++n) {
      base[i*offset+n]=(i+1)*1e-5;
      scalar.field[i][n]=-9.;
    }
  for(int r=0;r<2;++r) { // Restore rather than compound, even on repeated call.
    std::fill_n(mu,offset,1e-3);
    applySponges(&mesh);
    for(int i=0;i<4;++i) {
      near(scalar.field[i][0],(i+1)*1e-5);
      near(scalar.field[i][2],(i+1)*1e-5);
      near(scalar.field[i][5],(i+1)*1e-5*50.5);
      near(scalar.field[i][6],(i+1)*1e-5*100);
      assert(scalar.field[i][7]==-9. && scalar.field[i][8]==-9.);
    }
    near(mu[6],.1);
  }
  // Earlier alpha ramp does not affect the UM and UG sponges.
  p.alphaRampBottom=.28; p.alphaRampTop=.30;
  std::fill_n(mu,offset,1e-3);
  applySponges(&mesh);
  near(scalar.field[0][1],5.05e-4);
  near(scalar.field[0][2],1e-3);
  near(scalar.field[1][2],2e-5);
  near(mu[2],1e-3);
  // Disable either coefficient independently.
  p.alphaDampingFactor=1.;
  std::fill_n(mu,offset,1e-3);
  applySponges(&mesh);
  near(scalar.field[0][6],1e-5);
  near(scalar.field[1][6],2e-3);
  p.alphaDampingFactor=100.;
  p.outletDampingFactor=1.;
  std::fill_n(mu,offset,1e-3);
  applySponges(&mesh);
  near(scalar.field[0][6],1e-3);
  near(scalar.field[1][6],2e-5);
  near(mu[6],1e-3);
  // Zero base alpha coefficient remains zero, including the plateau.
  std::fill_n(base,offset,0.);
  std::fill_n(mu,offset,1e-3);
  applySponges(&mesh);
  for(int n=0;n<N;++n) near(scalar.field[0][n],0.);
}
int main() {
  testWiring();
  double z[]={0.,.57999,.58,.5825,.585,.5875,.59,.595,.60,.61};
  double f[12]={};
  f[10]=f[11]=-9.;
  double expected[]={1.,1.,1.,16.46875,50.5,84.53125,100.,100.,100.,100.};
  buildOutletRampFactor(10,.58,.59,100.,z,f);
  for(int i=0;i<10;++i) {
    assert(std::abs(f[i]-expected[i])<1e-9);
    if(i) assert(f[i]>=f[i-1]);
  }
  assert(f[10]==-9. && f[11]==-9.);
  buildOutletRampFactor(10,.58,.59,1.,z,f);
  for(int i=0;i<10;++i) assert(f[i]==1.);
  // Smoothstep derivative tends to zero at both ends.
  double endpoints[]={.58,.58000001,.58999999,.59}, v[4];
  buildOutletRampFactor(4,.58,.59,100.,endpoints,v);
  assert(std::abs(v[1]-v[0])<1e-8);
  assert(std::abs(v[3]-v[2])<1e-8);
  std::cout<<"PASS outlet ramp endpoints, monotonicity, plateau, disable and padding\n";
}
'''
with tempfile.TemporaryDirectory() as tmp:
    p = Path(tmp)
    (p/"test.cpp").write_text(cpp)
    subprocess.run(["g++","-std=c++17","-O2",str(p/"test.cpp"),"-o",str(p/"test")], check=True)
    subprocess.run([str(p/"test")],check=True)
print("PASS case wiring: independent alpha and UM/UG sponges, repeat-call reset, disable, zero baseline, padded offsets")
