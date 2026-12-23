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
terms = (root / (prefix+"Terms.hpp")).read_text()
# Physical stress subtraction uses original viscosity, and scalar zero is
# explicitly excluded from the sponge (but restored to its baseline).
begin = terms.index("  buildMixtureStressCorrectionKernel(mesh->Nlocal")
ramp = terms.index("  buildOutletRampFactorKernel(mesh->Nlocal", begin)
end = terms.index("  // Lag eta", ramp)
assert begin < ramp < end
block = terms[ramp:end]
assert "o_outletRampFactor, o_muM" in block
assert 'const char *scalarNames[4] = {"alpha", "ugx", "ugy", "ugz"}' in block
assert "diffusion.copyFrom(o_scalarDiffusionBase" in block
assert "if (i > 0)" in block
assert block.index("diffusion.copyFrom") < block.index("if (i > 0)") < block.index("o_outletRampFactor, diffusion")
src = (root / (prefix+"Equations.okl")).read_text()
src = src[src.index("@kernel void buildOutletRampFactor"):src.index("@kernel void buildEquationTerms")]
src = re.sub(r"; @tile\(p_blockSize, @outer, @inner\)", "", src.replace("@kernel ", "").replace("@ restrict ", ""))
cpp = r'''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
using dfloat=double; using dlong=long long;
''' + src + r'''
int main() {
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
print("PASS case wiring: implicit UM/UG only; alpha restored but not ramped")
