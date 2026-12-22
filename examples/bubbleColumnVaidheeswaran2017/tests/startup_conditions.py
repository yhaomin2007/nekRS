"""Test the actual initialization kernel, boundary UDF and ramp monitor in serial.
Requires Python 3 and a C++ compiler, not a mesh or GPU.
"""
from pathlib import Path
import configparser
import re
import subprocess
import tempfile

root = Path(__file__).resolve().parents[1]
par = configparser.ConfigParser(interpolation=None)
# NekRS admits global parameters before its first section.
par.read_string("[global]\n" + (root / "bubbleColumnVaidheeswaran2017.par").read_text())
case = par["CASEDATA"]
assert case.getint("initialConditionMode") == 1  # empty-column benchmark startup
assert case.getfloat("sharpFrontTime") >= 0
inlet_alpha = case.getfloat("superficialGasVelocity")*0.002/(0.0003*case.getfloat("gasInletVelocity"))
assert 0 <= case.getfloat("alphaInitial", fallback=inlet_alpha) <= 1

okl = (root / "bubbleColumnVaidheeswaran2017Equations.okl").read_text()
serial = okl.replace("@kernel ", "").replace("@ restrict ", "")
serial = re.sub(r"; @tile\(p_blockSize, @outer, @inner\)", "", serial)
boundary = (root / "bubbleColumnVaidheeswaran2017Boundary.oudf").read_text()
terms = (root / "bubbleColumnVaidheeswaran2017Terms.hpp").read_text()
monitor = terms[terms.index("inline dfloat inletAlphaAtTime("):
                terms.index("inline void printStabilityMonitors(")]
udf = (root / "bubbleColumnVaidheeswaran2017.udf").read_text()
assert 'kernelInfo.define("p_INITIAL_CONDITION_MODE") = bubbleColumnVaidheeswaran2017::p.initialConditionMode;' in udf
assert 'kernelInfo.define("p_SHARP_FRONT_TIME") = bubbleColumnVaidheeswaran2017::p.sharpFrontTime;' in udf
assert 'const bool freshStart = platform->options.getArgs("RESTART FILE NAME").empty();' in udf
assert "if (freshStart) {" in udf

cpp = r'''
#include <algorithm>
#include <cassert>
#include <cmath>
#include <iostream>
#include <string>
using namespace std;
using dfloat = double;
using dlong = long long;
''' + serial + r'''
struct bcData {
    int id = 1, idxVol = 0;
    double time = 0, *usrwrk = nullptr;
    double uxFluid = 0, uyFluid = 0, uzFluid = 0;
    double nx = 0, ny = 0, nz = -1, pFluid = 0, sScalar = 0;
};
static string field;
static bool isField(const char *name) { return field == name; }
struct {
    int initialConditionMode = p_INITIAL_CONDITION_MODE;
    double sharpFrontTime = p_SHARP_FRONT_TIME, alphaInlet = p_ALPHA_INLET;
} p;
''' + monitor + boundary + r'''
static void near(double a, double b) {
    if (!isfinite(a) || abs(a-b)>1e-13) {
        cerr << a << " != " << b << endl;
        abort();
    }
}
int main() {
    constexpr int mode = p_INITIAL_CONDITION_MODE, N = 5, offset = 8;
    constexpr double aIn = p_ALPHA_INLET, a0 = .025, ug0 = .17, ugIn = p_UG_INLET;
    constexpr double T = p_SHARP_FRONT_TIME;
    double z[N] = {0., .025, .05, .1, 1.}, weight[N] = {1,0,1,0,1};
    double a[N], u[N], v[N], w[N], um[3*offset], g[3*offset] = {}, qg[3*offset] = {}, ul[3*offset] = {};
    fill(um, um+3*offset, -99.);
    initializeColumn(N, offset, mode, aIn, a0, ug0, .05, .01, z, weight,
                     a,u,v,w,um);
    for (int n=0; n<N; ++n) {
        const double plume = .5*(1.-tanh((z[n]-.05)/.01));
        near(a[n], mode==0 ? aIn*plume : (mode==1 ? 0 : a0));
        near(w[n], ug0*(mode==0 ? plume : weight[n]));
        near(u[n], 0); near(v[n], 0);
        near(um[n], 0); near(um[n+offset], 0);
        near(um[n+2*offset], a[n]*w[n]);
        g[n+2*offset] = w[n];
    }
    for (int n=N; n<offset; ++n)
        for (int c=0; c<3; ++c) near(um[c*offset+n], -99.);
    buildGasFlux(N, offset, a, g, qg);
    buildLiquidVelocity(N, offset, 1.e-6, a, um, qg, ul);
    for (int n=0; n<N; ++n)
        for (int c=0; c<3; ++c) near(ul[c*offset+n], 0);

    // Check the boundary kernel at the two endpoints, intermediate times,
    // and times outside the ramp. Also verify the host diagnostic target.
    const double positiveT = T > 0 ? T : .05;
    const double fractions[] = {0.,0.,.15625,.5,.84375,1.,1.};
    const double times[] = {-positiveT,0.,.25*positiveT,.5*positiveT,
                            .75*positiveT,positiveT,10*positiveT};
    bcData bc;
    bc.usrwrk=weight;
    for (int i=0; i<7; ++i) {
        bc.time=times[i];
        const double target = aIn*(mode==1 && T>0 ? fractions[i] : 1.);
        near(inletAlphaAtTime(bc.time), target);
        for (int node : {0,1}) {
            bc.id=1; bc.idxVol=node;
            field="scalar alpha"; udfDirichlet(&bc);
            const double inletAlpha=bc.sScalar; near(inletAlpha, target);
            field="scalar ugz"; udfDirichlet(&bc);
            const double inletUg=bc.sScalar; near(inletUg,weight[node]*ugIn);
            field="fluid velocity"; udfDirichlet(&bc);
            near(bc.uzFluid, inletAlpha*inletUg);
            near(bc.uxFluid, 0); near(bc.uyFluid, 0);
            // No liquid penetration at the bottom even during the ramp.
            near((bc.uzFluid-inletAlpha*inletUg)/(1-inletAlpha), 0);
            for (const char *name : {"scalar ugx","scalar ugy"}) {
                field=name; udfDirichlet(&bc); near(bc.sScalar,0);
            }
        }
        bc.id=3;
        bc.uxFluid=bc.uyFluid=bc.uzFluid=2.;
        field="fluid velocity"; udfDirichlet(&bc);
        near(bc.uxFluid,0); near(bc.uyFluid,0); near(bc.uzFluid,0);
        field="scalar ugz"; udfDirichlet(&bc); near(bc.sScalar,0);
    }
    cout << "mode " << mode << ", sharpFrontTime=" << T
         << ": initialization, liquid rest, inlet, wall and ramp-monitor checks passed\n";
}
'''

with tempfile.TemporaryDirectory() as td:
    path = Path(td)
    source = path / "test.cpp"
    source.write_text(cpp)
    for mode, duration in ((0, .05), (1, .05), (1, 0), (1, .001), (2, .05)):
        binary = path / "test"
        subprocess.run([
            "g++", "-std=c++17", "-O2", f"-Dp_INITIAL_CONDITION_MODE={mode}",
            f"-Dp_SHARP_FRONT_TIME={duration}", "-Dp_ALPHA_INLET=0.016667",
            "-Dp_UG_INLET=0.3", str(source), "-o", str(binary)
        ], check=True)
        subprocess.run([str(binary)], check=True)

