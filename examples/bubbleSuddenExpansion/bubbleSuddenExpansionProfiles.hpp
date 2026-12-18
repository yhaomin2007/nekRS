#pragma once
#include "pointInterpolation.hpp"

namespace bubbleSuddenExpansion
{
// Snapshot azimuthal means at the experimental axial stations. Average
// snapshots in time only after the flow has developed. Do not sample the
// mathematical wall (curvature interpolation tolerance).
inline void extractProfiles(double time)
{
  constexpr int nr=21, nt=24, nz=6;
  static const dfloat zSamples[nz]={-0.019999,0.07,0.13,0.18,0.25,0.32};
  const bool root=platform->comm.mpiRank()==0;
  const int np=root ? nz*nr*nt : 0;
  static pointInterpolation_t *interp=nullptr;
  static std::vector<dfloat> x,y,z,theta;
  static deviceMemory<dfloat> o_values;
  if (!interp) {
    if (root) {
      for (int iz=0;iz<nz;++iz) for (int ir=0;ir<nr;++ir)
        for (int j=0;j<nt;++j) {
          const dfloat t=2*std::acos(-1.0)*j/nt;
          const dfloat r=(iz==0 ? 0.025 : 0.05)*0.99*ir/(nr-1);
          x.push_back(r*std::cos(t)); y.push_back(r*std::sin(t));
          z.push_back(zSamples[iz]); theta.push_back(t);
        }
      o_values.resize(3*np);
    }
    interp=new pointInterpolation_t(nrs->meshV,platform->comm.mpiComm());
    interp->setPoints(x,y,z);
    interp->find();
  }
  const dlong offset=nrs->fieldOffset;
  auto scalarSamples=[&](const occa::memory &field) {
    std::vector<dfloat> values(np);
    interp->eval(1,offset,field,np,o_values);
    if(root) o_values.copyTo(values.data(),np);
    return values;
  };
  auto alpha=scalarSamples(nrs->scalar->o_solution("alpha"));
  auto k=scalarSamples(nrs->scalar->o_solution("k"));
  auto tau=scalarSamples(nrs->scalar->o_solution("tau"));
  auto nut=scalarSamples(o_nuT);
  auto ugz=scalarSamples(o_ug.slice(2*offset,offset));
  interp->eval(3,offset,o_ul,np,o_values);
  if (!root) return;
  std::vector<dfloat> ul(3*np);
  o_values.copyTo(ul.data(),3*np);
  static std::ofstream file("radialProfiles.csv",std::ios::app);
  if(file.tellp()==0)
    file<<"time,z,r_over_R,valid_points,alpha,Ul_z,Ul_r,Ug_z,k_l,tau_l,nu_t_l\n";
  for(int iz=0;iz<nz;++iz) for(int ir=0;ir<nr;++ir) {
    dfloat sums[7]={0,0,0,0,0,0,0};
    int valid=0;
    for(int j=0;j<nt;++j) {
      const int i=(iz*nr+ir)*nt+j;
      if(interp->data().code[i]==pointInterpolation_t::CODE_NOT_FOUND) continue;
      ++valid;
      sums[0]+=alpha[i]; sums[1]+=ul[i+2*np];
      sums[2]+=ul[i]*std::cos(theta[i])+ul[i+np]*std::sin(theta[i]);
      sums[3]+=ugz[i]; sums[4]+=k[i]; sums[5]+=tau[i]; sums[6]+=nut[i];
    }
    file<<std::scientific<<std::setprecision(10)<<time<<','<<zSamples[iz]<<','
        <<0.99*ir/(nr-1)<<','<<valid;
    for(auto value:sums) file<<','<<(valid ? value/valid : NAN);
    file<<'\n';
  }
  file.flush();
}
}
