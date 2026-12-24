// chflow-3d-amr-balance (5.623 AMRBALANCE): dyadic 1D AMR 2:1 balance point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include <algorithm>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-amr-balance <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("amrBalance")) cfFatal("amrBalance: needs an amrBalance{} declaration");
  const Dictionary& d=cd.getDict("amrBalance");
  for(const auto& k:d.keys()) if(k!="levels") cfFatal("amrBalance: unknown key '"+k+"'");
  if(!d.has("levels")) cfFatal("amrBalance: needs levels");
  std::vector<double> raw=d.getScalarList("levels");
  if(raw.empty()) cfFatal("amrBalance: levels must be non-empty");
  std::vector<int> lv; lv.reserve(raw.size());
  double width=0.0;
  for(double v:raw){
   if(!std::isfinite(v)||v<0||v>20||std::floor(v)!=v) cfFatal("amrBalance: levels must be integers in [0,20]");
   int L=static_cast<int>(v); lv.push_back(L); width+=std::ldexp(1.0,-L);
  }
  if(std::fabs(width-1.0)>1e-9) cfFatal("amrBalance: levels do not tile the unit interval");
  auto violations=[&](){ int n=0; for(size_t i=0;i+1<lv.size();++i) if(std::abs(lv[i]-lv[i+1])>1) ++n; return n; };
  int before=violations();
  int iterations=0;
  while(violations()>0){
   if(iterations>=1000000) cfFatal("amrBalance: 2:1 balance did not converge");
   for(size_t i=0;i+1<lv.size();++i){
    if(lv[i]>lv[i+1]+1){ int L=lv[i+1]+1; lv[i+1]=L; lv.insert(lv.begin()+static_cast<long>(i+1),L); ++iterations; break; }
    if(lv[i+1]>lv[i]+1){ int L=lv[i]+1; lv[i]=L; lv.insert(lv.begin()+static_cast<long>(i),L); ++iterations; break; }
   }
  }
  int after=violations();
  int mn=*std::min_element(lv.begin(),lv.end()), mx=*std::max_element(lv.begin(),lv.end());
  double vol=0.0; for(int L:lv) vol+=std::ldexp(1.0,-L);
  std::vector<int> cnt(mx+1,0); for(int L:lv) ++cnt[L];
  std::cout<<"amrBalance: before "<<before<<" after "<<after<<" iterations "<<iterations<<" cells "<<lv.size()<<" minLevel "<<mn<<" maxLevel "<<mx<<" volume "<<num(vol)<<" volumeError "<<num(vol-1.0)<<"\n";
  for(int L=mn;L<=mx;++L) std::cout<<"amrBalance: level "<<L<<" count "<<cnt[L]<<"\n";
 }catch(const std::exception& e){std::cerr<<"amrBalance fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}