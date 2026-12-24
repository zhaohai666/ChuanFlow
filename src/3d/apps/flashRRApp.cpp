// chflow-3d-flash-rr (5.620 FLASH): Rachford-Rice isothermal flash.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-flash-rr <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("flash")) cfFatal("flash: needs a flash{} declaration");
  const Dictionary& d=cd.getDict("flash");
  for(const auto& k:d.keys()) if(k!="z"&&k!="K") cfFatal("flash: unknown key '"+k+"'");
  if(!d.has("z")) cfFatal("flash: needs z"); if(!d.has("K")) cfFatal("flash: needs K");
  auto z=d.getScalarList("z"), K=d.getScalarList("K");
  if(z.empty()||z.size()!=K.size()) cfFatal("flash: z and K must be non-empty and same length");
  double sz=0; for(size_t i=0;i<z.size();++i){ if(!(z[i]>0)||!(K[i]>0)) cfFatal("flash: z>0 and K>0"); sz+=z[i]; }
  if(std::fabs(sz-1.0)>1e-9) cfFatal("flash: z must sum to 1");
  auto F=[&](double b){ double s=0; for(size_t i=0;i<z.size();++i) s+=z[i]*(K[i]-1.0)/(1.0+b*(K[i]-1.0)); return s; };
  double beta=0.0;
  if(F(0.0)<=0.0) beta=0.0; else if(F(1.0)>=0.0) beta=1.0;
  else { double lo=0,hi=1; for(int it=0;it<200;++it){ double mid=0.5*(lo+hi); if(F(mid)>0) lo=mid; else hi=mid; } beta=0.5*(lo+hi); }
  double sx=0,sy=0;
  for(size_t i=0;i<z.size();++i){ double x=z[i]/(1.0+beta*(K[i]-1.0)); sx+=x; sy+=K[i]*x; }
  std::cout<<"flash: n "<<z.size()<<" beta "<<num(beta)<<" sumX "<<num(sx)<<" sumY "<<num(sy)<<" residual "<<num(F(beta))<<"\n";
  for(size_t i=0;i<z.size();++i){ double x=z[i]/(1.0+beta*(K[i]-1.0)); std::cout<<"flash: comp "<<i<<" x "<<num(x)<<" y "<<num(K[i]*x)<<"\n"; }
 }catch(const std::exception& e){std::cerr<<"flash fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
