// chflow-3d-wall-function (5.615 WALLFN): Spalding composite wall law inversion.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-wall-function <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("wallFunction")) cfFatal("wallFunction: needs a wallFunction{} declaration");
  const Dictionary& d=cd.getDict("wallFunction");
  for(const auto& k:d.keys()) if(k!="yPlus"&&k!="kappa"&&k!="B") cfFatal("wallFunction: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("wallFunction: needs ")+k); return d.getScalar(k); };
  double yp=need("yPlus"); double kap=d.has("kappa")?d.getScalar("kappa"):0.41; double B=d.has("B")?d.getScalar("B"):5.2;
  if(!(yp>0)||!(kap>0)||!(B>=0)||!std::isfinite(yp+kap+B)) cfFatal("wallFunction: yPlus>0, kappa>0, B>=0");
  double E=std::exp(kap*B);
  auto F=[&](double u){ double ku=kap*u; return u+(std::exp(ku)-1.0-ku-0.5*ku*ku-ku*ku*ku/6.0)/E-yp; };
  double lo=0.0, hi=std::max(1.0,yp); while(F(hi)<0.0) hi*=2.0;
  for(int i=0;i<200;++i){ double mid=0.5*(lo+hi); if(F(mid)<0) lo=mid; else hi=mid; }
  double u=0.5*(lo+hi);
  double dudyp=1.0/(1.0+(std::exp(kap*u)-1.0-kap*u-0.5*kap*u*kap*u)/(E*kap));
  double wallShearRatio=(u/yp);
  double logLaw=(yp>11.0)? (std::log(yp)/kap+B):0.0;
  std::cout<<"wallFunction: yPlus "<<num(yp)<<" kappa "<<num(kap)<<" B "<<num(B)<<" E "<<num(E)<<" uPlus "<<num(u)<<" duPlusDyPlus "<<num(dudyp)<<" tauWScale "<<num(wallShearRatio)<<" logLaw "<<num(logLaw)<<" residual "<<num(F(u))<<"\n";
 }catch(const std::exception& e){std::cerr<<"wallFunction fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
