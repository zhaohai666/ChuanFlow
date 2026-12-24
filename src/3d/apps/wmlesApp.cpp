// chflow-3d-wmles (5.633 WMLES): hybrid RANS-LES wall-model length scale with van Driest damping.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-wmles <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("wmles")) cfFatal("wmles: needs a wmles{} declaration");
  const Dictionary& d=cd.getDict("wmles");
  for(const auto& k:d.keys()) if(k!="kappa"&&k!="Cdes"&&k!="Aplus"&&k!="delta"&&k!="y"&&k!="uTau"&&k!="nu"&&k!="strainRate") cfFatal("wmles: unknown key '"+k+"'");
  for(const char* k:{"kappa","Cdes","Aplus","delta","y","uTau","nu","strainRate"}) if(!d.has(k)) cfFatal(std::string("wmles: needs ")+k);
  double kappa=d.getScalar("kappa"),Cdes=d.getScalar("Cdes"),Aplus=d.getScalar("Aplus");
  double delta=d.getScalar("delta"),y=d.getScalar("y"),uTau=d.getScalar("uTau"),nu=d.getScalar("nu"),S=d.getScalar("strainRate");
  if(!std::isfinite(kappa+Cdes+Aplus+delta+y+uTau+nu+S)) cfFatal("wmles: all parameters must be finite");
  if(!(kappa>0)||!(Cdes>0)||!(Aplus>0)||!(delta>0)||!(y>0)||!(uTau>0)||!(nu>0)) cfFatal("wmles: kappa, Cdes, Aplus, delta, y, uTau and nu must be positive");
  if(!(S>=0)) cfFatal("wmles: strainRate must be non-negative");
  double yPlus=uTau*y/nu;
  double damping=1.0-std::exp(-yPlus/Aplus);
  double lRansRaw=kappa*y;
  double lRans=lRansRaw*damping;
  double lLes=Cdes*delta;
  double length=std::min(lRans,lLes);
  const char* branch=(lRans<=lLes)?"rans":"les";
  double nuT=length*length*S;
  if(!std::isfinite(yPlus+lRans+nuT)) cfFatal("wmles: result is not finite");
  std::cout<<"wmles: yPlus "<<num(yPlus)<<" lRansRaw "<<num(lRansRaw)<<" damping "<<num(damping)<<" lRans "<<num(lRans)<<" lLes "<<num(lLes)<<" length "<<num(length)<<"\n";
  std::cout<<"wmles: branch "<<branch<<" nuT "<<num(nuT)<<"\n";
 }catch(const std::exception& e){std::cerr<<"wmles fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}