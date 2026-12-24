// chflow-3d-flamelet-chi (5.632 FLAMELETCHI): tanh mixing layer scalar dissipation and beta-PDF weight point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-flamelet-chi <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("flameletChi")) cfFatal("flameletChi: needs a flameletChi{} declaration");
  const Dictionary& d=cd.getDict("flameletChi");
  for(const auto& k:d.keys()) if(k!="D"&&k!="delta"&&k!="zSt"&&k!="zMean"&&k!="zVar") cfFatal("flameletChi: unknown key '"+k+"'");
  for(const char* k:{"D","delta","zSt","zMean","zVar"}) if(!d.has(k)) cfFatal(std::string("flameletChi: needs ")+k);
  double D=d.getScalar("D"), delta=d.getScalar("delta"), zSt=d.getScalar("zSt"), zMean=d.getScalar("zMean"), zVar=d.getScalar("zVar");
  if(!std::isfinite(D+delta+zSt+zMean+zVar)) cfFatal("flameletChi: all parameters must be finite");
  if(!(D>0)||!(delta>0)) cfFatal("flameletChi: D and delta must be positive");
  if(!(zSt>0&&zSt<1)) cfFatal("flameletChi: zSt must lie in (0,1)");
  if(!(zMean>0&&zMean<1)) cfFatal("flameletChi: zMean must lie in (0,1)");
  double maxVar=zMean*(1.0-zMean);
  if(!(zVar>0)||!(zVar<maxVar)) cfFatal("flameletChi: zVar must lie in (0, zMean(1-zMean))");
  double t=2.0*zSt-1.0;
  double etaSt=std::atanh(t);
  double sech2=1.0-t*t, sech4=sech2*sech2;
  double chiMax=D/(8.0*delta*delta);
  double chiSt=chiMax*sech4;
  double dzdxMax=1.0/(4.0*delta), dzdxSt=sech2/(4.0*delta);
  double s=maxVar/zVar-1.0;
  double a=zMean*s, b=(1.0-zMean)*s;
  double logBeta=std::lgamma(a)+std::lgamma(b)-std::lgamma(a+b);
  double pdfAtSt=std::exp((a-1.0)*std::log(zSt)+(b-1.0)*std::log(1.0-zSt)-logBeta);
  if(!std::isfinite(etaSt+chiSt+pdfAtSt)) cfFatal("flameletChi: result is not finite");
  std::cout<<"flameletChi: etaSt "<<num(etaSt)<<" zSt "<<num(zSt)<<" sech2 "<<num(sech2)<<" sech4 "<<num(sech4)<<"\n";
  std::cout<<"flameletChi: chiMax "<<num(chiMax)<<" chiSt "<<num(chiSt)<<" chiRatio "<<num(sech4)<<" dZdxMax "<<num(dzdxMax)<<" dZdxSt "<<num(dzdxSt)<<"\n";
  std::cout<<"flameletChi: a "<<num(a)<<" b "<<num(b)<<" logBeta "<<num(logBeta)<<" betaMean "<<num(a/(a+b))<<" pdfAtSt "<<num(pdfAtSt)<<"\n";
 }catch(const std::exception& e){std::cerr<<"flameletChi fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}