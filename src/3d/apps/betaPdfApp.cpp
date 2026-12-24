// chflow-3d-beta-pdf (5.628 BETAPDF): presumed beta-PDF moments and density.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-beta-pdf <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("betaPdf")) cfFatal("betaPdf: needs a betaPdf{} declaration");
  const Dictionary& d=cd.getDict("betaPdf");
  for(const auto& k:d.keys()) if(k!="mean"&&k!="variance") cfFatal("betaPdf: unknown key '"+k+"'");
  if(!d.has("mean")||!d.has("variance")) cfFatal("betaPdf: needs mean and variance");
  double mean=d.getScalar("mean"), var=d.getScalar("variance");
  if(!(mean>0&&mean<1)||!std::isfinite(mean)) cfFatal("betaPdf: mean must lie in (0,1)");
  double vmax=mean*(1.0-mean);
  if(!(var>0&&var<vmax)||!std::isfinite(var)) cfFatal("betaPdf: variance must lie in (0, mean*(1-mean))");
  double s=vmax/var-1.0;
  double a=mean*s, b=(1.0-mean)*s;
  if(!(a>0&&b>0)) cfFatal("betaPdf: invalid beta parameters");
  double logB=std::lgamma(a)+std::lgamma(b)-std::lgamma(a+b);
  double meanCheck=a/(a+b);
  double varCheck=a*b/((a+b)*(a+b)*(a+b+1.0));
  double logPdf=(a-1.0)*std::log(mean)+(b-1.0)*std::log(1.0-mean)-logB;
  double pdfMean=std::exp(logPdf);
  std::cout<<"betaPdf: mean "<<num(mean)<<" variance "<<num(var)<<" maxVariance "<<num(vmax)<<"\n";
  std::cout<<"betaPdf: a "<<num(a)<<" b "<<num(b)<<" logBeta "<<num(logB)<<" meanCheck "<<num(meanCheck)<<" varianceCheck "<<num(varCheck)<<" pdfAtMean "<<num(pdfMean)<<"\n";
 }catch(const std::exception& e){std::cerr<<"betaPdf fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}