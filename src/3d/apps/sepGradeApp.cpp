// chflow-3d-sep-grade (5.641 SEPGRADE): station separator logistic grade-efficiency curve and carryover.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace {
std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); }
double grade(double d,double d50,double s){
 double x=s*std::log(d/d50);
 return x>=0.0?1.0/(1.0+std::exp(-x)):std::exp(x)/(1.0+std::exp(x));
}
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-sep-grade <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("sepGrade")) cfFatal("sepGrade: needs a sepGrade{} declaration");
  const Dictionary& d=cd.getDict("sepGrade");
  for(const auto& k:d.keys()) if(k!="cutDiameter"&&k!="sharpness"&&k!="diameters"&&k!="massFractions"&&k!="inletLoading") cfFatal("sepGrade: unknown key '"+k+"'");
  for(const char* k:{"cutDiameter","sharpness","diameters","massFractions","inletLoading"}) if(!d.has(k)) cfFatal(std::string("sepGrade: needs ")+k);
  double d50=d.getScalar("cutDiameter"), s=d.getScalar("sharpness"), load=d.getScalar("inletLoading");
  std::vector<double> dias=d.getScalarList("diameters"), w=d.getScalarList("massFractions");
  if(!(d50>0)||!std::isfinite(d50)) cfFatal("sepGrade: cutDiameter must be finite > 0");
  if(!(s>0)||!std::isfinite(s)) cfFatal("sepGrade: sharpness must be finite > 0");
  if(!(load>=0)||!std::isfinite(load)) cfFatal("sepGrade: inletLoading must be finite >= 0");
  if(dias.empty()||dias.size()!=w.size()) cfFatal("sepGrade: diameters and massFractions must be non-empty and equal length");
  double sumw=0,overall=0,carry=0,meanD=0;
  for(size_t i=0;i<dias.size();++i){
   if(!(dias[i]>0)||!std::isfinite(dias[i])) cfFatal("sepGrade: diameters must be finite > 0");
   if(!(w[i]>=0)||!std::isfinite(w[i])) cfFatal("sepGrade: massFractions must be finite >= 0");
   double eta=grade(dias[i],d50,s);
   sumw+=w[i]; overall+=w[i]*eta; carry+=w[i]*(1.0-eta); meanD+=w[i]*dias[i];
  }
  if(std::abs(sumw-1.0)>1e-9) cfFatal("sepGrade: massFractions must sum to 1");
  double closure=overall+carry-1.0;
  if(!std::isfinite(overall+carry+meanD)||std::abs(closure)>1e-9) cfFatal("sepGrade: efficiency closure failed");
  double outlet=load*carry;
  std::cout<<"sepGrade: cutDiameter "<<num(d50)<<" sharpness "<<num(s)<<" overall "<<num(overall)<<" carryover "<<num(carry)<<" inletLoading "<<num(load)<<" outletLoading "<<num(outlet)<<" d50Grade "<<num(grade(d50,d50,s))<<" closure "<<num(closure)<<" meanDiameter "<<num(meanD)<<" count "<<dias.size()<<"\n";
 }catch(const std::exception& e){std::cerr<<"sepGrade fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}