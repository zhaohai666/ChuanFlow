// chflow-3d-plasma-ion (5.638 PLASMAION): quasineutral plasma Debye length, plasma frequencies and Bohm velocity point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-plasma-ion <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("plasmaIon")) cfFatal("plasmaIon: needs a plasmaIon{} declaration");
  const Dictionary& d=cd.getDict("plasmaIon");
  for(const auto& k:d.keys()) if(k!="electronTemperature"&&k!="electronDensity"&&k!="ionMass") cfFatal("plasmaIon: unknown key '"+k+"'");
  for(const char* k:{"electronTemperature","electronDensity","ionMass"}) if(!d.has(k)) cfFatal(std::string("plasmaIon: needs ")+k);
  double T=d.getScalar("electronTemperature"), n=d.getScalar("electronDensity"), mi=d.getScalar("ionMass");
  if(!std::isfinite(T+n+mi)) cfFatal("plasmaIon: all parameters must be finite");
  if(!(T>0)||!(n>0)||!(mi>0)) cfFatal("plasmaIon: electronTemperature, electronDensity and ionMass must be positive");
  const double kB=1.380649e-23, e=1.602176634e-19, eps0=8.8541878128e-12, me=9.1093837015e-31;
  const double pi=3.14159265358979323846;
  double lambdaD=std::sqrt(eps0*kB*T/(n*e*e));
  double wpe=std::sqrt(n*e*e/(eps0*me));
  double wpi=std::sqrt(n*e*e/(eps0*mi));
  double vB=std::sqrt(kB*T/mi);
  double ND=(4.0/3.0)*pi*n*lambdaD*lambdaD*lambdaD;
  if(!std::isfinite(lambdaD+wpe+wpi+vB+ND)) cfFatal("plasmaIon: result is not finite");
  std::cout<<"plasmaIon: debyeLength "<<num(lambdaD)<<" plasmaFrequency "<<num(wpe)<<" ionPlasmaFrequency "<<num(wpi)<<" bohmVelocity "<<num(vB)<<" debyeNumber "<<num(ND)<<"\n";
 }catch(const std::exception& e){std::cerr<<"plasmaIon fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}