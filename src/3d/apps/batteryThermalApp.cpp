// chflow-3d-battery-thermal (5.634 BATTTHERM): lumped Bernardi battery heat generation and closed-form temperature evolution.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-battery-thermal <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("batteryThermal")) cfFatal("batteryThermal: needs a batteryThermal{} declaration");
  const Dictionary& d=cd.getDict("batteryThermal");
  for(const auto& k:d.keys()) if(k!="current"&&k!="ocv"&&k!="voltage"&&k!="temp"&&k!="dOcvDT"&&k!="mass"&&k!="cp"&&k!="hA"&&k!="ambient"&&k!="time") cfFatal("batteryThermal: unknown key '"+k+"'");
  for(const char* k:{"current","ocv","voltage","temp","dOcvDT","mass","cp","hA","ambient","time"}) if(!d.has(k)) cfFatal(std::string("batteryThermal: needs ")+k);
  double I=d.getScalar("current"),ocv=d.getScalar("ocv"),V=d.getScalar("voltage"),T0=d.getScalar("temp"),dU=d.getScalar("dOcvDT");
  double m=d.getScalar("mass"),cp=d.getScalar("cp"),hA=d.getScalar("hA"),Tamb=d.getScalar("ambient"),t=d.getScalar("time");
  if(!std::isfinite(I+ocv+V+T0+dU+m+cp+hA+Tamb+t)) cfFatal("batteryThermal: all parameters must be finite");
  if(!(m>0)||!(cp>0)||!(T0>0)||!(Tamb>0)||!(hA>=0)||!(t>=0)) cfFatal("batteryThermal: mass, cp, temp and ambient must be positive; hA and time non-negative");
  double qIrrev=I*(ocv-V);
  double qRev=-I*T0*dU;
  double qTotal=qIrrev+qRev;
  double mcp=m*cp;
  double a=-I*dU-hA;
  double b=I*(ocv-V)+hA*Tamb;
  double Tfinal=0,intT=0;
  bool hasSS=false;
  double Tinf=0,tau=0;
  if(std::fabs(a)>1e-12){
   hasSS=true; Tinf=-b/a; tau=mcp/std::fabs(a);
   double k=a/mcp;
   Tfinal=Tinf+(T0-Tinf)*std::exp(k*t);
   intT=Tinf*t+(T0-Tinf)*(std::exp(k*t)-1.0)/k;
  }else{
   double rate=b/mcp;
   Tfinal=T0+rate*t;
   intT=T0*t+0.5*rate*t*t;
  }
  double qInt=I*(ocv-V)*t-I*dU*intT;
  double coolInt=hA*(intT-Tamb*t);
  double energyResidual=mcp*(Tfinal-T0)-(qInt-coolInt);
  if(!std::isfinite(Tfinal+energyResidual)) cfFatal("batteryThermal: result is not finite");
  std::cout<<"batteryThermal: qIrrev "<<num(qIrrev)<<" qRev "<<num(qRev)<<" qTotal "<<num(qTotal)<<"\n";
  std::cout<<"batteryThermal: a "<<num(a)<<" b "<<num(b)<<" mcp "<<num(mcp)<<"\n";
  if(hasSS) std::cout<<"batteryThermal: steadyState "<<num(Tinf)<<" tau "<<num(tau)<<" finalTemp "<<num(Tfinal)<<" deltaT "<<num(Tfinal-T0)<<" energyResidual "<<num(energyResidual)<<"\n";
  else std::cout<<"batteryThermal: steadyState none tau -1 finalTemp "<<num(Tfinal)<<" deltaT "<<num(Tfinal-T0)<<" energyResidual "<<num(energyResidual)<<"\n";
 }catch(const std::exception& e){std::cerr<<"batteryThermal fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}