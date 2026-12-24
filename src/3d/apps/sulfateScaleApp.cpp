// chflow-3d-sulfate-scale (5.617 SULFATE): sulfate scale van't Hoff Ksp + kinetics.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-sulfate-scale <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("scale")) cfFatal("scale: needs a scale{} declaration");
  const Dictionary& d=cd.getDict("scale");
  for(const auto& k:d.keys()) if(k!="k"&&k!="order"&&k!="T"&&k!="Tref"&&k!="KspRef"&&k!="deltaH"&&k!="ionA"&&k!="ionB") cfFatal("scale: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("scale: needs ")+k); return d.getScalar(k); };
  double k=need("k"),order=need("order"),T=need("T"),Tref=need("Tref"),Kref=need("KspRef"),dH=need("deltaH"),aA=need("ionA"),aB=need("ionB");
  if(!(k>0&&order>0&&T>0&&Tref>0&&Kref>0&&aA>=0&&aB>=0)||!std::isfinite(k+order+T+Tref+Kref+dH+aA+aB)) cfFatal("scale: k/order/T/Tref/KspRef>0, activities>=0");
  const double RGAS=8.31446261815324;
  double Ksp=Kref*std::exp(-dH/RGAS*(1.0/T-1.0/Tref));
  double IAP=aA*aB;
  double omega=IAP/Ksp;
  double SI=std::log10(omega);
  double rate=(omega>1.0)? k*std::pow(omega-1.0,order) : 0.0;
  std::cout<<"scale: k "<<num(k)<<" order "<<num(order)<<" T "<<num(T)<<" Tref "<<num(Tref)<<" KspRef "<<num(Kref)<<" deltaH "<<num(dH)<<" ionA "<<num(aA)<<" ionB "<<num(aB)<<"\n";
  std::cout<<"scale: Ksp "<<num(Ksp)<<" IAP "<<num(IAP)<<" omega "<<num(omega)<<" SI "<<num(SI)<<" rate "<<num(rate)<<"\n";
 }catch(const std::exception& e){std::cerr<<"scale fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
