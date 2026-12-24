// chflow-3d-flame-speed (5.622 FLAMESPD): Metghalchi-Keck laminar flame speed.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-flame-speed <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("flameSpeed")) cfFatal("flameSpeed: needs a flameSpeed{} declaration");
  const Dictionary& d=cd.getDict("flameSpeed");
  for(const auto& k:d.keys()) if(k!="BM"&&k!="B2"&&k!="phiM"&&k!="phi"&&k!="T"&&k!="Tref"&&k!="p"&&k!="pref"&&k!="alpha"&&k!="beta") cfFatal("flameSpeed: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("flameSpeed: needs ")+k); return d.getScalar(k); };
  double BM=need("BM"),B2=need("B2"),phiM=need("phiM"),phi=need("phi"),T=need("T"),Tref=need("Tref"),p=need("p"),pref=need("pref");
  if(!(BM>0&&phiM>0&&phi>0&&T>0&&Tref>0&&p>0&&pref>0)||!std::isfinite(BM+B2+phiM+phi+T+Tref+p+pref)) cfFatal("flameSpeed: BM/phiM/phi/T/Tref/p/pref>0, B2 finite");
  double alpha=d.has("alpha")?d.getScalar("alpha"):2.18-0.8*(phi-1.0);
  double beta=d.has("beta")?d.getScalar("beta"):-0.16+0.22*(phi-1.0);
  if(!std::isfinite(alpha+beta)) cfFatal("flameSpeed: alpha/beta must be finite");
  double SL0=BM+B2*(phi-phiM)*(phi-phiM);
  if(!(SL0>0)) cfFatal("flameSpeed: SL0 must be positive");
  double SL=SL0*std::pow(T/Tref,alpha)*std::pow(p/pref,beta);
  std::cout<<"flameSpeed: BM "<<num(BM)<<" B2 "<<num(B2)<<" phiM "<<num(phiM)<<" phi "<<num(phi)<<" T "<<num(T)<<" Tref "<<num(Tref)<<" p "<<num(p)<<" pref "<<num(pref)<<"\n";
  std::cout<<"flameSpeed: SL0 "<<num(SL0)<<" alpha "<<num(alpha)<<" beta "<<num(beta)<<" SL "<<num(SL)<<"\n";
 }catch(const std::exception& e){std::cerr<<"flameSpeed fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}