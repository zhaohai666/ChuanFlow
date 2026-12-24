// chflow-3d-ergun-bed (5.635 ERGUNBED): Ergun packed-bed / coalescer pressure drop point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-ergun-bed <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("ergunBed")) cfFatal("ergunBed: needs an ergunBed{} declaration");
  const Dictionary& d=cd.getDict("ergunBed");
  for(const auto& k:d.keys()) if(k!="viscosity"&&k!="density"&&k!="velocity"&&k!="length"&&k!="porosity"&&k!="particleDiameter") cfFatal("ergunBed: unknown key '"+k+"'");
  for(const char* k:{"viscosity","density","velocity","length","porosity","particleDiameter"}) if(!d.has(k)) cfFatal(std::string("ergunBed: needs ")+k);
  double mu=d.getScalar("viscosity"), rho=d.getScalar("density"), U=d.getScalar("velocity");
  double L=d.getScalar("length"), eps=d.getScalar("porosity"), dp=d.getScalar("particleDiameter");
  if(!std::isfinite(mu+rho+U+L+eps+dp)) cfFatal("ergunBed: all parameters must be finite");
  if(!(mu>0)||!(rho>0)||!(U>0)||!(L>0)||!(dp>0)) cfFatal("ergunBed: viscosity, density, velocity, length and particleDiameter must be positive");
  if(!(eps>0)||!(eps<1)) cfFatal("ergunBed: porosity must lie in (0,1)");
  double e3=eps*eps*eps, om=1.0-eps;
  double viscous=150.0*mu*U*om*om/(e3*dp*dp);
  double inertial=1.75*rho*U*U*om/(e3*dp);
  double gradient=viscous+inertial;
  double pressureDrop=gradient*L;
  double reynolds=rho*U*dp/mu;
  if(!std::isfinite(gradient+pressureDrop+reynolds)) cfFatal("ergunBed: result is not finite");
  std::cout<<"ergunBed: viscous "<<num(viscous)<<" inertial "<<num(inertial)<<" gradient "<<num(gradient)<<" pressureDrop "<<num(pressureDrop)<<" reynolds "<<num(reynolds)<<" viscousShare "<<num(viscous/gradient)<<"\n";
 }catch(const std::exception& e){std::cerr<<"ergunBed fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}