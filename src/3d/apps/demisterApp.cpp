// chflow-3d-demister (5.611 DEMISTER): inertial demister grade efficiency kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-demister <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("demister")) cfFatal("demister: needs a demister{} declaration");
  const Dictionary& d=cd.getDict("demister");
  for(const auto& k:d.keys()) if(k!="rhoL"&&k!="rhoG"&&k!="muG"&&k!="velocity"&&k!="diameter"&&k!="thickness"&&k!="d50"&&k!="slope") cfFatal("demister: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("demister: needs ")+k); return d.getScalar(k); };
  double rhoL=need("rhoL"),rhoG=need("rhoG"),muG=need("muG"),U=need("velocity"),dp=need("diameter"),L=need("thickness"),d50=need("d50");
  double slope=d.has("slope")?d.getScalar("slope"):2.0;
  if(!(rhoL>rhoG)||!(rhoG>0)||!(muG>0)||!(U>0)||!(dp>0)||!(L>0)||!(d50>0)||!(slope>0)||!std::isfinite(rhoL+rhoG+muG+U+dp+L+d50+slope)) cfFatal("demister: requires rhoL>rhoG>0 and positive muG/velocity/diameter/thickness/d50/slope");
  // Stokes number based on wire/feature thickness L; grade efficiency logistic
  double tau=rhoL*dp*dp/(18.0*muG);
  double St=tau*U/L;
  double St50=rhoL*d50*d50*U/(18.0*muG*L);
  double eta=std::pow(St,slope)/(std::pow(St,slope)+std::pow(St50,slope));
  double qDyn=0.5*rhoG*U*U;
  std::cout<<"demister: rhoL "<<num(rhoL)<<" rhoG "<<num(rhoG)<<" muG "<<num(muG)<<" velocity "<<num(U)<<" diameter "<<num(dp)<<" thickness "<<num(L)<<" d50 "<<num(d50)<<" slope "<<num(slope)<<"\n";
  std::cout<<"demister: tau "<<num(tau)<<" St "<<num(St)<<" St50 "<<num(St50)<<" eta "<<num(eta)<<" qDyn "<<num(qDyn)<<"\n";
 }catch(const std::exception& e){std::cerr<<"demister fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
