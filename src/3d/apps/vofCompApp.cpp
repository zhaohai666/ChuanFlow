// chflow-3d-vof-comp (5.619 VOFCOMP): compressible VOF mixture density and Wood sound speed.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-vof-comp <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("vofComp")) cfFatal("vofComp: needs a vofComp{} declaration");
  const Dictionary& d=cd.getDict("vofComp");
  for(const auto& k:d.keys()) if(k!="alpha"&&k!="rhoL"&&k!="rhoG"&&k!="cL"&&k!="cG"&&k!="p") cfFatal("vofComp: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("vofComp: needs ")+k); return d.getScalar(k); };
  double al=need("alpha"),rl=need("rhoL"),rg=need("rhoG"),cl=need("cL"),cg=need("cG"),p=need("p");
  if(!(al>=0&&al<=1&&rl>0&&rg>0&&cl>0&&cg>0&&p>=0)||!std::isfinite(al+rl+rg+cl+cg+p)) cfFatal("vofComp: alpha in [0,1], rho*/c*>0, p>=0");
  double rho=al*rl+(1.0-al)*rg;
  double beta=al/(rl*cl*cl)+(1.0-al)/(rg*cg*cg);
  double c=1.0/std::sqrt(rho*beta);
  double bulk=1.0/beta;
  std::cout<<"vofComp: alpha "<<num(al)<<" rhoL "<<num(rl)<<" rhoG "<<num(rg)<<" cL "<<num(cl)<<" cG "<<num(cg)<<" p "<<num(p)<<"\n";
  std::cout<<"vofComp: rhoMix "<<num(rho)<<" compressibility "<<num(beta)<<" bulkModulus "<<num(bulk)<<" soundSpeed "<<num(c)<<"\n";
 }catch(const std::exception& e){std::cerr<<"vofComp fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
