// chflow-3d-vof-comp (5.619 VOFCOMP): compressible VOF mixture density and Wood sound speed.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/VofCompressible.h"
#include "PrPhaseArm.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-vof-comp <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("vofComp")) cfFatal("vofComp: needs a vofComp{} declaration");
  const Dictionary& d=cd.getDict("vofComp");
  for(const auto& k:d.keys()) if(k!="alpha"&&k!="rhoL"&&k!="rhoG"&&k!="cL"&&k!="cG"&&k!="p"&&k!="pr") cfFatal("vofComp: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("vofComp: needs ")+k); return d.getScalar(k); };
  double al=need("alpha"),p=need("p"),rl=0,rg=0,cl=0,cg=0;
  bool prArm=false;
  if(d.has("pr")){
   prArm=true;
   for(const char* k:{"rhoL","rhoG","cL","cG"}) if(d.has(k)) cfFatal("vofComp: pr{} and explicit phase properties conflict");
   const compressible::PrPhaseArm arm=compressible::PrPhaseArm::fromDict(d.getDict("pr"),"vofComp");
   rl=arm.rhoL; rg=arm.rhoG; cl=arm.cL; cg=arm.cG;
  }else{
   rl=need("rhoL"); rg=need("rhoG"); cl=need("cL"); cg=need("cG");
  }
  if(!(al>=0&&al<=1&&rl>0&&rg>0&&cl>0&&cg>0&&p>=0)||!std::isfinite(al+rl+rg+cl+cg+p)) cfFatal("vofComp: alpha in [0,1], rho*/c*>0, p>=0");
  const WoodMixtureState ws=woodMixtureState(al,rl,rg,cl,cg);
  std::cout<<"vofComp: eos "<<(prArm?"pengRobinson":"wood")<<" alpha "<<num(al)<<" rhoL "<<num(rl)<<" rhoG "<<num(rg)<<" cL "<<num(cl)<<" cG "<<num(cg)<<" p "<<num(p)<<"\n";
  std::cout<<"vofComp: rhoMix "<<num(ws.rhoMix)<<" compressibility "<<num(ws.beta)<<" bulkModulus "<<num(ws.bulk)<<" soundSpeed "<<num(ws.soundSpeed)<<"\n";
 }catch(const std::exception& e){std::cerr<<"vofComp fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
