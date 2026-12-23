// chflow-3d-wet-gas-compression (5.616 WETGAS): wet-gas compressor power point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-wet-gas-compression <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("wetGas")) cfFatal("wetGas: needs a wetGas{} declaration");
  const Dictionary& d=cd.getDict("wetGas");
  for(const auto& k:d.keys()) if(k!="p1"&&k!="p2"&&k!="T1"&&k!="molecularWeight"&&k!="qGas"&&k!="qLiquid"&&k!="rhoGas"&&k!="rhoLiquid"&&k!="efficiency") cfFatal("wetGas: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("wetGas: needs ")+k); return d.getScalar(k); };
  double p1=need("p1"),p2=need("p2"),T1=need("T1"),mw=need("molecularWeight"),qg=need("qGas"),ql=need("qLiquid"),rg=need("rhoGas"),rl=need("rhoLiquid"),eta=need("efficiency");
  if(!(p1>0&&p2>p1&&T1>0&&mw>0&&qg>0&&ql>=0&&rg>0&&rl>0&&eta>0&&eta<=1)||!std::isfinite(p1+p2+T1+mw+qg+ql+rg+rl+eta)) cfFatal("wetGas: p1>0, p2>p1, T1/mw/qGas/rhoGas/rhoLiquid>0, qLiquid>=0, 0<efficiency<=1");
  double mg=qg*rg, ml=ql*rl, mt=mg+ml;
  double rhoMix=mt/(qg+ql);
  double quality=mg/mt;
  double lvf=ql/(qg+ql);
  double R=8314.46261815324/mw;
  double wGas=mg*R*T1*std::log(p2/p1)/eta; // isothermal ideal-gas compression
  double wLiq=ml*(p2-p1)/rl/eta; // incompressible liquid pressurization
  double wt=wGas+wLiq;
  std::cout<<"wetGas: p1 "<<num(p1)<<" p2 "<<num(p2)<<" T1 "<<num(T1)<<" molecularWeight "<<num(mw)<<" qGas "<<num(qg)<<" qLiquid "<<num(ql)<<" rhoGas "<<num(rg)<<" rhoLiquid "<<num(rl)<<" efficiency "<<num(eta)<<"\n";
  std::cout<<"wetGas: massGas "<<num(mg)<<" massLiquid "<<num(ml)<<" rhoMix "<<num(rhoMix)<<" gasQuality "<<num(quality)<<" liquidVolumeFraction "<<num(lvf)<<" gasPower "<<num(wGas)<<" liquidPower "<<num(wLiq)<<" totalPower "<<num(wt)<<"\n";
 }catch(const std::exception& e){std::cerr<<"wetGas fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
