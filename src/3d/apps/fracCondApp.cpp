// chflow-3d-frac-cond (5.625 FRACCOND): hydraulic fracture conductivity + Prats effective radius.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-frac-cond <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("fracture")) cfFatal("fracture: needs a fracture{} declaration");
  const Dictionary& d=cd.getDict("fracture");
  for(const auto& k:d.keys()) if(k!="kf"&&k!="wf"&&k!="k"&&k!="xf"&&k!="re"&&k!="rw") cfFatal("fracture: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("fracture: needs ")+k); return d.getScalar(k); };
  double kf=need("kf"),wf=need("wf"),k=need("k"),xf=need("xf"),re=need("re"),rw=need("rw");
  if(!(kf>0&&wf>0&&k>0&&xf>0&&re>0&&rw>0)||!std::isfinite(kf+wf+k+xf+re+rw)) cfFatal("fracture: kf/wf/k/xf/re/rw must be positive finite");
  double rWe=0.5*xf;
  if(!(rWe<re)) cfFatal("fracture: effective radius xf/2 must be below re");
  if(rw>re) cfFatal("fracture: rw must not exceed re");
  double Fcd=kf*wf/(k*xf);
  double piRatio=std::log(re/rw)/std::log(re/rWe);
  std::cout<<"fracture: kf "<<num(kf)<<" wf "<<num(wf)<<" k "<<num(k)<<" xf "<<num(xf)<<" re "<<num(re)<<" rw "<<num(rw)<<"\n";
  std::cout<<"fracture: Fcd "<<num(Fcd)<<" rWe "<<num(rWe)<<" piRatio "<<num(piRatio)<<"\n";
 }catch(const std::exception& e){std::cerr<<"fracture fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}