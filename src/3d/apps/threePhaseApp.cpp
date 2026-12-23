// chflow-3d-three-phase (5.612 THREEPHASE): oil-water-gas water-cut closure kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-three-phase <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("threePhase")) cfFatal("threePhase: needs a threePhase{} declaration");
  const Dictionary& d=cd.getDict("threePhase");
  for(const auto& k:d.keys()) if(k!="waterCut"&&k!="gasFraction"&&k!="rhoO"&&k!="rhoW"&&k!="rhoG"&&k!="muO"&&k!="muW"&&k!="muG"&&k!="sigmaOW"&&k!="sigmaOG"&&k!="sigmaWG") cfFatal("threePhase: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("threePhase: needs ")+k); return d.getScalar(k); };
  double wc=need("waterCut"),fg=need("gasFraction"),rhoO=need("rhoO"),rhoW=need("rhoW"),rhoG=need("rhoG");
  double muO=need("muO"),muW=need("muW"),muG=need("muG"),sOW=need("sigmaOW"),sOG=need("sigmaOG"),sWG=need("sigmaWG");
  if(!(wc>=0&&wc<=1)||!(fg>=0&&fg<=1)||!(rhoO>0&&rhoW>0&&rhoG>0&&muO>0&&muW>0&&muG>0&&sOW>0&&sOG>0&&sWG>0)||!std::isfinite(wc+fg+rhoO+rhoW+rhoG+muO+muW+muG+sOW+sOG+sWG)) cfFatal("threePhase: waterCut/gasFraction in [0,1] and properties > 0");
  double wcL=wc, oilL=1.0-wc; // liquid-basis water cut
  double rhoL=wcL*rhoW+oilL*rhoO; // equal-volume liquid mix
  double muL=std::pow(muO,oilL)*std::pow(muW,wcL); // Arrhenius log-mixing
  double sL=wcL*sWG+oilL*sOG; // effective liquid surface tension against gas (linear)
  double rhom=(1.0-fg)*rhoL+fg*rhoG;
  double mum=std::pow(muL,1.0-fg)*std::pow(muG,fg);
  double sig=wcL*sOW+(1.0-wcL)*sOG;
  std::cout<<"threePhase: waterCut "<<num(wc)<<" gasFraction "<<num(fg)<<" rhoO "<<num(rhoO)<<" rhoW "<<num(rhoW)<<" rhoG "<<num(rhoG)<<" muO "<<num(muO)<<" muW "<<num(muW)<<" muG "<<num(muG)<<" sigmaOW "<<num(sOW)<<" sigmaOG "<<num(sOG)<<" sigmaWG "<<num(sWG)<<"\n";
  std::cout<<"threePhase: rhoL "<<num(rhoL)<<" muL "<<num(muL)<<" sigmaL "<<num(sL)<<" rhoMix "<<num(rhom)<<" muMix "<<num(mum)<<" sigma "<<num(sig)<<"\n";
 }catch(const std::exception& e){std::cerr<<"threePhase fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
