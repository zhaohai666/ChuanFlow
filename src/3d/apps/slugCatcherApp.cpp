// chflow-3d-slug-catcher (5.613 SLUGCATCH): transient slug catcher level/trip kernel.
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-slug-catcher <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("slugCatcher")) cfFatal("slugCatcher: needs a slugCatcher{} declaration");
  const Dictionary& d=cd.getDict("slugCatcher");
  for(const auto& k:d.keys()) if(k!="area"&&k!="height"&&k!="qIn"&&k!="qOut"&&k!="dt"&&k!="steps"&&k!="qOutMax"&&k!="level0"&&k!="slugVolume"&&k!="slugDuration") cfFatal("slugCatcher: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("slugCatcher: needs ")+k); return d.getScalar(k); };
  double A=need("area"),H=need("height"),qIn=need("qIn"),qOut=need("qOut"),dt=need("dt"),steps=need("steps");
  double qMax=d.has("qOutMax")?d.getScalar("qOutMax"):1e300;
  double lvl=d.has("level0")?d.getScalar("level0"):0.0;
  double sv=d.has("slugVolume")?d.getScalar("slugVolume"):0.0;
  double sd=d.has("slugDuration")?d.getScalar("slugDuration"):dt;
  if(!(A>0)||!(H>0)||!(qIn>=0)||!(qOut>=0)||!(dt>0)||!(steps>0)||!(qMax>=0)||!(sv>=0)||!(sd>0)||!std::isfinite(A+H+qIn+qOut+dt+steps+qMax+lvl+sv+sd)) cfFatal("slugCatcher: invalid positivity/finiteness");
  if(lvl<0||lvl>H) cfFatal("slugCatcher: level0 must be in [0,height]");
  int n=static_cast<int>(steps); int trips=0; double maxLvl=lvl; double v=lvl*A;
  for(int i=0;i<n;++i){
    double t=i*dt;
    double inflow=qIn+(t<sd?sv/sd:0.0);
    double out=std::min(qOut,qMax);
    v += (inflow-out)*dt;
    if(v<0) v=0;
    lvl=v/A;
    if(lvl>H){ lvl=H; v=lvl*A; ++trips; }
    maxLvl=std::max(maxLvl,lvl);
  }
  double finalLvl=v/A, finalVol=v;
  int overflow = trips;
  std::cout<<"slugCatcher: area "<<num(A)<<" height "<<num(H)<<" qIn "<<num(qIn)<<" qOut "<<num(qOut)<<" qOutMax "<<num(qMax)<<" dt "<<num(dt)<<" steps "<<n<<" slugVolume "<<num(sv)<<" slugDuration "<<num(sd)<<"\n";
  std::cout<<"slugCatcher: finalLevel "<<num(finalLvl)<<" finalVolume "<<num(finalVol)<<" maxLevel "<<num(maxLvl)<<" tripSteps "<<overflow<<"\n";
 }catch(const std::exception& e){std::cerr<<"slugCatcher fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
