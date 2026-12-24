// chflow-3d-slug-route (5.630 SLUGROUTE): branch junction holdup and slug-rate conservation routing.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-slug-route <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("slugRoute")) cfFatal("slugRoute: needs a slugRoute{} declaration");
  const Dictionary& d=cd.getDict("slugRoute");
  for(const auto& k:d.keys()) if(k!="qL"&&k!="qG"&&k!="freq"&&k!="split") cfFatal("slugRoute: unknown key '"+k+"'");
  if(!d.has("qL")||!d.has("qG")||!d.has("freq")||!d.has("split")) cfFatal("slugRoute: needs qL, qG, freq, split");
  std::vector<double> qL=d.getScalarList("qL"), qG=d.getScalarList("qG"), fq=d.getScalarList("freq"), sp=d.getScalarList("split");
  if(qL.empty()||qL.size()!=qG.size()||qL.size()!=fq.size()) cfFatal("slugRoute: qL/qG/freq must have equal non-zero length");
  if(sp.empty()) cfFatal("slugRoute: split must be non-empty");
  double QL=0,QG=0,F=0,ss=0;
  for(size_t i=0;i<qL.size();++i){
   if(!std::isfinite(qL[i]+qG[i]+fq[i])||qL[i]<0||qG[i]<0||fq[i]<0) cfFatal("slugRoute: qL/qG/freq must be finite non-negative");
   QL+=qL[i]; QG+=qG[i]; F+=fq[i];
  }
  double Q=QL+QG;
  if(!(Q>0)) cfFatal("slugRoute: total mixture flow must be positive");
  for(double s:sp){ if(!std::isfinite(s)||s<0) cfFatal("slugRoute: split fractions must be finite non-negative"); ss+=s; }
  if(std::fabs(ss-1.0)>1e-12) cfFatal("slugRoute: split fractions must sum to 1");
  double holdup=QL/Q, conc=F/Q;
  double oL=0,oG=0,oF=0;
  std::cout<<"slugRoute: branches "<<qL.size()<<" outlets "<<sp.size()<<" totalQL "<<num(QL)<<" totalQG "<<num(QG)<<" totalQ "<<num(Q)<<" holdup "<<num(holdup)<<" totalFreq "<<num(F)<<" slugConcentration "<<num(conc)<<"\n";
  for(size_t k=0;k<sp.size();++k){
   double l=sp[k]*QL, g=sp[k]*QG, q=sp[k]*Q, f=sp[k]*F;
   oL+=l; oG+=g; oF+=f;
   std::cout<<"slugRoute: outlet "<<k<<" qL "<<num(l)<<" qG "<<num(g)<<" flow "<<num(q)<<" freq "<<num(f)<<" share "<<num(sp[k])<<"\n";
  }
  std::cout<<"slugRoute: balance qL "<<num(oL-QL)<<" qG "<<num(oG-QG)<<" freq "<<num(oF-F)<<"\n";
 }catch(const std::exception& e){std::cerr<<"slugRoute fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}