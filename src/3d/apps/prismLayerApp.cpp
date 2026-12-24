// chflow-3d-prism-layer (5.621 PRISM): inflation layer stack geometric growth.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-prism-layer <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("prism")) cfFatal("prism: needs a prism{} declaration");
  const Dictionary& d=cd.getDict("prism");
  for(const auto& k:d.keys()) if(k!="firstHeight"&&k!="growthRatio"&&k!="nLayers") cfFatal("prism: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("prism: needs ")+k); return d.getScalar(k); };
  double h1=need("firstHeight"),r=need("growthRatio"),n=need("nLayers");
  if(!(h1>0&&r>=1&&n>=1&&n==std::floor(n)&&n<=1000)||!std::isfinite(h1+r+n)) cfFatal("prism: firstHeight>0, growthRatio>=1, nLayers integer in [1,1000]");
  int N=int(n); double total=0,h=h1;
  for(int i=0;i<N;++i){ total+=h; if(i==N-1) break; h*=r; }
  double last=h;
  double avg=r>1? std::pow(r,(N-1)/2.0):1.0;
  std::cout<<"prism: firstHeight "<<num(h1)<<" growthRatio "<<num(r)<<" nLayers "<<N<<"\n";
  std::cout<<"prism: totalThickness "<<num(total)<<" lastHeight "<<num(last)<<" meanHeight "<<num(total/N)<<" avgGrowth "<<num(avg)<<"\n";
 }catch(const std::exception& e){std::cerr<<"prism fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
