// chflow-3d-load-balance (5.626 LOADBAL): recursive coordinate bisection load partition.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include <algorithm>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace {
std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); }
struct Part{int rank;int l;int r;double load;};
void split(const std::vector<double>& prefix, int& next, int l, int r, int p, std::vector<Part>& out){
 if(p<=1){ out.push_back({next++,l,r,prefix[r]-prefix[l]}); return; }
 double total=prefix[r]-prefix[l];
 int pL=p/2, pR=p-pL;
 double target=prefix[l]+total*double(pL)/double(p);
 int m=l+pL; for(int i=l+pL;i<=r-pR;++i) if(std::fabs(prefix[i]-target)<std::fabs(prefix[m]-target)) m=i;
 m=std::max(l+pL,std::min(r-pR,m));
 split(prefix,next,l,m,pL,out);
 split(prefix,next,m,r,pR,out);
}
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-load-balance <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("loadBalance")) cfFatal("loadBalance: needs a loadBalance{} declaration");
  const Dictionary& d=cd.getDict("loadBalance");
  for(const auto& k:d.keys()) if(k!="parts"&&k!="weights") cfFatal("loadBalance: unknown key '"+k+"'");
  if(!d.has("parts")||!d.has("weights")) cfFatal("loadBalance: needs parts and weights");
  double pr=d.getScalar("parts");
  if(!std::isfinite(pr)||std::floor(pr)!=pr||pr<1||pr>10000) cfFatal("loadBalance: parts must be a positive integer");
  int parts=static_cast<int>(pr);
  std::vector<double> w=d.getScalarList("weights");
  if(w.empty()) cfFatal("loadBalance: weights must be non-empty");
  if(static_cast<int>(w.size())<parts) cfFatal("loadBalance: weights count must be at least parts");
  for(double v:w) if(!std::isfinite(v)||!(v>0)) cfFatal("loadBalance: weights must be positive finite");
  std::vector<double> prefix(w.size()+1,0.0); for(size_t i=0;i<w.size();++i) prefix[i+1]=prefix[i]+w[i];
  std::vector<Part> ps; int next=0; split(prefix,next,0,static_cast<int>(w.size()),parts,ps);
  if(static_cast<int>(ps.size())!=parts) cfFatal("loadBalance: partition did not produce declared parts");
  double total=prefix.back(), avg=total/parts, mx=0, mn=1e300;
  for(const auto& x:ps){mx=std::max(mx,x.load); mn=std::min(mn,x.load);}
  std::cout<<"loadBalance: parts "<<parts<<" cells "<<w.size()<<" totalLoad "<<num(total)<<" avgLoad "<<num(avg)<<" maxLoad "<<num(mx)<<" minLoad "<<num(mn)<<" imbalance "<<num(mx/avg)<<"\n";
  for(const auto& x:ps) std::cout<<"loadBalance: rank "<<x.rank<<" l "<<x.l<<" r "<<x.r<<" load "<<num(x.load)<<"\n";
 }catch(const std::exception& e){std::cerr<<"loadBalance fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}