// chflow-3d-pr-mix-alpha (5.640 PRMIXALPHA): PR mixture with per-component alpha (classic / Mathias-Copeman / Twu).
#include <algorithm>
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace {
constexpr double kR=8.314462618;
std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); }
std::vector<double> cubicRoots(double c2,double c1,double c0,double B){
 auto f=[&](double z){return ((z+c2)*z+c1)*z+c0;};
 std::vector<double> splits; double discr=c2*c2-3.0*c1;
 if(discr>0){double sd=std::sqrt(discr); splits.push_back((-c2-sd)/3.0); splits.push_back((-c2+sd)/3.0);}
 double lo=B+1e-13*std::max(1.0,B), hi=std::max(10.0,8.0*B+4.0);
 std::vector<double> pts{lo}; for(double z:splits) if(z>lo&&z<hi) pts.push_back(z); pts.push_back(hi);
 std::vector<double> roots;
 for(size_t i=0;i+1<pts.size();++i){
  double a=pts[i],b=pts[i+1],fa=f(a),fb=f(b);
  if(std::abs(fa)<1e-14*std::max(1.0,std::abs(a))) roots.push_back(a);
  if(fa*fb<0.0){ for(int it=0;it<200;++it){double m=0.5*(a+b),fm=f(m); if(fa*fm<=0.0) b=m; else {a=m;fa=fm;}} roots.push_back(0.5*(a+b)); }
 }
 if(std::abs(f(hi))<1e-10) roots.push_back(hi);
 std::sort(roots.begin(),roots.end());
 roots.erase(std::unique(roots.begin(),roots.end(),[](double x,double y){return std::abs(x-y)<1e-12;}),roots.end());
 return roots;
}
struct Comp{std::string name,alphaModel; double Tc,Pc,omega,x,ac,bi,ai,dai,dalpha,alpha,c1,c2,c3,L0,M0,N0,L1,M1,N1;};
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-pr-mix-alpha <case.dict>\n";return 2;}
 try{
  const Dictionary caseDict=Dictionary::parseFile(argv[1]);
  if(!caseDict.has("prMixAlpha")) cfFatal("prMixAlpha: needs a prMixAlpha{} declaration");
  const Dictionary& d=caseDict.getDict("prMixAlpha");
  for(const auto& key:d.keys()) if(key!="T"&&key!="p"&&key!="phase"&&key!="components"&&key!="kij") cfFatal("prMixAlpha: unknown key '"+key+"'");
  auto need=[&](const char* k){if(!d.has(k)) cfFatal(std::string("prMixAlpha: needs ")+k); return d.getScalar(k);};
  const double T=need("T"),p=need("p");
  std::string phase="gas"; if(d.has("phase")) phase=d.getWord("phase");
  if(phase!="gas"&&phase!="liquid") cfFatal("prMixAlpha: phase must be gas or liquid");
  if(!(T>0)||!(p>0)||!std::isfinite(T+p)) cfFatal("prMixAlpha: T and p must be finite > 0");
  if(!d.has("components")||d.getDict("components").size()==0) cfFatal("prMixAlpha: needs non-empty components{}");
  const Dictionary& cd=d.getDict("components");
  std::vector<Comp> cs;
  for(const auto& name:cd.keys()){
   const Dictionary& c=cd.getDict(name);
   for(const auto& key:c.keys()){
    if(key!="Tc"&&key!="Pc"&&key!="omega"&&key!="x"&&key!="alpha"&&key!="c1"&&key!="c2"&&key!="c3"&&key!="L0"&&key!="M0"&&key!="N0"&&key!="L1"&&key!="M1"&&key!="N1") cfFatal("prMixAlpha: component '"+name+"' unknown key '"+key+"'");
   }
   Comp cc{}; cc.name=name; cc.alphaModel="classic";
   if(c.has("alpha")) cc.alphaModel=c.getWord("alpha");
   if(cc.alphaModel!="classic"&&cc.alphaModel!="mathiasCopeman"&&cc.alphaModel!="twu") cfFatal("prMixAlpha: component '"+name+"' alpha must be classic, mathiasCopeman or twu");
   for(const char* k:{"Tc","Pc","omega","x"}) if(!c.has(k)) cfFatal("prMixAlpha: component '"+name+"' needs "+k);
   cc.Tc=c.getScalar("Tc"); cc.Pc=c.getScalar("Pc"); cc.omega=c.getScalar("omega"); cc.x=c.getScalar("x");
   if(!(cc.Tc>0)||!(cc.Pc>0)||!(cc.x>=0)||!(cc.omega>=-1.0&&cc.omega<=1.0)||!std::isfinite(cc.Tc+cc.Pc+cc.omega+cc.x)) cfFatal("prMixAlpha: component '"+name+"' invalid Tc/Pc/omega/x");
   auto getOpt=[&](const char* k,double def){ if(!c.has(k)) return def; double v=c.getScalar(k); if(!std::isfinite(v)) cfFatal("prMixAlpha: component '"+name+"' has non-finite "+k); return v; };
   if(cc.alphaModel=="classic"){
    for(const char* k:{"c1","c2","c3","L0","M0","N0","L1","M1","N1"}) if(c.has(k)) cfFatal(std::string("prMixAlpha: component '")+name+"' classic alpha must not set "+k);
   }else if(cc.alphaModel=="mathiasCopeman"){
    for(const char* k:{"c1","c2","c3"}) if(!c.has(k)) cfFatal(std::string("prMixAlpha: component '")+name+"' mathiasCopeman needs "+k);
    for(const char* k:{"L0","M0","N0","L1","M1","N1"}) if(c.has(k)) cfFatal(std::string("prMixAlpha: component '")+name+"' mathiasCopeman must not set "+k);
    cc.c1=getOpt("c1",0); cc.c2=getOpt("c2",0); cc.c3=getOpt("c3",0);
   }else{
    for(const char* k:{"L0","M0","N0","L1","M1","N1"}) if(!c.has(k)) cfFatal(std::string("prMixAlpha: component '")+name+"' twu needs "+k);
    for(const char* k:{"c1","c2","c3"}) if(c.has(k)) cfFatal(std::string("prMixAlpha: component '")+name+"' twu must not set "+k);
    cc.L0=getOpt("L0",0); cc.M0=getOpt("M0",0); cc.N0=getOpt("N0",0);
    cc.L1=getOpt("L1",0); cc.M1=getOpt("M1",0); cc.N1=getOpt("N1",0);
    if(!(cc.M0>0)||!(cc.N0>0)||!(cc.M1>0)||!(cc.N1>0)) cfFatal("prMixAlpha: component '"+name+"' twu requires M,N > 0");
   }
   cs.push_back(cc);
  }
  size_t n=cs.size(); double sumx=0; for(const auto& c:cs) sumx+=c.x;
  if(std::abs(sumx-1.0)>1e-9) cfFatal("prMixAlpha: mole fractions must sum to 1");
  std::vector<double> kij(n*n,0.0);
  if(d.has("kij")){
   const std::vector<double> kv=d.getScalarList("kij");
   if(kv.size()!=n*n) cfFatal("prMixAlpha: kij must be n x n");
   for(size_t i=0;i<n*n;++i) if(!std::isfinite(kv[i])||std::abs(kv[i])>1.0) cfFatal("prMixAlpha: kij must be finite in [-1,1]");
   for(size_t i=0;i<n;++i) for(size_t j=0;j<n;++j){
    if(std::abs(kv[i*n+j]-kv[j*n+i])>1e-12) cfFatal("prMixAlpha: kij must be symmetric");
    if(i==j&&std::abs(kv[i*n+j])>1e-12) cfFatal("prMixAlpha: kij diagonal must be zero");
   }
   kij=kv;
  }
  for(auto& c:cs){
   double Tr=T/c.Tc, sq=std::sqrt(Tr);
   if(c.alphaModel=="classic"){
    double kappa=0.37464+1.54226*c.omega-0.26992*c.omega*c.omega;
    double m=1.0+kappa*(1.0-sq);
    c.alpha=m*m; c.dalpha=-m*kappa/std::sqrt(T*c.Tc);
   }else if(c.alphaModel=="mathiasCopeman"){
    double f;
    if(Tr<=1.0){ double u=1.0-sq; f=1.0+c.c1*u+c.c2*u*u+c.c3*u*u*u; double df=-c.c1-2.0*c.c2*u-3.0*c.c3*u*u; c.alpha=f*f; c.dalpha=2.0*f*df/(2.0*std::sqrt(T*c.Tc)); }
    else { double u=1.0-sq; f=1.0+c.c1*u+c.c2*u*u; double df=-c.c1-2.0*c.c2*u; c.alpha=f*f; c.dalpha=2.0*f*df/(2.0*std::sqrt(T*c.Tc)); }
   }else{
    auto twu=[&](double L,double M,double N,double& a,double& da){
     double trNM=std::pow(Tr,N*M);
     a=std::pow(Tr,N*(M-1.0))*std::exp(L*(1.0-trNM));
     double dlna=(N*(M-1.0)-L*N*M*trNM)/T;
     da=a*dlna;
    };
    double a0,da0,a1,da1; twu(c.L0,c.M0,c.N0,a0,da0); twu(c.L1,c.M1,c.N1,a1,da1);
    c.alpha=a0+c.omega*(a1-a0); c.dalpha=da0+c.omega*(da1-da0);
   }
   c.ac=0.45724*kR*kR*c.Tc*c.Tc/c.Pc; c.bi=0.07780*kR*c.Tc/c.Pc;
   c.ai=c.ac*c.alpha; c.dai=c.ac*c.dalpha;
   if(!(c.alpha>0)||!std::isfinite(c.alpha+c.dalpha+c.ai+c.dai)) cfFatal("prMixAlpha: invalid alpha for component '"+c.name+"'");
  }
  double am=0,bm=0,dam=0; std::vector<double> aij(n*n);
  for(size_t i=0;i<n;++i){
   for(size_t j=0;j<n;++j){
    double aijv=(1.0-kij[i*n+j])*std::sqrt(cs[i].ai*cs[j].ai); aij[i*n+j]=aijv;
    am+=cs[i].x*cs[j].x*aijv;
    double dij=(1.0-kij[i*n+j])*(cs[i].dai*cs[j].ai+cs[i].ai*cs[j].dai)/(2.0*std::sqrt(cs[i].ai*cs[j].ai));
    dam+=cs[i].x*cs[j].x*dij;
   }
   bm+=cs[i].x*cs[i].bi;
  }
  if(!(am>0)||!(bm>0)||!std::isfinite(am+bm+dam)) cfFatal("prMixAlpha: invalid mixture a/b");
  double A=am*p/(kR*kR*T*T), B=bm*p/(kR*T);
  double c2=-(1.0-B), c1=A-3.0*B*B-2.0*B, c0=-(A*B-B*B-B*B*B);
  std::vector<double> pos;
  for(double z:cubicRoots(c2,c1,c0,B)) if(std::isfinite(z)&&z>B) pos.push_back(z);
  if(pos.empty()) cfFatal("prMixAlpha: no physical positive Z root");
  std::sort(pos.begin(),pos.end());
  double Z=(phase=="gas")?pos.back():pos.front();
  double v=Z*kR*T/p;
  double pCheck=kR*T/(v-bm)-am/(v*(v+bm)+bm*(v-bm));
  double relPErr=(pCheck-p)/p;
  double zResidual=Z*Z*Z+c2*Z*Z+c1*Z+c0;
  std::cout<<"prMixAlpha: n "<<n<<" T "<<num(T)<<" p "<<num(p)<<" phase "<<phase<<" R "<<num(kR)<<"\n";
  std::cout<<"prMixAlpha: a "<<num(am)<<" b "<<num(bm)<<" dAdT "<<num(dam)<<" A "<<num(A)<<" B "<<num(B)<<" Z "<<num(Z)<<" v "<<num(v)<<" pCheck "<<num(pCheck)<<" relPError "<<num(relPErr)<<" zResidual "<<num(zResidual)<<"\n";
  for(size_t i=0;i<n;++i){
   double sia=0; for(size_t j=0;j<n;++j) sia+=cs[j].x*aij[i*n+j];
   std::cout<<"prMixAlpha component "<<cs[i].name<<" model "<<cs[i].alphaModel<<" alpha "<<num(cs[i].alpha)<<" dAlphaDT "<<num(cs[i].dalpha)<<" aii "<<num(cs[i].ai)<<" bi "<<num(cs[i].bi)<<" sumXaij "<<num(sia)<<"\n";
  }
 }catch(const std::exception& e){std::cerr<<"prMixAlpha fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}