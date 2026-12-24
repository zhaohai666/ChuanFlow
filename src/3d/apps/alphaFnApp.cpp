// chflow-3d-alpha-fn (5.627 ALPHA): Mathias-Copeman / Twu alpha point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <set>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-alpha-fn <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("alphaFn")) cfFatal("alphaFn: needs an alphaFn{} declaration");
  const Dictionary& d=cd.getDict("alphaFn");
  if(!d.has("model")) cfFatal("alphaFn: needs model");
  const std::string model=d.getWord("model");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("alphaFn: needs ")+k); return d.getScalar(k); };
  double Tc=need("Tc"),T=need("T");
  if(!(Tc>0&&T>0)||!std::isfinite(Tc+T)) cfFatal("alphaFn: Tc and T must be positive finite");
  double Tr=T/Tc, alpha=0, dAlpha=0;
  if(model=="mathiasCopeman"){
   for(const auto& k:d.keys()) if(k!="model"&&k!="Tc"&&k!="T"&&k!="c1"&&k!="c2"&&k!="c3") cfFatal("alphaFn: unknown key '"+k+"'");
   double c1=need("c1"),c2=need("c2"),c3=d.has("c3")?d.getScalar("c3"):0.0;
   if(!std::isfinite(c1+c2+c3)) cfFatal("alphaFn: c1/c2/c3 must be finite");
   double sq=std::sqrt(Tr), u=1.0-sq, f=1.0+c1*u+c2*u*u+c3*u*u*u;
   alpha=f*f;
   double dfdT=-(c1+2.0*c2*u+3.0*c3*u*u)/(2.0*std::sqrt(T*Tc));
   dAlpha=2.0*f*dfdT;
  }else if(model=="twu"){
   for(const auto& k:d.keys()) if(k!="model"&&k!="Tc"&&k!="T"&&k!="omega"&&k!="L0"&&k!="M0"&&k!="N0"&&k!="L1"&&k!="M1"&&k!="N1") cfFatal("alphaFn: unknown key '"+k+"'");
   double omega=need("omega"),L0=need("L0"),M0=need("M0"),N0=need("N0"),L1=need("L1"),M1=need("M1"),N1=need("N1");
   if(!std::isfinite(omega+L0+M0+N0+L1+M1+N1)||M0<=0||M1<=0||N0<=0||N1<=0) cfFatal("alphaFn: Twu parameters must be finite with M/N>0");
   auto arm=[&](double L,double M,double N,double& a,double& dl){
    double p=N*M; a=std::pow(Tr,N*(M-1.0))*std::exp(L*(1.0-std::pow(Tr,p)));
    dl=(N*(M-1.0)-L*N*M*std::pow(Tr,p))/T;
   };
   double a0,d0,a1,d1; arm(L0,M0,N0,a0,d0); arm(L1,M1,N1,a1,d1);
   alpha=a0+omega*(a1-a0);
   dAlpha=a0*d0+omega*(a1*d1-a0*d0);
  }else cfFatal("alphaFn: unknown model '"+model+"'");
  if(!std::isfinite(alpha)||!(alpha>0)) cfFatal("alphaFn: alpha must be positive finite");
  std::cout<<"alphaFn: model "<<model<<" Tc "<<num(Tc)<<" T "<<num(T)<<" Tr "<<num(Tr)<<"\n";
  std::cout<<"alphaFn: alpha "<<num(alpha)<<" dAlphaDT "<<num(dAlpha)<<"\n";
 }catch(const std::exception& e){std::cerr<<"alphaFn fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}