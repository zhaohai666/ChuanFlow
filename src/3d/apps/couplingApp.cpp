// chflow-3d-coupling (5.614 COUPLING): Aitken-accelerated bidirectional heat-coupling kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-coupling <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("coupling")) cfFatal("coupling: needs a coupling{} declaration");
  const Dictionary& d=cd.getDict("coupling");
  for(const auto& k:d.keys()) if(k!="h"&&k!="eps"&&k!="Ts0"&&k!="Tf0"&&k!="tol"&&k!="maxIter") cfFatal("coupling: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("coupling: needs ")+k); return d.getScalar(k); };
  double h=need("h"),eps=need("eps"),Ts0=need("Ts0"),Tf0=need("Tf0"),tol=need("tol"),maxIter=need("maxIter");
  if(!(h>0)||!(eps>=0)||!(tol>0)||!(maxIter>=1)||!(maxIter==std::floor(maxIter))||!std::isfinite(h+eps+Ts0+Tf0+tol+maxIter)) cfFatal("coupling: h>0, eps>=0, tol>0, maxIter integer >=1");
  auto flux=[&](double Ts,double Tf){ return h*(Ts-Tf)+eps*(std::pow(Ts,4)-std::pow(Tf,4)); };
  // One Picard sweep of the bidirectional solid/fluid energy exchange.
  auto sweep=[&](double Ts){ double q=0.0; double Tf=Tf0; for(int k=0;k<200;++k){ q=flux(Ts,Tf); Tf=Tf0+q; } double Tsn=Ts0-q; return std::pair<double,double>(Tsn,Tf); };
  double Ts=Ts0,Tf=Tf0,q=0.0,omega=1.0; int it=0; double res=1.0;
  double oldR=0.0;
  for(it=1;it<=int(maxIter);++it){
   auto pr=sweep(Ts); double Tsn=pr.first; double r=Tsn-Ts; res=std::fabs(r);
   if(it>1){ double denom=r-oldR; double a=(denom!=0.0)? -omega*oldR/denom : omega; a=std::max(-2.0,std::min(2.0,a)); if(std::fabs(a)<0.05) a=(a<0.0?-0.05:0.05); omega=a; }
   oldR=r;
   if(res<tol){ Ts=Tsn; Tf=pr.second; q=flux(Ts,Tf); break; }
   Ts=Ts+omega*r; auto p2=sweep(Ts); Tf=p2.second; q=flux(Ts,Tf);
   if(res<tol) break;
  }
  auto fin=sweep(Ts); res=std::fabs(fin.first-Ts); Tf=fin.second; q=flux(Ts,Tf);
  bool converged=(res<tol);
  std::cout<<"coupling: Ts "<<num(Ts)<<" Tf "<<num(Tf)<<" q "<<num(q)<<" iters "<<it<<" omega "<<num(omega)<<" residual "<<num(res)<<" energyBalance "<<num((Ts+Tf)-(Ts0+Tf0))<<" converged "<<(converged?1:0)<<"\n";
  if(!converged){ std::cerr<<"coupling fatal: not converged within maxIter\n"; return 1; }
 }catch(const std::exception& e){std::cerr<<"coupling fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
