// chflow-3d-nonconforming (5.631 NONCONF): 2:1 coarse/fine interface conservative transfer point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/NonConformingSolver.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-nonconforming <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("nonConforming")) cfFatal("nonConforming: needs a nonConforming{} declaration");
  const Dictionary& d=cd.getDict("nonConforming");
  for(const auto& k:d.keys()) if(k!="coarseCount"&&k!="coarse"&&k!="fine"&&k!="solve"&&k!="diffusivity"&&k!="leftValue"&&k!="rightValue"&&k!="tol"&&k!="maxIter"&&k!="schur") cfFatal("nonConforming: unknown key '"+k+"'");
  if(!d.has("coarseCount")||!d.has("coarse")||!d.has("fine")) cfFatal("nonConforming: needs coarseCount, coarse and fine");
  double nc=d.getScalar("coarseCount");
  if(!std::isfinite(nc)||std::floor(nc)!=nc||nc<1||nc>100000) cfFatal("nonConforming: coarseCount must be a positive integer");
  int N=static_cast<int>(nc);
  std::vector<double> coarse=d.getScalarList("coarse"), fine=d.getScalarList("fine");
  if(static_cast<int>(coarse.size())!=N) cfFatal("nonConforming: coarse length must equal coarseCount");
  if(static_cast<int>(fine.size())!=2*N) cfFatal("nonConforming: fine length must equal 2*coarseCount");
  for(double v:coarse) if(!std::isfinite(v)) cfFatal("nonConforming: coarse values must be finite");
  for(double v:fine) if(!std::isfinite(v)) cfFatal("nonConforming: fine values must be finite");
  std::vector<double> c2f(2*N), f2c(N);
  double sumC=0,sumF=0;
  for(int k=0;k<2*N;++k){ c2f[k]=coarse[k/2]; sumF+=0.5*c2f[k]; }
  for(int j=0;j<N;++j){ sumC+=coarse[j]; f2c[j]=0.5*(fine[2*j]+fine[2*j+1]); }
  double sumFine=0,sumCP=0,mismatch=0;
  for(double v:fine) sumFine+=0.5*v;
  for(int j=0;j<N;++j){ sumCP+=f2c[j]; mismatch+=std::fabs(coarse[j]-f2c[j]); }
  double resCF=sumF-sumC, resFC=sumCP-sumFine;
  std::cout<<"nonConforming: coarseCount "<<N<<" fineCount "<<(2*N)<<"\n";
  std::cout<<"nonConforming: c2f sums "<<num(sumC)<<" "<<num(sumF)<<" residual "<<num(resCF)<<"\n";
  for(int k=0;k<2*N;++k) std::cout<<"nonConforming: c2f "<<k<<" "<<num(c2f[k])<<"\n";
  std::cout<<"nonConforming: f2c sums "<<num(sumFine)<<" "<<num(sumCP)<<" residual "<<num(resFC)<<"\n";
  for(int j=0;j<N;++j) std::cout<<"nonConforming: f2c "<<j<<" "<<num(f2c[j])<<"\n";
  std::cout<<"nonConforming: mismatch "<<num(mismatch)<<"\n";
  if(d.has("solve")){
   auto w=d.getWord("solve"); if(w!="true"&&w!="false") cfFatal("nonConforming: solve must be true or false");
   if(w=="true"){
    NonConformingOptions o; o.coarseCount=N; o.fineCount=2*N;
    o.diffusivity=d.getScalarOr("diffusivity",o.diffusivity);
    o.leftValue=d.getScalarOr("leftValue",o.leftValue);
    o.rightValue=d.getScalarOr("rightValue",o.rightValue);
    o.tol=d.getScalarOr("tol",o.tol);
    o.maxIter=static_cast<int>(d.getScalarOr("maxIter",o.maxIter));
    if(d.has("schur")){
     auto sw=d.getWord("schur");
     if(sw!="true"&&sw!="false") cfFatal("nonConforming: schur must be true or false");
     o.schur=(sw=="true");
    }
    const NonConformingResult r=solveNonConformingDiffusion(o);
    std::cout<<"nonConforming solver: iterations "<<r.iterations<<" converged "<<(r.converged?1:0)<<" jump "<<num(r.interfaceJump)<<" residual "<<num(r.fluxResidual)<<" schur "<<(o.schur?1:0)<<"\n";
    for(std::size_t i=0;i<r.coarse.size();++i) std::cout<<"nonConforming solver coarse "<<i<<" "<<num(r.coarse[i])<<"\n";
    for(std::size_t i=0;i<r.fine.size();++i) std::cout<<"nonConforming solver fine "<<i<<" "<<num(r.fine[i])<<"\n";
   }
  }
 }catch(const std::exception& e){std::cerr<<"nonConforming fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}