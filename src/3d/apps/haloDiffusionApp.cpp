// chflow-3d-halo-diffusion (5.642 HALODIFF): 1D periodic halo-exchange diffusion parity anchor (serial MPI emulation).
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace {
std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); }
int asInt(double v,const char* name,int lo){ if(!std::isfinite(v)||std::floor(v)!=v||v<lo||v>1e8) cfFatal(std::string("haloDiffusion: ")+name+" must be an integer >= "+std::to_string(lo)); return static_cast<int>(v); }
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-halo-diffusion <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("haloDiffusion")) cfFatal("haloDiffusion: needs a haloDiffusion{} declaration");
  const Dictionary& d=cd.getDict("haloDiffusion");
  for(const auto& k:d.keys()) if(k!="cells"&&k!="ranks"&&k!="guard"&&k!="diffusivity"&&k!="dt"&&k!="steps"&&k!="values") cfFatal("haloDiffusion: unknown key '"+k+"'");
  for(const char* k:{"cells","ranks","guard","diffusivity","dt","steps","values"}) if(!d.has(k)) cfFatal(std::string("haloDiffusion: needs ")+k);
  int N=asInt(d.getScalar("cells"),"cells",2), P=asInt(d.getScalar("ranks"),"ranks",1), g=asInt(d.getScalar("guard"),"guard",1), steps=asInt(d.getScalar("steps"),"steps",0);
  double D=d.getScalar("diffusivity"), dt=d.getScalar("dt");
  if(!std::isfinite(D)||D<0) cfFatal("haloDiffusion: diffusivity must be finite >= 0");
  if(!std::isfinite(dt)||!(dt>0)) cfFatal("haloDiffusion: dt must be finite > 0");
  if(D*dt>0.5+1e-12) cfFatal("haloDiffusion: explicit scheme unstable (diffusivity*dt > 0.5)");
  if(N%P!=0) cfFatal("haloDiffusion: cells must be divisible by ranks");
  int L=N/P;
  if(g>L) cfFatal("haloDiffusion: guard must not exceed cells per rank");
  std::vector<double> vals=d.getScalarList("values");
  if(static_cast<int>(vals.size())!=N) cfFatal("haloDiffusion: values length must equal cells");
  for(double x:vals) if(!std::isfinite(x)) cfFatal("haloDiffusion: values must be finite");
  std::vector<double> ser=vals;
  std::vector<std::vector<double>> own(P,std::vector<double>(L));
  for(int r=0;r<P;++r) for(int i=0;i<L;++i) own[r][i]=vals[r*L+i];
  double c=D*dt;
  long long msgs=0, msgVals=0;
  for(int step=0;step<steps;++step){
   std::vector<double> nextSer(N);
   for(int i=0;i<N;++i) nextSer[i]=ser[i]+c*(ser[(i-1+N)%N]-2.0*ser[i]+ser[(i+1)%N]);
   ser=nextSer;
   std::vector<std::vector<double>> gl(P,std::vector<double>(g)), gr(P,std::vector<double>(g));
   for(int r=0;r<P;++r){
    int start=r*L, end=start+L;
    for(int k=0;k<g;++k){
     int posL=(start-1-k+N*4)%N; int ownerL=posL/L, idxL=posL%L;
     int posR=(end+k)%N; int ownerR=posR/L, idxR=posR%L;
     gl[r][k]=own[ownerL][idxL]; gr[r][k]=own[ownerR][idxR];
    }
   }
   msgs+=2LL*P; msgVals+=2LL*P*g;
   std::vector<std::vector<double>> nw(P,std::vector<double>(L));
   for(int r=0;r<P;++r) for(int i=0;i<L;++i){
    double l=(i==0)?gl[r][0]:own[r][i-1];
    double rr=(i==L-1)?gr[r][0]:own[r][i+1];
    nw[r][i]=own[r][i]+c*(l-2.0*own[r][i]+rr);
   }
   own.swap(nw);
  }
  std::vector<double> gathered(N); double sumFinal=0, serialChecksum=0, maxDiff=0;
  for(int r=0;r<P;++r) for(int i=0;i<L;++i) gathered[r*L+i]=own[r][i];
  for(int i=0;i<N;++i){ maxDiff=std::max(maxDiff,std::abs(gathered[i]-ser[i])); sumFinal+=gathered[i]; serialChecksum+=ser[i]; }
  double sumInit=0; for(double x:vals) sumInit+=x;
  double consErr=std::abs(sumFinal-sumInit);
  std::cout<<"haloDiffusion: cells "<<N<<" ranks "<<P<<" local "<<L<<" guard "<<g<<" steps "<<steps<<" diffusivity "<<num(D)<<" dt "<<num(dt)<<" c "<<num(c)<<" maxDifference "<<num(maxDiff)<<" serialChecksum "<<num(serialChecksum)<<" parallelChecksum "<<num(sumFinal)<<" sumInitial "<<num(sumInit)<<" sumFinal "<<num(sumFinal)<<" conservationError "<<num(consErr)<<" haloMessages "<<msgs<<" haloValues "<<msgVals<<"\n";
 }catch(const std::exception& e){std::cerr<<"haloDiffusion fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}