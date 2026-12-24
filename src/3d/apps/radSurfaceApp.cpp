// chflow-3d-rad-surface (5.637 RADSURF): gray diffuse surface radiation network (radiosity) point kernel.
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
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-rad-surface <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("radSurface")) cfFatal("radSurface: needs a radSurface{} declaration");
  const Dictionary& d=cd.getDict("radSurface");
  for(const auto& k:d.keys()) if(k!="n"&&k!="areas"&&k!="temps"&&k!="emissivities"&&k!="viewFactors") cfFatal("radSurface: unknown key '"+k+"'");
  for(const char* k:{"n","areas","temps","emissivities","viewFactors"}) if(!d.has(k)) cfFatal(std::string("radSurface: needs ")+k);
  double nn=d.getScalar("n");
  if(!std::isfinite(nn)||std::floor(nn)!=nn||nn<2||nn>20) cfFatal("radSurface: n must be an integer in [2,20]");
  int N=static_cast<int>(nn);
  std::vector<double> A=d.getScalarList("areas"), T=d.getScalarList("temps"), e=d.getScalarList("emissivities"), F=d.getScalarList("viewFactors");
  if(static_cast<int>(A.size())!=N||static_cast<int>(T.size())!=N||static_cast<int>(e.size())!=N) cfFatal("radSurface: areas, temps and emissivities lengths must equal n");
  if(static_cast<int>(F.size())!=N*N) cfFatal("radSurface: viewFactors must contain n*n row-major entries");
  for(int i=0;i<N;++i){
   if(!std::isfinite(A[i]+T[i]+e[i])||!(A[i]>0)||!(T[i]>0)||!(e[i]>0)||!(e[i]<=1)) cfFatal("radSurface: areas/temps positive and emissivities in (0,1]");
   double row=0; for(int j=0;j<N;++j){ double f=F[i*N+j]; if(!std::isfinite(f)||f<0) cfFatal("radSurface: view factors must be non-negative finite"); row+=f; }
   if(std::fabs(row-1.0)>1e-8) cfFatal("radSurface: view factor rows must sum to 1");
  }
  for(int i=0;i<N;++i) for(int j=0;j<N;++j){
   double lhs=A[i]*F[i*N+j], rhs=A[j]*F[j*N+i];
   if(std::fabs(lhs-rhs)>1e-8*(A[i]+A[j])) cfFatal("radSurface: view factors must satisfy area reciprocity");
  }
  const double sigma=5.670374419e-8;
  std::vector<std::vector<double>> M(N,std::vector<double>(N+1,0.0));
  std::vector<double> Eb(N);
  for(int i=0;i<N;++i){ Eb[i]=sigma*T[i]*T[i]*T[i]*T[i]; for(int j=0;j<N;++j) M[i][j]=(i==j?1.0:0.0)-(1.0-e[i])*F[i*N+j]; M[i][N]=e[i]*Eb[i]; }
  for(int col=0;col<N;++col){
   int piv=col; for(int r=col+1;r<N;++r) if(std::fabs(M[r][col])>std::fabs(M[piv][col])) piv=r;
   if(std::fabs(M[piv][col])<1e-14) cfFatal("radSurface: radiosity matrix is singular");
   if(piv!=col) std::swap(M[piv],M[col]);
   double pv=M[col][col];
   for(int r=0;r<N;++r){ if(r==col) continue; double fac=M[r][col]/pv; if(fac==0) continue; for(int c=col;c<=N;++c) M[r][c]-=fac*M[col][c]; }
  }
  std::vector<double> J(N), q(N);
  for(int i=0;i<N;++i) J[i]=M[i][N]/M[i][i];
  double sumQ=0, maxRes=0;
  for(int i=0;i<N;++i){
   double gi=0; for(int j=0;j<N;++j) gi+=F[i*N+j]*J[j];
   q[i]=A[i]*(J[i]-gi); sumQ+=q[i];
   double res=0; for(int j=0;j<N;++j) res+=((i==j?1.0:0.0)-(1.0-e[i])*F[i*N+j])*J[j]; res-=e[i]*Eb[i];
   maxRes=std::max(maxRes,std::fabs(res));
  }
  if(!std::isfinite(sumQ+maxRes)) cfFatal("radSurface: result is not finite");
  std::cout<<"radSurface: n "<<N<<" sumQ "<<num(sumQ)<<" maxResidual "<<num(maxRes)<<" areaSum "<<num([&]{double s=0;for(double a:A)s+=a;return s;}())<<"\n";
  for(int i=0;i<N;++i) std::cout<<"radSurface: J "<<i<<" "<<num(J[i])<<"\n";
  for(int i=0;i<N;++i) std::cout<<"radSurface: q "<<i<<" "<<num(q[i])<<"\n";
 }catch(const std::exception& e){std::cerr<<"radSurface fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}