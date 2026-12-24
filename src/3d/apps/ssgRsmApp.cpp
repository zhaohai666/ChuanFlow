// chflow-3d-ssg-rsm (5.636 SSG): Speziale-Sarkar-Gatski pressure-strain tensor point kernel.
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
struct Mat3{ double a[3][3]; };
Mat3 mul(const Mat3& A,const Mat3& B){ Mat3 C{}; for(int i=0;i<3;++i) for(int j=0;j<3;++j) for(int k=0;k<3;++k) C.a[i][j]+=A.a[i][k]*B.a[k][j]; return C; }
Mat3 symFrom6(const std::vector<double>& v){ Mat3 M{}; M.a[0][0]=v[0]; M.a[0][1]=M.a[1][0]=v[1]; M.a[0][2]=M.a[2][0]=v[2]; M.a[1][1]=v[3]; M.a[1][2]=M.a[2][1]=v[4]; M.a[2][2]=v[5]; return M; }
Mat3 skewFrom3(const std::vector<double>& v){ Mat3 M{}; M.a[0][1]=v[0]; M.a[1][0]=-v[0]; M.a[0][2]=v[1]; M.a[2][0]=-v[1]; M.a[1][2]=v[2]; M.a[2][1]=-v[2]; return M; }
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-ssg-rsm <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("ssg")) cfFatal("ssg: needs an ssg{} declaration");
  const Dictionary& d=cd.getDict("ssg");
  for(const auto& k:d.keys()) if(k!="k"&&k!="epsilon"&&k!="b"&&k!="S"&&k!="W") cfFatal("ssg: unknown key '"+k+"'");
  for(const char* k:{"k","epsilon","b","S","W"}) if(!d.has(k)) cfFatal(std::string("ssg: needs ")+k);
  double k=d.getScalar("k"), eps=d.getScalar("epsilon");
  if(!std::isfinite(k+eps)||!(k>0)||!(eps>0)) cfFatal("ssg: k and epsilon must be positive finite");
  std::vector<double> bv=d.getScalarList("b"), sv=d.getScalarList("S"), wv=d.getScalarList("W");
  if(bv.size()!=6||sv.size()!=6||wv.size()!=3) cfFatal("ssg: b and S need 6 entries, W needs 3");
  for(double x:bv) if(!std::isfinite(x)) cfFatal("ssg: b must be finite");
  for(double x:sv) if(!std::isfinite(x)) cfFatal("ssg: S must be finite");
  for(double x:wv) if(!std::isfinite(x)) cfFatal("ssg: W must be finite");
  Mat3 B=symFrom6(bv), S=symFrom6(sv), W=skewFrom3(wv);
  double trB=B.a[0][0]+B.a[1][1]+B.a[2][2], trS=S.a[0][0]+S.a[1][1]+S.a[2][2];
  if(std::fabs(trB)>1e-8) cfFatal("ssg: b must be traceless");
  if(std::fabs(trS)>1e-8) cfFatal("ssg: S must be traceless");
  double b11=0; for(int i=0;i<3;++i) for(int j=0;j<3;++j) b11+=B.a[i][j]*B.a[i][j];
  double bS=0; for(int i=0;i<3;++i) for(int j=0;j<3;++j) bS+=B.a[i][j]*S.a[i][j];
  const double C1=3.4,C2=4.2,C3=0.8,C3s=1.3,C4=1.25,C5=0.4;
  Mat3 B2=mul(B,B), BS=mul(B,S), SB=mul(S,B), BW=mul(B,W), WB=mul(W,B);
  Mat3 P{};
  for(int i=0;i<3;++i) for(int j=0;j<3;++j){
   double d=(i==j)?1.0:0.0;
   double ph=-C1*eps*B.a[i][j]+C2*eps*(B2.a[i][j]-b11/3.0*d);
   ph+=(C3-C3s*std::sqrt(b11))*k*S.a[i][j];
   ph+=C4*k*(BS.a[i][j]+SB.a[i][j]-2.0/3.0*bS*d);
   ph+=C5*k*(BW.a[i][j]-WB.a[i][j]);
   P.a[i][j]=ph;
  }
  double trP=P.a[0][0]+P.a[1][1]+P.a[2][2];
  std::cout<<"ssg: k "<<num(k)<<" epsilon "<<num(eps)<<" sqrtB "<<num(std::sqrt(b11))<<" bS "<<num(bS)<<" prod "<<num(-2.0*k*bS)<<"\n";
  for(int i=0;i<3;++i) for(int j=0;j<3;++j){
   int idx=-1; if(i==0&&j==0)idx=0; if(i==0&&j==1)idx=1; if(i==0&&j==2)idx=2; if(i==1&&j==1)idx=3; if(i==1&&j==2)idx=4; if(i==2&&j==2)idx=5;
   if(idx>=0) std::cout<<"ssg: phi "<<idx<<" "<<num(P.a[i][j])<<"\n";
  }
  std::cout<<"ssg: trace "<<num(trP)<<"\n";
 }catch(const std::exception& e){std::cerr<<"ssg fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}