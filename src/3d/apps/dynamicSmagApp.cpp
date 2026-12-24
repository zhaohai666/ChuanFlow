// chflow-3d-dynamic-smag (5.629 DYNSMAG): Lilly dynamic Smagorinsky coefficient on 1D periodic 2-component flow.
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
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-dynamic-smag <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("dynamicSmag")) cfFatal("dynamicSmag: needs a dynamicSmag{} declaration");
  const Dictionary& d=cd.getDict("dynamicSmag");
  for(const auto& k:d.keys()) if(k!="u"&&k!="v"&&k!="dx"&&k!="delta"&&k!="testRatio") cfFatal("dynamicSmag: unknown key '"+k+"'");
  if(!d.has("u")||!d.has("v")||!d.has("dx")||!d.has("delta")||!d.has("testRatio")) cfFatal("dynamicSmag: needs u, v, dx, delta, testRatio");
  std::vector<double> u=d.getScalarList("u"), v=d.getScalarList("v");
  int n=static_cast<int>(u.size());
  if(n<8||static_cast<int>(v.size())!=n) cfFatal("dynamicSmag: u and v must have equal length >= 8");
  for(int i=0;i<n;++i) if(!std::isfinite(u[i])||!std::isfinite(v[i])) cfFatal("dynamicSmag: velocity values must be finite");
  double dx=d.getScalar("dx"), delta=d.getScalar("delta"), ratio=d.getScalar("testRatio");
  if(!(dx>0&&delta>0&&ratio>=1)||!std::isfinite(dx+delta+ratio)) cfFatal("dynamicSmag: dx/delta>0 and testRatio>=1 required");
  int W=std::max(1,static_cast<int>(std::llround(ratio*delta/dx)));
  if(W%2==0) ++W;
  if(W>=n) cfFatal("dynamicSmag: test filter width must be smaller than the periodic length");
  int r=W/2;
  auto tf=[&](const std::vector<double>& a){ std::vector<double> o(n,0.0); for(int i=0;i<n;++i){ double s=0; for(int k=-r;k<=r;++k) s+=a[((i+k)%n+n)%n]; o[i]=s/double(W);} return o; };
  auto der=[&](const std::vector<double>& a){ std::vector<double> o(n,0.0); for(int i=0;i<n;++i) o[i]=(a[(i+1)%n]-a[(i+n-1)%n])/(2.0*dx); return o; };
  auto du=der(u), dv=der(v);
  std::vector<double> S11=du,S12(n),Smag(n),F11(n),F12(n);
  for(int i=0;i<n;++i){ S12[i]=0.5*dv[i]; Smag[i]=std::sqrt(2.0*(S11[i]*S11[i]+2.0*S12[i]*S12[i])); F11[i]=Smag[i]*S11[i]; F12[i]=Smag[i]*S12[i]; }
  auto tu=tf(u), tv=tf(v), tF11=tf(F11), tF12=tf(F12);
  auto tdu=der(tu), tdv=der(tv);
  std::vector<double> tS11=tdu,tS12(n),tSmag(n);
  for(int i=0;i<n;++i){ tS12[i]=0.5*tdv[i]; tSmag[i]=std::sqrt(2.0*(tS11[i]*tS11[i]+2.0*tS12[i]*tS12[i])); }
  std::vector<double> u2(n),v2(n),uv(n); for(int i=0;i<n;++i){ u2[i]=u[i]*u[i]; v2[i]=v[i]*v[i]; uv[i]=u[i]*v[i]; }
  auto tu2=tf(u2), tv2=tf(v2), tuv=tf(uv);
  double numsum=0, densum=0, L11m=0, M11m=0, L12m=0, M12m=0, L22m=0;
  for(int i=0;i<n;++i){
   double M11=2.0*delta*delta*(tF11[i]-ratio*ratio*tSmag[i]*tS11[i]);
   double M12=2.0*delta*delta*(tF12[i]-ratio*ratio*tSmag[i]*tS12[i]);
   double L11=tu2[i]-tu[i]*tu[i], L12=tuv[i]-tu[i]*tv[i], L22=tv2[i]-tv[i]*tv[i];
   numsum+=L11*M11+2.0*L12*M12; densum+=M11*M11+2.0*M12*M12;
   L11m+=L11; M11m+=M11; L12m+=L12; M12m+=M12; L22m+=L22;
  }
  if(!(densum>1e-300)||!std::isfinite(numsum+densum)) cfFatal("dynamicSmag: degenerate model contraction");
  double Cs2=numsum/densum;
  double Cs=(Cs2>=0)?std::sqrt(Cs2):-std::sqrt(-Cs2);
  std::cout<<"dynamicSmag: cells "<<n<<" dx "<<num(dx)<<" delta "<<num(delta)<<" testRatio "<<num(ratio)<<" width "<<W<<"\n";
  std::cout<<"dynamicSmag: Cs2 "<<num(Cs2)<<" Cs "<<num(Cs)<<" num "<<num(numsum)<<" den "<<num(densum)<<" L11mean "<<num(L11m/n)<<" L22mean "<<num(L22m/n)<<" L12mean "<<num(L12m/n)<<" M11mean "<<num(M11m/n)<<" M12mean "<<num(M12m/n)<<"\n";
 }catch(const std::exception& e){std::cerr<<"dynamicSmag fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}