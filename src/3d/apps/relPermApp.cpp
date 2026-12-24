// chflow-3d-rel-perm (5.618 RELPERM): Brooks-Corey relative permeability and capillary pressure.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-rel-perm <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("relPerm")) cfFatal("relPerm: needs a relPerm{} declaration");
  const Dictionary& d=cd.getDict("relPerm");
  for(const auto& k:d.keys()) if(k!="sw"&&k!="swirr"&&k!="sor"&&k!="krwMax"&&k!="kroMax"&&k!="nw"&&k!="no"&&k!="pe"&&k!="lambda") cfFatal("relPerm: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("relPerm: needs ")+k); return d.getScalar(k); };
  double sw=need("sw"),swi=need("swirr"),sor=need("sor"),kwm=need("krwMax"),kom=need("kroMax"),nw=need("nw"),no=need("no"),pe=need("pe"),lam=need("lambda");
  if(!(swi>=0&&sor>=0&&swi+sor<1&&kwm>0&&kom>0&&nw>0&&no>0&&pe>0&&lam>0&&sw>=swi&&sw<=1.0-sor)||!std::isfinite(sw+swi+sor+kwm+kom+nw+no+pe+lam)) cfFatal("relPerm: sw in [swirr,1-sor], swirr+sor<1, kr*/n*/pe/lambda>0");
  double Se=(sw-swi)/(1.0-swi-sor);
  double krw=kwm*std::pow(Se,nw);
  double kro=kom*std::pow(1.0-Se,no);
  double Pc=pe*std::pow(Se,-1.0/lam);
  std::cout<<"relPerm: sw "<<num(sw)<<" swirr "<<num(swi)<<" sor "<<num(sor)<<" krwMax "<<num(kwm)<<" kroMax "<<num(kom)<<" nw "<<num(nw)<<" no "<<num(no)<<" pe "<<num(pe)<<" lambda "<<num(lam)<<"\n";
  std::cout<<"relPerm: Se "<<num(Se)<<" krw "<<num(krw)<<" kro "<<num(kro)<<" Pc "<<num(Pc)<<"\n";
 }catch(const std::exception& e){std::cerr<<"relPerm fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
