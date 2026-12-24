// chflow-3d-prism-layer (5.621 PRISM): inflation layer stack geometric growth.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
#include "cf/fvm/PrismLayerMesh.h"
#include <array>
#include <vector>
using namespace cf;
namespace { std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); } }
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-prism-layer <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("prism")) cfFatal("prism: needs a prism{} declaration");
  const Dictionary& d=cd.getDict("prism");
  for(const auto& k:d.keys()) if(k!="firstHeight"&&k!="growthRatio"&&k!="nLayers"&&k!="output"&&k!="base"&&k!="nx"&&k!="ny"&&k!="surface") cfFatal("prism: unknown key '"+k+"'");
  auto need=[&](const char* k){ if(!d.has(k)) cfFatal(std::string("prism: needs ")+k); return d.getScalar(k); };
  double h1=need("firstHeight"),r=need("growthRatio"),n=need("nLayers");
  if(!(h1>0&&r>=1&&n>=1&&n==std::floor(n)&&n<=1000)||!std::isfinite(h1+r+n)) cfFatal("prism: firstHeight>0, growthRatio>=1, nLayers integer in [1,1000]");
  int N=int(n); double total=0,h=h1;
  for(int i=0;i<N;++i){ total+=h; if(i==N-1) break; h*=r; }
  double last=h;
  double avg=r>1? std::pow(r,(N-1)/2.0):1.0;
  std::cout<<"prism: firstHeight "<<num(h1)<<" growthRatio "<<num(r)<<" nLayers "<<N<<"\n";
  std::cout<<"prism: totalThickness "<<num(total)<<" lastHeight "<<num(last)<<" meanHeight "<<num(total/N)<<" avgGrowth "<<num(avg)<<"\n";
  if(d.has("surface")){
   const Dictionary& sd=d.getDict("surface");
   for(const auto& k:sd.keys()) if(k!="vertices"&&k!="triangles") cfFatal("prism: surface unknown key '"+k+"'");
   if(!sd.has("vertices")||!sd.has("triangles")) cfFatal("prism: surface needs vertices and triangles");
   const auto vr=sd.getScalarList("vertices"), tr=sd.getScalarList("triangles");
   if(vr.size()%3!=0||vr.size()<9) cfFatal("prism: surface vertices must be x y z triples (>=3 vertices)");
   if(tr.empty()||tr.size()%3!=0) cfFatal("prism: surface triangles must be index triples");
   SurfacePrismOptions so;
   for(std::size_t i=0;i+2<vr.size();i+=3) so.vertices.push_back(Vector{vr[i],vr[i+1],vr[i+2]});
   for(std::size_t i=0;i<tr.size();i+=3){
    const double a=tr[i],b2=tr[i+1],c=tr[i+2];
    if(std::floor(a)!=a||std::floor(b2)!=b2||std::floor(c)!=c) cfFatal("prism: surface triangle index must be integer");
    so.triangles.push_back({static_cast<int>(a),static_cast<int>(b2),static_cast<int>(c)});
   }
   so.nLayers=N; so.firstHeight=h1; so.growthRatio=r;
   so.output=d.getWordOr("output","surfacePrism.msh");
   const double written=writeSurfacePrismLayerGmsh(so);
   std::cout<<"prism surface: vertices "<<so.vertices.size()<<" triangles "<<so.triangles.size()<<" prisms "<<(so.triangles.size()*static_cast<std::size_t>(N))<<" thickness "<<num(written)<<" mesh "<<so.output<<"\n";
   return 0;
  }
  if(d.has("output")){
   PrismLayerOptions po;
   po.firstHeight=h1; po.growthRatio=r; po.nLayers=N;
   po.output=d.getWord("output");
   po.nx=d.has("nx")?static_cast<int>(d.getScalar("nx")):4;
   po.ny=d.has("ny")?static_cast<int>(d.getScalar("ny")):2;
   if(d.has("base")){
    const Dictionary& b=d.getDict("base");
    for(const auto& k:b.keys()) if(k!="min"&&k!="max") cfFatal("prism: base unknown key '"+k+"'");
    auto vl=[&](const char* k){ auto v=b.getScalarList(k); if(v.size()!=3) cfFatal(std::string("prism: base ")+k+" needs 3 values"); return Vector{v[0],v[1],v[2]}; };
    po.lo=vl("min"); po.hi=vl("max");
   }
   const double written=writePrismLayerGmsh(po);
   std::cout<<"prism: mesh "<<po.output<<" nodes "<<((po.nx+1)*(po.ny+1)*(po.nLayers+1))<<" prisms "<<(2*po.nx*po.ny*po.nLayers)<<" thickness "<<num(written)<<"\n";
  }
 }catch(const std::exception& e){std::cerr<<"prism fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}
