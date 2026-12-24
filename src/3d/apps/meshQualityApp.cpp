// chflow-3d-mesh-quality (5.624 MESHQUAL): 2D triangle quality + edge-flip repair.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <vector>
#include <array>
#include <map>
#include <utility>
#include <algorithm>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace {
std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); }
struct Pt{double x,y;};
struct Tri{int v[3];};
double dist(const Pt&a,const Pt&b){return std::hypot(a.x-b.x,a.y-b.y);}
double area2(const Pt&a,const Pt&b,const Pt&c){return (b.x-a.x)*(c.y-a.y)-(b.y-a.y)*(c.x-a.x);}
double area(const std::vector<Pt>&p,const Tri&t){return 0.5*std::fabs(area2(p[t.v[0]],p[t.v[1]],p[t.v[2]]));}
double minAngleDeg(const std::vector<Pt>&p,const Tri&t){
 double ab=dist(p[t.v[0]],p[t.v[1]]),bc=dist(p[t.v[1]],p[t.v[2]]),ca=dist(p[t.v[2]],p[t.v[0]]);
 double sides[3]={ab,bc,ca}; double mn=180.0;
 for(int k=0;k<3;++k){double o=sides[k],b=sides[(k+1)%3],c=sides[(k+2)%3]; if(b<=0||c<=0) return 0.0; double cs=(b*b+c*c-o*o)/(2*b*c); cs=std::max(-1.0,std::min(1.0,cs)); mn=std::min(mn,std::acos(cs)*180.0/M_PI);}
 return mn;
}
double radiusRatio(const std::vector<Pt>&p,const Tri&t){
 double a=dist(p[t.v[1]],p[t.v[2]]),b=dist(p[t.v[2]],p[t.v[0]]),c=dist(p[t.v[0]],p[t.v[1]]);
 double A=area(p,t); double s=0.5*(a+b+c); return (a*b*c*s)/(4.0*A*A);
}
double pairMin(const std::vector<Pt>&p,const Tri&a,const Tri&b){return std::min(minAngleDeg(p,a),minAngleDeg(p,b));}
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-mesh-quality <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("meshQuality")) cfFatal("meshQuality: needs a meshQuality{} declaration");
  const Dictionary& d=cd.getDict("meshQuality");
  for(const auto& k:d.keys()) if(k!="nodes"&&k!="triangles") cfFatal("meshQuality: unknown key '"+k+"'");
  if(!d.has("nodes")||!d.has("triangles")) cfFatal("meshQuality: needs nodes and triangles");
  std::vector<double> nr=d.getScalarList("nodes"), tr=d.getScalarList("triangles");
  if(nr.size()<6||nr.size()%2!=0) cfFatal("meshQuality: nodes must be x y pairs, at least 3 nodes");
  if(tr.empty()||tr.size()%3!=0) cfFatal("meshQuality: triangles must be index triples");
  std::vector<Pt> p(nr.size()/2); for(size_t i=0;i<p.size();++i) p[i]={nr[2*i],nr[2*i+1]};
  std::vector<Tri> tris(tr.size()/3);
  for(size_t i=0;i<tris.size();++i){
   for(int k=0;k<3;++k){double v=tr[3*i+k]; if(!std::isfinite(v)||std::floor(v)!=v||v<0||v>=double(p.size())) cfFatal("meshQuality: triangle index out of range"); tris[i].v[k]=static_cast<int>(v);}
   if(tris[i].v[0]==tris[i].v[1]||tris[i].v[1]==tris[i].v[2]||tris[i].v[0]==tris[i].v[2]) cfFatal("meshQuality: triangle has repeated vertex");
   if(area(p,tris[i])<=1e-30) cfFatal("meshQuality: degenerate triangle");
  }
  auto stats=[&](double& mnA,double& mxRR,double& mnArea,double& sumArea){
   mnA=180.0; mxRR=0.0; mnArea=1e300; sumArea=0.0;
   for(const auto& t:tris){mnA=std::min(mnA,minAngleDeg(p,t)); mxRR=std::max(mxRR,radiusRatio(p,t)); double A=area(p,t); mnArea=std::min(mnArea,A); sumArea+=A;}
  };
  double mnA0,mxR0,mnAr0,sumA0; stats(mnA0,mxR0,mnAr0,sumA0);
  std::cout<<"meshQuality: nodes "<<p.size()<<" triangles "<<tris.size()<<" minAngleDeg "<<num(mnA0)<<" maxRadiusRatio "<<num(mxR0)<<" minArea "<<num(mnAr0)<<" totalArea "<<num(sumA0)<<"\n";
  int flips=0, passes=0;
  for(;passes<100;++passes){
   std::map<std::pair<int,int>,std::vector<std::pair<int,int>>> edges;
   for(size_t ti=0;ti<tris.size();++ti){
    for(int k=0;k<3;++k){int a=tris[ti].v[k],b=tris[ti].v[(k+1)%3],c=tris[ti].v[(k+2)%3]; if(a>b) std::swap(a,b); edges[{a,b}].push_back({static_cast<int>(ti),c});}
   }
   bool changed=false;
   for(const auto& e:edges){
    if(e.second.size()!=2) continue;
    int a=e.first.first,b=e.first.second;
    int t1=e.second[0].first,c=e.second[0].second,t2=e.second[1].first,dd=e.second[1].second;
    if(c==dd) continue;
    Tri n1{{c,dd,a}}, n2{{dd,c,b}};
    if(area(p,n1)<=1e-30||area(p,n2)<=1e-30) continue;
    double oldMin=pairMin(p,tris[t1],tris[t2]), newMin=pairMin(p,n1,n2);
    if(newMin>oldMin+1e-10){tris[t1]=n1; tris[t2]=n2; ++flips; changed=true; break;}
   }
   if(!changed) break;
  }
  double mnA1,mxR1,mnAr1,sumA1; stats(mnA1,mxR1,mnAr1,sumA1);
  std::cout<<"meshQuality: repaired passes "<<passes<<" flips "<<flips<<" minAngleDeg "<<num(mnA1)<<" maxRadiusRatio "<<num(mxR1)<<" minArea "<<num(mnAr1)<<" totalArea "<<num(sumA1)<<" areaError "<<num(sumA1-sumA0)<<"\n";
 }catch(const std::exception& e){std::cerr<<"meshQuality fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}