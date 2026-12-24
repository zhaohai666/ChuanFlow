// chflow-3d-poly-mesh (5.639 POLYVOL): closed triangulated polyhedron volume/centroid/area point kernel.
#include <cmath>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <utility>
#include <vector>
#include "cf/common/Dictionary.h"
#include "cf/common/Error.h"
using namespace cf;
namespace {
std::string num(double v){ std::ostringstream o; o<<std::setprecision(12)<<v; return o.str(); }
struct V3{ double x,y,z; };
V3 operator-(const V3&a,const V3&b){ return {a.x-b.x,a.y-b.y,a.z-b.z}; }
V3 cross(const V3&a,const V3&b){ return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x}; }
double dot(const V3&a,const V3&b){ return a.x*b.x+a.y*b.y+a.z*b.z; }
double norm(const V3&a){ return std::sqrt(dot(a,a)); }
}
int main(int argc,char** argv){
 if(argc<2){std::cerr<<"usage: chflow-3d-poly-mesh <case.dict>\n";return 2;}
 try{
  const Dictionary cd=Dictionary::parseFile(argv[1]);
  if(!cd.has("polyMesh")) cfFatal("polyMesh: needs a polyMesh{} declaration");
  const Dictionary& d=cd.getDict("polyMesh");
  for(const auto& k:d.keys()) if(k!="vertices"&&k!="triangles") cfFatal("polyMesh: unknown key '"+k+"'");
  if(!d.has("vertices")||!d.has("triangles")) cfFatal("polyMesh: needs vertices and triangles");
  std::vector<double> vv=d.getScalarList("vertices"), tt=d.getScalarList("triangles");
  if(vv.size()<9||vv.size()%3!=0) cfFatal("polyMesh: vertices must be a non-empty multiple of 3");
  if(tt.size()<3||tt.size()%3!=0) cfFatal("polyMesh: triangles must be a non-empty multiple of 3");
  size_t nv=vv.size()/3, nt=tt.size()/3;
  for(double x:vv) if(!std::isfinite(x)) cfFatal("polyMesh: vertices must be finite");
  std::vector<V3> V(nv); for(size_t i=0;i<nv;++i) V[i]={vv[3*i],vv[3*i+1],vv[3*i+2]};
  std::vector<std::vector<int>> T(nt,std::vector<int>(3));
  for(size_t t=0;t<nt;++t) for(int j=0;j<3;++j){
   double idx=tt[3*t+j];
   if(!std::isfinite(idx)||std::floor(idx)!=idx||idx<0||idx>=static_cast<double>(nv)) cfFatal("polyMesh: triangle vertex index out of range");
   T[t][j]=static_cast<int>(idx);
  }
  std::map<std::pair<int,int>,int> dir;
  for(size_t t=0;t<nt;++t){ for(int j=0;j<3;++j){ int a=T[t][j], b=T[t][(j+1)%3]; if(a==b) cfFatal("polyMesh: degenerate triangle edge"); dir[{a,b}]++; } }
  for(const auto& kv:dir){
   int a=kv.first.first,b=kv.first.second;
   auto it=dir.find({b,a});
   if(kv.second!=1||it==dir.end()||it->second!=1) cfFatal("polyMesh: surface must be closed and consistently oriented manifold");
  }
  double vol=0; V3 cenNum{0,0,0}, areaVec{0,0,0};
  for(size_t t=0;t<nt;++t){
   const V3& a=V[T[t][0]]; const V3& b=V[T[t][1]]; const V3& c=V[T[t][2]];
   double det=dot(a,cross(b,c));
   vol+=det/6.0;
   cenNum.x+=(a.x+b.x+c.x)*det; cenNum.y+=(a.y+b.y+c.y)*det; cenNum.z+=(a.z+b.z+c.z)*det;
   double ar=0.5*norm(cross(b-a,c-a)); areaVec.x+=ar;
  }
  if(!(std::fabs(vol)>1e-15)) cfFatal("polyMesh: polyhedron has zero volume");
  if(vol<0) cfFatal("polyMesh: surface orientation must be outward (positive volume)");
  V3 cen={cenNum.x/(24.0*vol),cenNum.y/(24.0*vol),cenNum.z/(24.0*vol)};
  if(!std::isfinite(vol+areaVec.x+cen.x+cen.y+cen.z)) cfFatal("polyMesh: result is not finite");
  std::cout<<"polyMesh: volume "<<num(vol)<<" centroid "<<num(cen.x)<<" "<<num(cen.y)<<" "<<num(cen.z)<<" area "<<num(areaVec.x)<<" triangles "<<nt<<" vertices "<<nv<<" closed 1\n";
 }catch(const std::exception& e){std::cerr<<"polyMesh fatal: "<<e.what()<<"\n";return 1;}
 return 0;
}