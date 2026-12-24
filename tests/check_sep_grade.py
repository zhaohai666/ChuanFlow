#!/usr/bin/env python3
import math,os,re,subprocess,sys,tempfile
E,B=sys.argv[1],sys.argv[2];P=F=0;R=0
def ok(c,m):
 global P,F
 if c:P+=1
 else:F+=1;print("FAIL:",m)
def run(t):
 f=tempfile.NamedTemporaryFile("w",suffix=".dict",delete=False);f.write(t);f.close()
 try:
  p=subprocess.run([E,f.name],capture_output=True,text=True);return p.returncode,p.stdout,p.stderr
 finally:os.unlink(f.name)
def pa(o):
 d={}
 t=o.split()
 for i in range(1,len(t)-1):
  try:d[t[i]]=float(t[i+1])
  except:pass
 return d
def grade(d,d50,s):
 x=s*math.log(d/d50)
 return 1/(1+math.exp(-x)) if x>=0 else math.exp(x)/(1+math.exp(x))
def ref(d50,s,dias,w,load):
 ov=sum(wi*grade(di,d50,s) for di,wi in zip(dias,w));ca=1-ov
 return dict(overall=ov,carryover=ca,outletLoading=load*ca,d50Grade=grade(d50,d50,s),closure=ov+ca-1,meanDiameter=sum(wi*di for di,wi in zip(dias,w)))
def mk(d50=10,s=2,dias=(5,10,20),w=(.5,.3,.2),load=100):
 return f"sepGrade\n{{\n    cutDiameter {d50};\n    sharpness {s};\n    diameters ( "+" ".join(f"{x:g}" for x in dias)+" );\n    massFractions ( "+" ".join(f"{x:g}" for x in w)+" );\n    inletLoading "+f"{load:g}"+";\n}\n"
base=open(B).read();rc,so,se=run(base);ok(rc==0,"base rc "+se);v=pa(so)
for k in ["cutDiameter","sharpness","overall","carryover","inletLoading","outletLoading","d50Grade","closure","meanDiameter","count"]:
 ok(math.isclose(v[k],{"cutDiameter":10,"sharpness":2,"overall":.41,"carryover":.59,"inletLoading":100,"outletLoading":59,"d50Grade":.5,"closure":0,"meanDiameter":9.5,"count":3}[k],rel_tol=1e-10,abs_tol=1e-12),"base "+k)
r=ref(10,2,[5,10,20],[.5,.3,.2],100)
for k in ["overall","carryover","outletLoading","d50Grade","meanDiameter"]:
 ok(math.isclose(v[k],r[k],rel_tol=1e-11,abs_tol=1e-12),"base ref "+k)
ok(math.isclose(v["overall"],0.41,rel_tol=1e-11),"overall anchor")
ok(math.isclose(v["outletLoading"],59,rel_tol=1e-11),"outlet anchor")
ok(math.isclose(v["carryover"],0.59,rel_tol=1e-11),"carry anchor")
ok(math.isclose(v["d50Grade"],0.5,rel_tol=1e-12),"d50 grade anchor")
ok(0<v["overall"]<1 and 0<v["carryover"]<1,"base bounds")
ok(math.isclose(v["overall"]+v["carryover"],1,rel_tol=1e-12),"closure identity")
ok(math.isclose(v["outletLoading"],v["inletLoading"]*v["carryover"],rel_tol=1e-12),"loading identity")
# sharpness 4
rc,so,_=run(mk(s=4));v4=pa(so);r4=ref(10,4,[5,10,20],[.5,.3,.2],100)
ok(rc==0 and all(math.isclose(v4[k],r4[k],rel_tol=1e-11,abs_tol=1e-12) for k in ["overall","carryover","outletLoading","meanDiameter"]),"s=4 ref")
ok(v4["overall"]<v["overall"] and v4["carryover"]>v["carryover"],"s=4 lowers overall on below-d50 weighted PSD")
ok(math.isclose(v4["overall"],0.367647058824,rel_tol=1e-9),"s=4 anchor")
ok(math.isclose(v4["outletLoading"],63.2352941176,rel_tol=1e-9),"s=4 outlet anchor")
ok(math.isclose(v4["d50Grade"],.5,rel_tol=1e-12),"s=4 d50")
# sharpness 1
rc,so,_=run(mk(s=1));v1=pa(so);r1=ref(10,1,[5,10,20],[.5,.3,.2],100)
ok(rc==0 and all(math.isclose(v1[k],r1[k],rel_tol=1e-11,abs_tol=1e-12) for k in ["overall","carryover","outletLoading"]),"s=1 ref")
ok(v1["overall"]>v["overall"] and math.isclose(v1["overall"],.45,rel_tol=1e-10),"s=1 anchor/broader")
# very sharp step
rc,so,_=run(mk(s=100));vs=pa(so)
ok(rc==0 and math.isclose(vs["overall"],.35,rel_tol=1e-9),"sharp step half at d50 plus above")
ok(vs["overall"]<v4["overall"] and vs["outletLoading"]>v4["outletLoading"],"step sharpening lowers skewed-PSD overall")
ok(math.isclose(vs["carryover"],.65,rel_tol=1e-9) and math.isclose(vs["outletLoading"],65,rel_tol=1e-9),"sharp step carry anchor")
# very broad
rc,so,_=run(mk(s=.1));vb=pa(so);rb=ref(10,.1,[5,10,20],[.5,.3,.2],100)
ok(rc==0 and all(math.isclose(vb[k],rb[k],rel_tol=1e-11,abs_tol=1e-12) for k in ["overall","carryover"]),"s=.1 ref")
ok(vb["overall"]>v1["overall"] and vb["overall"]<.51,"broad curve flattens efficiency")
# cut 20
rc,so,_=run(mk(d50=20));v20=pa(so);r20=ref(20,2,[5,10,20],[.5,.3,.2],100)
ok(rc==0 and all(math.isclose(v20[k],r20[k],rel_tol=1e-11,abs_tol=1e-12) for k in ["overall","carryover","outletLoading"]),"d50=20 ref")
ok(v20["overall"]<v["overall"] and v20["d50Grade"]==.5,"larger cut lowers overall")
# cut 5
rc,so,_=run(mk(d50=5));v5=pa(so);r5=ref(5,2,[5,10,20],[.5,.3,.2],100)
ok(rc==0 and all(math.isclose(v5[k],r5[k],rel_tol=1e-11,abs_tol=1e-12) for k in ["overall","carryover"]),"d50=5 ref")
ok(v5["overall"]>v["overall"] and math.isclose(v5["overall"],.678235294118,rel_tol=1e-8),"d50=5 anchor")
# monodisperse at cut
rc,so,_=run(mk(dias=(10,),w=(1,)));vm=pa(so)
ok(rc==0 and all(math.isclose(vm[k],x,rel_tol=1e-11) for k,x in [("overall",.5),("carryover",.5),("outletLoading",50),("meanDiameter",10),("count",1)]),"monodisperse at cut")
# load scaling
rc,so,_=run(mk(load=250));vl=pa(so)
ok(rc==0 and math.isclose(vl["overall"],v["overall"],rel_tol=1e-12) and math.isclose(vl["outletLoading"],2.5*v["outletLoading"],rel_tol=1e-11),"load scales outlet only")
ok(math.isclose(vl["carryover"],v["carryover"],rel_tol=1e-12),"load invariant carry")
# zero load
rc,so,_=run(mk(load=0));vz=pa(so)
ok(rc==0 and vz["outletLoading"]==0 and math.isclose(vz["overall"],v["overall"],rel_tol=1e-12),"zero inlet load")
# all below d50
rc,so,_=run(mk(dias=(1,2),w=(.4,.6)));vab=pa(so);rab=ref(10,2,[1,2],[.4,.6],100)
ok(rc==0 and all(math.isclose(vab[k],rab[k],rel_tol=1e-11,abs_tol=1e-12) for k in ["overall","carryover","meanDiameter"]),"all below ref")
ok(vab["overall"]<.1 and vab["carryover"]>.9,"all below low efficiency")
# all above d50
rc,so,_=run(mk(dias=(30,40),w=(.4,.6)));vaa=pa(so);raa=ref(10,2,[30,40],[.4,.6],100)
ok(rc==0 and all(math.isclose(vaa[k],raa[k],rel_tol=1e-11,abs_tol=1e-12) for k in ["overall","carryover"]),"all above ref")
ok(vaa["overall"]>.85 and vaa["carryover"]<.15,"all above high efficiency")
# monotonic sharpness on monodisperse below/above
rc,so1,_=run(mk(s=1,dias=(5,),w=(1,)));rc,so4,_=run(mk(s=4,dias=(5,),w=(1,)))
rc,so1a,_=run(mk(s=1,dias=(20,),w=(1,)));rc,so4a,_=run(mk(s=4,dias=(20,),w=(1,)))
ok(pa(so4)["overall"]<pa(so1)["overall"] and pa(so4a)["overall"]>pa(so1a)["overall"],"sharpness monotonic by side of cut")
# extreme sizes stable
rc,so,_=run(mk(dias=(1e-9,1e9),w=(.5,.5)));ve=pa(so);reme=ref(10,2,[1e-9,1e9],[.5,.5],100)
ok(rc==0 and math.isfinite(ve["overall"]) and math.isclose(ve["overall"],reme["overall"],rel_tol=1e-9),"extreme diameters stable")
ok(0<ve["overall"]<.51 and 0<ve["carryover"]<.51,"extreme bounds")
# independent alternative set
rc,so,_=run(mk(d50=7,s=3,dias=(1,4,9,20),w=(.1,.2,.3,.4),load=40));va=pa(so);ra=ref(7,3,[1,4,9,20],[.1,.2,.3,.4],40)
ok(rc==0 and all(math.isclose(va[k],ra[k],rel_tol=1e-10,abs_tol=1e-12) for k in ["overall","carryover","outletLoading","meanDiameter"]),"alt ref")
ok(math.isclose(va["overall"]+va["carryover"],1,rel_tol=1e-12),"alt closure")
ok(math.isclose(va["meanDiameter"],sum(x*y for x,y in zip([1,4,9,20],[.1,.2,.3,.4])),rel_tol=1e-11),"alt mean")
bad=[("nob","foo { cutDiameter 1; }"),("unknown key",base.replace("sharpness 2;","sharpness 2; bogus 1;")),
 ("missing cut",re.sub(r"cutDiameter\s+[^;]+;","",base)),("missing sharp",re.sub(r"sharpness\s+[^;]+;","",base)),
 ("missing dias",re.sub(r"diameters\s*\([^)]*\);","",base)),("missing masses",re.sub(r"massFractions\s*\([^)]*\);","",base)),
 ("missing load",re.sub(r"inletLoading\s+[^;]+;","",base)),("cut zero",base.replace("cutDiameter 10;","cutDiameter 0;")),
 ("cut neg",base.replace("cutDiameter 10;","cutDiameter -1;")),("sharp zero",base.replace("sharpness 2;","sharpness 0;")),
 ("sharp neg",base.replace("sharpness 2;","sharpness -1;")),("nan cut",base.replace("cutDiameter 10;","cutDiameter nan;")),
 ("dias empty",base.replace("diameters ( 5 10 20 );","diameters ( );")),
 ("length mismatch",base.replace("massFractions ( 0.5 0.3 0.2 );","massFractions ( 0.5 0.5 );")),
 ("dia zero",base.replace("diameters ( 5 10 20 );","diameters ( 0 10 20 );")),
 ("dia neg",base.replace("diameters ( 5 10 20 );","diameters ( -5 10 20 );")),
 ("mass neg",base.replace("massFractions ( 0.5 0.3 0.2 );","massFractions ( 0.8 -0.2 0.4 );")),
 ("mass sum low",base.replace("massFractions ( 0.5 0.3 0.2 );","massFractions ( 0.5 0.3 0.1 );")),
 ("mass sum high",base.replace("massFractions ( 0.5 0.3 0.2 );","massFractions ( 0.6 0.3 0.2 );")),
 ("load neg",base.replace("inletLoading 100;","inletLoading -1;")),
 ("load nan",base.replace("inletLoading 100;","inletLoading nan;")),
 ("mass nan",base.replace("massFractions ( 0.5 0.3 0.2 );","massFractions ( nan 0.3 0.2 );")),
 ("dia nan",base.replace("diameters ( 5 10 20 );","diameters ( nan 10 20 );"))]
for n,txt in bad:
 rc,so,se=run(txt);ok(rc!=0 and se.strip(),"refuse "+n);R+=1
print(f"SEPGRADE checks={P} failures={F} refusals={R}");sys.exit(1 if F else 0)