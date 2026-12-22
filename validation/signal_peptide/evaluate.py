#!/usr/bin/env python3
"""Score SignalP 5, TargetP 2 and DeepSig on proteins with experimental evidence.
usage: evaluate.py set.tsv results_dir
Groups: all; unseen = accession in neither training set; strict = unseen and no training
protein >=30 % identity over >=50 % of the first 200 aa (MMseqs2 e<1e-3)."""
import sys,re,math,csv,random
st,R=sys.argv[1:3]; random.seed(1)
S={r["id"]:r for r in csv.DictReader(open(st),delimiter="\t")}
hom={f[0] for f in (l.rstrip().split("\t") for l in open(f"{R}/hits.m8")) if float(f[2])>=30 and float(f[3])>=.5}
def cs(x):
    m=re.search(r"CS pos: (\d+)",x); return int(m[1]) if m else None
def tab(p): return {f[0]:f for f in (l.rstrip("\n").split("\t") for l in open(p) if l[0]!="#")}
sp,tp,tg=tab(f"{R}/sp5_summary.signalp5"),tab(f"{R}/tp_ours_summary.targetp2"),tab(f"{R}/tp_github_summary.targetp2")
MAP={"OTHER":"noTP","MT":"mTP","CH":"cTP","TH":"luTP"}
tn={k:[v[0],MAP.get(v[1],v[1])]+v[2:-1]+[v[-1].replace("pos TH:","pos luTP:").replace("pos CH:","pos cTP:")] for k,v in tg.items()}
print("TargetP ours vs GitHub: identical as written",sum(tp[k]==tg.get(k) for k in tp),"; after renaming the classes",sum(tp[k]==tn.get(k) for k in tp),"of",len(tp))
for k in [k for k in tp if tp[k]!=tn.get(k)][:3]: print("  differs:",tp[k],tn.get(k))
ds={}
for l in open(f"{R}/ds_set.gff3"):
    f=l.split("\t")
    if len(f)>5:
        ds.setdefault(f[0],None)
        if f[2].lower().startswith("signal"): ds[f[0]]=int(f[4])
print("answered: set",len(S),"SignalP",len(sp),"TargetP",len(tp),"DeepSig",len(ds))
P={"SignalP 5":{i:(sp[i][1].startswith("SP"),cs(sp[i][-1])) for i in sp},
   "TargetP 2":{i:(tp[i][1]=="SP",cs(tp[i][-1])) for i in tp},
   "TargetP 2 p>=0.8":{i:(tp[i][1]=="SP" and float(tp[i][3])>=.8,cs(tp[i][-1])) for i in tp},
   "DeepSig":{i:(ds[i] is not None,ds[i]) for i in ds}}
vote=lambda n:{i:(sum(P[t][i][0] for t in("SignalP 5","TargetP 2","DeepSig"))>=n,P["TargetP 2"][i][1]) for i in S if i in sp and i in tp and i in ds}
P["TargetP and DeepSig"]={i:(P["TargetP 2"][i][0] and P["DeepSig"][i][0],P["TargetP 2"][i][1]) for i in S if i in tp and i in ds}
P["TargetP or DeepSig"]={i:(P["TargetP 2"][i][0] or P["DeepSig"][i][0],P["TargetP 2"][i][1] or P["DeepSig"][i][1]) for i in S if i in tp and i in ds}
P["2 of 3"]=vote(2); P["3 of 3"]=vote(3)
def met(p,ids):
    a=b=c=d=e=n=0
    for i in ids:
        y=S[i]["class"]=="SP"; q=p[i][0]
        a+=y and q; b+=(not y) and q; c+=y and not q; d+=(not y) and not q
        if y and q: n+=1; e+=p[i][1]==int(S[i]["cs"])
    den=math.sqrt((a+b)*(a+c)*(d+b)*(d+c)); return a,b,c,d,(a*d-b*c)/den if den else float("nan"),e/n if n else float("nan")
for g in("plant","other"):
    G=[i for i in S if S[i]["group"]==g and all(i in p for p in P.values())]
    un=[i for i in G if S[i]["in_targetp"]=="0" and S[i]["in_signalp5"]=="0"]
    for lab,ids in(("all",G),("unseen",un),("strict",[i for i in un if i not in hom])):
        pos=[i for i in ids if S[i]["class"]=="SP"]; neg=[i for i in ids if S[i]["class"]!="SP"]
        print(f"\n== {g} / {lab}: {len(pos)} SP, {len(neg)} non-SP (transit {sum(S[i]['class']=='TR' for i in ids)})\nmethod\tfound%\tfalse+%\tFP\tMCC\t95%CI\tcleavage exact%")
        if not pos or not neg: continue
        bs=[(random.choices(pos,k=len(pos))+random.choices(neg,k=len(neg))) for _ in range(300)]
        for m,p in P.items():
            a,b,c,d,mcc,e=met(p,ids); v=sorted(x for x in(met(p,z)[4] for z in bs) if x==x)
            print(f"{m}\t{100*a/(a+c):.1f}\t{100*b/(b+d):.2f}\t{b}\t{mcc:.3f}\t{v[int(.025*len(v))]:.3f}-{v[int(.975*len(v))-1]:.3f}\t{100*e:.1f}")
