import csv,re,collections as C
csv.field_size_limit(10**9)
tp=set(open("tp_ids.txt").read().split()); tr={l[1:].split("|")[0].strip() for l in open("train_set.fasta") if l[0]==">"}
rows={}
for f,c in (("p_sp","SP"),("e_sp","SP"),("p_tr","TR"),("p_neg","NEG"),("e_neg","NEG")):
    for x in csv.DictReader(open(f+".tsv"),delimiter="\t"):
        a=x["Entry"]
        if a in rows: continue
        s=x["Sequence"]; cs=""
        if c=="SP":
            m=re.match(r'SIGNAL (\d+)\.\.(\d+);.*?(?=SIGNAL|$)',x["Signal peptide"])
            if not m or "ECO:0000269" not in x["Signal peptide"] or m[1]!="1": continue
            cs=m[2]
        if c=="TR":
            t=x["Transit peptide"]
            if "ECO:0000269" not in t or x["Signal peptide"]: continue
        if c=="NEG" and re.search(r"Secreted|Endoplasmic|Golgi|Vacuole|extracellular|apoplast|cell wall|Lysosome",x["Subcellular location [CC]"],re.I): continue
        if len(s)<30 or s[0]!="M" or set(s)-set("ACDEFGHIKLMNPQRSTVWY"): continue
        rows[a]=(a,c,cs,"plant" if "33090 (" in x["Taxonomic lineage (Ids)"] or " 33090" in x["Taxonomic lineage (Ids)"] else "other",x["Date of creation"],int(a in tp),int(a in tr),"TM" if x["Transmembrane"] else "",s)
with open("set.tsv","w") as o, open("set.fa","w") as fa:
    o.write("id\tclass\tcs\tgroup\tcreated\tin_targetp\tin_signalp5\ttm\n")
    for r in rows.values(): o.write("\t".join(map(str,r[:-1]))+"\n"); fa.write(f">{r[0]}\n{r[-1]}\n")
n=C.Counter((r[3],r[1],"seen" if r[5] or r[6] else "unseen","new" if r[4]>="2018-05" else "old") for r in rows.values())
for k,v in sorted(n.items()): print(*k,v)
print(len(rows))
with open("train.fa","w") as o:
    L=open("train_set.fasta").read().split(">")[1:]
    for e in L:
        h,s,_=e.split("\n")[:3]
        if "EUKARYA" in h: o.write(f">{h.split('|')[0]}\n{s}\n")
