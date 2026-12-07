import gzip,re,csv,math,statistics as S,collections
base='/private/tmp/claude-501/s/314053933401/scratchpad/'
t=gzip.open(base+'gse205202_family.soft.gz','rt',errors='ignore').read()
gpl=gzip.open(base+'gpl22499.soft.gz','rt',errors='ignore').read()
gi=gpl.find('!platform_table_begin'); ge=gpl.find('!platform_table_end')
probe2entrez={}
for line in gpl[gi:ge].splitlines()[1:]:
    p=line.split('\t')
    if len(p)>=2: probe2entrez[p[0]]=p[1]
ent2sym={}
for r in csv.DictReader(open(base+'entrez2symbol_rat.csv')):
    ent2sym[r['ENTREZID']]=r['SYMBOL']
blocks=re.split(r'^\^SAMPLE = ',t,flags=re.M)[1:]
data={}; meta={}
for b in blocks:
    L=b.splitlines(); sid=L[0].strip()
    ttl=[l.split('= ',1)[1] for l in L if l.startswith('!Sample_title')][0]
    if not ttl.startswith('Rat'): continue
    tr=[l.split('= ',1)[1] for l in L if 'treatment:' in l][0]
    hr=int([l.split(': ')[-1] for l in L if 'hours after' in l][0])
    trt='APAP' if 'acetam' in tr else ('Vehicle' if 'Vehicle' in tr else 'Untreated')
    i=b.find('!sample_table_begin'); j=b.find('!sample_table_end')
    vals={}
    for line in b[i:j].splitlines()[2:]:
        p=line.split('\t')
        if len(p)==2: vals[p[0]]=float(p[1])
    data[sid]=vals; meta[sid]=(trt,hr)
def de(hour):
    a=[s for s in meta if meta[s]==('APAP',hour)]; v=[s for s in meta if meta[s]==('Vehicle',hour)]
    res={}
    for pr in data[a[0]]:
        xa=[data[s][pr] for s in a]; xv=[data[s][pr] for s in v]
        lfc=S.mean(xa)-S.mean(xv)
        va=S.variance(xa)/len(xa)+S.variance(xv)/len(xv)
        tstat=lfc/math.sqrt(va) if va>0 else 0
        res[pr]=(lfc,tstat)
    return res,len(a),len(v)
out={}
for hour in [9,24]:
    res,na,nv=de(hour); print('hour',hour,'n APAP',na,'n Veh',nv)
    rows=[]
    for pr,(lfc,tt) in res.items():
        e=probe2entrez.get(pr); sym=ent2sym.get(e) if e else None
        if sym: rows.append((sym,lfc,tt))
    gene={}
    for sym,lfc,tt in rows:
        if sym not in gene or abs(tt)>abs(gene[sym][1]): gene[sym]=(lfc,tt)
    out[hour]=gene
    with open(base+f'gse205202_rat_apap_{hour}h.csv','w',newline='') as f:
        w=csv.writer(f); w.writerow(['symbol','log2FC_APAP_vs_Veh','t']); 
        for s,(l,tt) in sorted(gene.items(), key=lambda x: -abs(x[1][1])): w.writerow([s,round(l,4),round(tt,3)])
    print(' genes mapped:',len(gene))
    for g in ['Hmgcs1','Fdft1','Idi1','Sqle','Dhcr7','Fdps','Mvd','Insig1','Ldlr','Hmox1','Srxn1','Mt2A','Cdkn1a','Ddx21','Nop56','Gnl3','Npm1','Fbl']:
        if g in gene: print('  ',g, round(gene[g][0],2), 't=',round(gene[g][1],2))
# compare with our 10h adjusted DE
ours={}
for r in csv.DictReader(open(base+'de/DESeq2_adjKidney_named_10h.csv')):
    if r['gene_name'] and r['padj'] not in ('','NA'): ours[r['gene_name']]=float(r['log2FoldChange'])
for hour in [9,24]:
    common=[g for g in out[hour] if g in ours]
    x=[ours[g] for g in common]; y=[out[hour][g][0] for g in common]
    mx,my=S.mean(x),S.mean(y)
    r=sum((a-mx)*(b-my) for a,b in zip(x,y))/math.sqrt(sum((a-mx)**2 for a in x)*sum((b-my)**2 for b in y))
    same=sum(1 for a,b in zip(x,y) if (a>0)==(b>0))
    print(f'{hour}h APAP vs ours 10h: common {len(common)} r={r:.3f} sign agree {same/len(common):.3f}')
