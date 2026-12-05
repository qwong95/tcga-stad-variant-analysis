"""Offline curated annotation and conditional pathway ORA; optional GDC lookup."""
import argparse, csv, json, hashlib, urllib.request
from pathlib import Path
import pandas as pd
from scipy.stats import hypergeom

def bh(p):
    import numpy as np
    p=np.asarray(p); order=np.argsort(p); q=np.empty(len(p)); q[order]=np.minimum(1,np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1]); return q

def main():
    a=argparse.ArgumentParser(); a.add_argument('--input',default='data/processed/v0.4.0'); a.add_argument('--output',default='data/processed/v0.5.1'); a.add_argument('--reference',default='data/reference'); a.add_argument('--gdc',action='store_true'); args=a.parse_args()
    src,out,ref=map(Path,(args.input,args.output,args.reference)); out.mkdir(parents=True,exist_ok=True)
    def save(df,name): df.to_csv(out/name,sep='\t',index=False)
    cells=pd.read_csv(src/'oncoplot_data.tsv',sep='\t',usecols=['Patient_ID','Hugo_Symbol']).drop_duplicates(); patients=pd.read_csv(src/'focused_patient_counts.tsv',sep='\t').Patient_ID.tolist(); counts=cells.groupby('Hugo_Symbol').Patient_ID.nunique(); universe=set(counts.index)
    qc=pd.read_csv(src/'file_level_qc.tsv',sep='\t'); empty=qc.loc[qc.Rows==0,['Source','Tumor_aliquot']].copy(); empty['Patient_ID']=''; empty['Status']='unresolved'
    if args.gdc or (out/'empty_file_resolution.tsv').exists():
        for i,r in empty.iterrows():
            payload={'filters':{'op':'=','content':{'field':'samples.portions.analytes.aliquots.aliquot_id','value':r.Tumor_aliquot}},'fields':'submitter_id,project.project_id,samples.sample_type,samples.portions.analytes.aliquots.aliquot_id','size':100}
            try:
                req=urllib.request.Request('https://api.gdc.cancer.gov/cases',data=json.dumps(payload).encode(),headers={'Content-Type':'application/json'}); cache=out/f'gdc_{r.Tumor_aliquot}.json'; raw=cache.read_bytes() if cache.exists() else urllib.request.urlopen(req,timeout=60).read(); (out/f'gdc_{r.Tumor_aliquot}.json').write_bytes(raw); hits=json.loads(raw)['data']['hits']; matches=[]
                for h in hits:
                    for s in h.get('samples',[]):
                        if any(z.get('aliquot_id')==r.Tumor_aliquot for p in s.get('portions',[]) for an in p.get('analytes',[]) for z in an.get('aliquots',[])):
                            matches.append((h['submitter_id'],h.get('project',{}).get('project_id'),s.get('sample_type')))
                if len(set(matches))==1:
                    p,project,sample=matches[0]; empty.loc[i,'Patient_ID']=p; empty.loc[i,'Status']=f'{project}|{sample}|'+('observed' if p in patients else 'not_observed')
                else: empty.loc[i,'Status']='ambiguous_or_missing'
            except Exception as e: empty.loc[i,'Status']='lookup_failed: '+str(e)
    save(empty,'empty_file_resolution.tsv')
    resolved=set(empty.loc[empty.Status=='TCGA-STAD|Primary Tumor|not_observed','Patient_ID'])
    cohort=pd.DataFrame({'Patient_ID':sorted(set(patients)|resolved)})
    cohort['Status']=cohort.Patient_ID.map(lambda p:'mutation_observed' if p in patients else 'empty_masked_maf')
    save(cohort,'cohort_accounting.tsv')
    cancer=ref/'cancer_genes'/'cancer_genes.tsv'; gmt=ref/'reactome'/'reactome.gmt'; manifest=[]
    for f in (cancer,gmt):
        if f.exists(): manifest.append({'File':str(f),'SHA256':hashlib.sha256(f.read_bytes()).hexdigest()})
    save(pd.DataFrame(manifest,columns=['File','SHA256']),'reference_data_manifest.tsv')
    if not cancer.exists() or not gmt.exists(): print('Reference files missing; metadata output saved. See README.'); return
    cg=pd.read_csv(cancer,sep='\t',dtype=str); assert 'Gene' in cg and not cg.Gene.duplicated().any(); cg['Patients_mutated']=cg.Gene.map(counts).fillna(0).astype(int); cg['Percent']=100*cg.Patients_mutated/len(patients); save(cg,'cancer_gene_recurrence.tsv')
    # Conditional descriptive ORA: curated cancer genes among observed mutated genes.
    selected=set(cg.Gene)&universe; rows=[]; profiles=[]; by_gene=cells.groupby('Hugo_Symbol').Patient_ID.agg(set).to_dict()
    for line in gmt.read_text(encoding='utf-8').splitlines():
        fields=line.split('\t'); name,desc=fields[:2]; genes=set(fields[2:])&universe
        if not 10<=len(genes)<=500: continue
        overlap=genes&selected; expected=len(genes)*len(selected)/len(universe)
        rows.append(dict(Pathway=name,Description=desc,Size=len(genes),Overlap=len(overlap),Expected=expected,Fold=len(overlap)/expected if expected else 0,P_value=hypergeom.sf(len(overlap)-1,len(universe),len(genes),len(selected)),Genes=';'.join(sorted(overlap))))
        affected=set().union(*(by_gene[g] for g in genes)); profiles.append((name,affected))
    df=pd.DataFrame(rows); assert len(df) and not df.Pathway.duplicated().any() and selected; df['FDR']=bh(df.P_value); save(df.sort_values('FDR'),'pathway_enrichment.tsv'); save(pd.DataFrame({'Pathway':[n for n,s in profiles],'Patients_mutated':[len(s) for n,s in profiles],'Percent':[100*len(s)/len(patients) for n,s in profiles]}),'pathway_summary.tsv'); save(pd.DataFrame([(n,p,int(p in s)) for n,s in profiles for p in patients],columns=['Pathway','Patient_ID','Mutated']),'pathway_patient_matrix.tsv')
if __name__=='__main__': main()
