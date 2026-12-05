import pandas as pd
import re, hashlib, argparse
from pathlib import Path
from download_subtypes import FILES, ROOT
LABELS={'POLE':'POLE','EBV':'EBV','MSI':'MSI','GS':'GS','CIN':'CIN','EPSTEIN-BARR VIRUS':'EBV','MICROSATELLITE INSTABILITY':'MSI','GENOMICALLY STABLE':'GS','CHROMOSOMAL INSTABILITY':'CIN'}
def label(s):
    s=str(s).strip().upper()
    s=re.sub(r'^STAD[_ -]','',s)
    return LABELS.get(s,'UNKNOWN')
def main():
    ap=argparse.ArgumentParser(); ap.add_argument('--inspect',action='store_true'); ap.add_argument('--column',action='append',default=[],help='filename=column; explicitly select molecular classification'); a=ap.parse_args()
    overrides=dict(x.split('=',1) for x in a.column); rows=[]; manifest=[]
    for name,study,kind,sha in FILES:
        p=ROOT/name; b=p.read_bytes()
        if hashlib.sha256(b).hexdigest()!=sha: raise ValueError(f'{p}: checksum mismatch')
        if b.startswith(b'version https://git-lfs'): raise ValueError(f'{p}: Git LFS pointer; run download_subtypes.py')
        d=pd.read_csv(p,sep='\t',comment='#',dtype=str,keep_default_na=False)
        print(name, len(d), list(d.columns))
        for c in d.columns:
            if 'SUBTYPE' in c.upper() or 'MOLECULAR' in c.upper(): print(c,d[c].value_counts().to_dict())
        if a.inspect: continue
        c=overrides.get(name, {'stad_tcga_pub_sample.tsv':'MOLECULAR_SUBTYPE','stad_pancan_patient.tsv':'SUBTYPE'}.get(name))
        if d.PATIENT_ID.duplicated().any(): raise ValueError(f'{name}: duplicate patient IDs')
        if not c:
            manifest.append((name,study,'',hashlib.sha256(b).hexdigest()))
            continue
        if c not in d: raise ValueError(f'Missing selected column {c}')
        for _,r in d.iterrows():
            pid=r['PATIENT_ID'].strip().upper()
            if not re.fullmatch(r'TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}',pid): raise ValueError(pid)
            rows.append((pid,name,c,r[c],label(r[c])))
        manifest.append((name,study,c,hashlib.sha256(b).hexdigest()))
    if a.inspect: return
    if not rows: raise ValueError('Select verified molecular subtype columns with --column filename=column')
    evidence=pd.DataFrame(rows,columns=['Patient_ID','Source','Column','Raw_label','Subtype']); evidence.to_csv(ROOT/'subtype_evidence.tsv',sep='\t',index=False)
    out=[]
    for p,g in evidence.groupby('Patient_ID'):
        known=set(g.Subtype)-{'UNKNOWN'}; status='CONFLICT' if len(known)>1 else next(iter(known),'UNKNOWN')
        primary=g.loc[g.Source=='stad_pancan_patient.tsv','Subtype']
        chosen=primary.iloc[0] if len(primary) else 'UNKNOWN'
        out.append((p,chosen))
    audit=evidence.pivot(index='Patient_ID',columns='Source',values='Subtype').fillna('UNKNOWN')
    old=audit['stad_tcga_pub_sample.tsv']; new=audit['stad_pancan_patient.tsv']
    audit['Conflict']=(old!='UNKNOWN') & (new!='UNKNOWN') & (old!=new)
    audit['Fallback_Subtype']=new.where(new!='UNKNOWN',old)
    audit.to_csv(ROOT/'subtype_reconciliation.tsv',sep='\t')
    pd.DataFrame(out,columns=['Patient_ID','Subtype']).to_csv(ROOT/'subtype_metadata.tsv',sep='\t',index=False)
    pd.DataFrame(manifest,columns=['File','Study','Column','SHA256']).to_csv(ROOT/'subtype_metadata_manifest.tsv',sep='\t',index=False)
if __name__=='__main__': main()
