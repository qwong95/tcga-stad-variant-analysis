"""Independent SciPy maximum-likelihood refit with analytic gradient and Hessian."""
import argparse
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import norm
from reference_analysis import bh

def main():
    p=argparse.ArgumentParser(); p.add_argument('--input',default='data/processed/v0.4.0'); p.add_argument('--output',default='data/processed/v0.5.1'); a=p.parse_args(); src,out=Path(a.input),Path(a.output)
    counts=pd.read_csv(src/'focused_patient_counts.tsv',sep='\t').sort_values('Patient_ID'); patients=counts.Patient_ID.tolist(); totals=counts.Mutation_Count.to_numpy(); idx={p:i for i,p in enumerate(patients)}
    cols=['Patient_ID','Hugo_Symbol','Chromosome','Start_Position','End_Position','Reference_Allele','Tumor_Seq_Allele2']; d=pd.read_csv(src/'protein_altering_mutations.tsv',sep='\t',usecols=cols).drop_duplicates(); events={}
    for r in d[cols].itertuples(index=False,name=None): events.setdefault(r[1],{}).setdefault(idx[r[0]],set()).add(r[2:])
    for name in ['adjusted_gene_analysis','adjusted_cooccurrence']:
        old=pd.read_csv(out/(name+'.tsv'),sep='\t'); rows=[]
        for r in old.itertuples(index=False):
            pair=name.endswith('cooccurrence'); g=r.Gene_B if pair else r.Gene; e=events[g]; h=events[r.Gene_A] if pair else {}; y=np.zeros(len(patients)); y[list(e)]=1; bg=totals.copy()
            for i in e.keys()|h.keys(): bg[i]-=len(e.get(i,set())|h.get(i,set()))
            assert min(bg)>=0
            x=np.column_stack([np.ones(len(y)),np.log1p(bg)] + ([np.array([int(i in h) for i in range(len(y))])] if pair else []))
            def fun(b): z=x@b; return np.sum(np.logaddexp(0,z)-y*z)
            def grad(b): return x.T@(expit(x@b)-y)
            def hes(b): q=expit(x@b); return x.T@((q*(1-q))[:,None]*x)
            fit=minimize(fun,np.zeros(x.shape[1]),jac=grad,hess=hes,method='trust-exact',options={'gtol':1e-8}); b=fit.x; status='ok'; se=np.nan
            try: se=np.sqrt(np.linalg.inv(hes(b))[-1,-1])
            except np.linalg.LinAlgError: status='singular'
            if max(abs(b))>30 or not np.isfinite(se) or se<=0 or np.max(abs(grad(b)))>1e-5: status='unstable'
            pv=2*norm.sf(abs(b[-1]/se)) if status=='ok' else 1.
            rows.append(dict(Refit_beta=b[-1],Refit_SE=se,Refit_P=pv,Refit_status=status))
        v=pd.concat([old,pd.DataFrame(rows)],axis=1); v['Refit_FDR']=bh(v.Refit_P); v['Scala_FDR_recomputed']=bh(v.P_value.fillna(1)); v['Beta_abs_diff']=abs(v.Beta-v.Refit_beta); v['SE_abs_diff']=abs(v.SE-v.Refit_SE); v.to_csv(out/(name+'_validation.tsv'),sep='\t',index=False)
        good=v[(v.Status=='ok')&(v.Refit_status=='ok')]; print(name,len(v),len(good),good.Beta_abs_diff.max(),good.SE_abs_diff.max(),sum(v.Refit_FDR<.05),abs(v.FDR-v.Scala_FDR_recomputed).max())
if __name__=='__main__': main()
