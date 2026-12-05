from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import expit
from scipy.stats import norm, fisher_exact, kruskal
import matplotlib.pyplot as plt
out=Path('data/processed/v0.6.0'); fig=Path('results/figures/v0.6.0'); fig.mkdir(parents=True,exist_ok=True)
d=pd.read_csv(out/'patient_subtype_matrix.tsv',sep='\t'); d=d[d.Subtype.isin(['CIN','EBV','MSI','GS'])].copy()
levels=[s for s in ['CIN','EBV','MSI','GS'] if s in set(d.Subtype)]
y=d.ARID1A.to_numpy(); base=np.column_stack([np.ones(len(d)),d.TP53]); adj=np.column_stack([base,d.Log_background]); full=np.column_stack([adj]+[(d.Subtype==s).astype(float) for s in levels[1:]])
scala=pd.read_csv(out/'tp53_arid1a_model_comparison.tsv',sep='\t'); rows=[]
for i,x in enumerate([base,adj,full],1):
    fun=lambda b: np.logaddexp(0,x@b).sum()-y@(x@b)
    jac=lambda b: x.T@(expit(x@b)-y)
    r=minimize(fun,np.zeros(x.shape[1]),jac=jac,method='BFGS',options={'gtol':1e-8})
    p=expit(x@r.x); h=x.T@((p*(1-p))[:,None]*x)
    try:
        se=np.sqrt(np.linalg.inv(h)[1,1]); ok=np.max(np.abs(jac(r.x)))<1e-5 and np.max(np.abs(r.x))<30 and np.linalg.matrix_rank(h)==len(r.x) and np.isfinite(se)
    except np.linalg.LinAlgError: se=np.nan; ok=False
    s=scala.iloc[i-1]; diff=abs(r.x[1]-s.Beta); sd=abs(se-s.SE)
    rows.append([i,r.x[1],se,2*norm.sf(abs(r.x[1]/se)),diff,sd,'pass' if ok and s.Status=='ok' and max(diff,sd)<1e-5 else 'review'])
pd.DataFrame(rows,columns=['Model','Beta','SE','P_value','Beta_difference','SE_difference','Status']).to_csv(out/'subtype_validation_summary.tsv',sep='\t',index=False)
strata=[]
for s,g in d.groupby('Subtype'):
    t=pd.crosstab(g.TP53,g.ARID1A).reindex(index=[0,1],columns=[0,1],fill_value=0); r=fisher_exact(t); strata.append([s,len(g),*t.to_numpy().ravel(),r.statistic,r.pvalue])
pd.DataFrame(strata,columns=['Subtype','N','Neither','ARID1A_only','TP53_only','Both','OR','P_value']).to_csv(out/'stratified_associations.tsv',sep='\t',index=False)
for name in ['subtype_distribution','subtype_mutation_counts','tp53_arid1a_models']:
    f,a=plt.subplots(figsize=(7,4))
    if name=='subtype_distribution': d.Subtype.value_counts().plot.bar(ax=a); a.set_ylabel('Patients')
    elif name=='subtype_mutation_counts': a.boxplot([d.loc[d.Subtype==s,'Mutation_Count'] for s in levels],tick_labels=levels); a.set_yscale('symlog'); a.set_ylabel('Mutation count')
    else:
        q=scala[scala.Status=='ok']; a.errorbar(q.OR,q.Model,xerr=[q.OR-q.CI_low,q.CI_high-q.OR],fmt='o'); a.axvline(1,ls='--'); a.set_xscale('log'); a.set_ylabel('Model'); a.set_xlabel('Odds ratio (95% Wald CI)')
    a.set_title(name.replace('_',' ')); f.tight_layout()
    for ext in ['png','svg']: f.savefig(fig/f'{name}.{ext}')
    plt.close(f)
print(pd.DataFrame(rows).to_string(index=False))
