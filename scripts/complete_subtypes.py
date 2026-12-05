"""Complete exploratory subtype analysis using the existing validated inputs."""
from pathlib import Path
import itertools
import numpy as np
import pandas as pd
from scipy import stats
from scipy.optimize import minimize, linprog
from scipy.special import expit
from scipy.stats.contingency import odds_ratio
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from statsmodels.stats.contingency_tables import StratifiedTable
from statsmodels.stats.multitest import multipletests
I=Path('data/processed/v0.4.0'); P=Path('data/processed/v0.5.1'); O=Path('data/processed/v0.6.0'); R=Path('data/reference/subtypes'); F=Path('results/figures/v0.6.0'); F.mkdir(parents=True,exist_ok=True)
L=['CIN','EBV','MSI','GS']
def read(p): return pd.read_csv(p,sep='\t')
def save(d,n): d.to_csv(O/(n+'.tsv'),sep='\t',index=False)
def bh(p): return multipletests(np.nan_to_num(np.asarray(p,float),nan=1),method='fdr_bh')[1]
d=read(O/'patient_subtype_matrix.tsv').set_index('Patient_ID',verify_integrity=True).sort_index(); primary=d[d.Subtype.isin(L)]
assert len(d)==431 and len(primary)==368
v=read(I/'protein_altering_mutations.tsv'); keys=['Chromosome','Start_Position','End_Position','Reference_Allele','Tumor_Seq_Allele2']; v['event']=list(map(tuple,v[keys].to_numpy())); events=v.groupby(['Patient_ID','Hugo_Symbol']).event.agg(set).to_dict(); del v
G=pd.crosstab(pd.Series([p for p,g in events],name='Patient_ID'),pd.Series([g for p,g in events],name='Gene')).reindex(d.index,fill_value=0).astype(bool)
assert np.array_equal(G.TP53.astype(int),d.TP53) and np.array_equal(G.ARID1A.astype(int),d.ARID1A)
def fit(y,x):
    y=np.asarray(y,float); x=np.asarray(x,float); k=x.shape[1]; n=len(y)
    bad=dict(Beta=np.nan,SE=np.nan,OR=np.nan,CI_low=np.nan,CI_high=np.nan,P_value=1.,LL=np.nan,AIC=np.nan,BIC=np.nan,Status='unstable')
    if len(np.unique(y))<2 or np.linalg.matrix_rank(x)<k: return bad|{'Status':'constant_or_rank_deficient'}
    fun=lambda b: np.logaddexp(0,x@b).sum()-y@(x@b)
    jac=lambda b: x.T@(expit(x@b)-y)
    def hess(b):
        p=expit(x@b); return x.T@((p*(1-p))[:,None]*x)
    r=minimize(fun,np.zeros(k),jac=jac,hess=hess,method='trust-exact',options={'gtol':1e-9})
    h=hess(r.x)
    if np.max(np.abs(jac(r.x)))>1e-5 or np.max(np.abs(r.x))>25 or np.linalg.cond(h)>1e10: return bad
    # LP detects complete or quasi separation: nonnegative margins, at least one positive.
    z=x*(2*y-1)[:,None]; lp=linprog(-z.sum(axis=0),A_ub=-z,b_ub=np.zeros(n),bounds=[(-1,1)]*k,method='highs')
    if not lp.success or -lp.fun>1e-7: return bad|{'Status':'separation_or_lp_failure'}
    b=r.x[1]; se=np.sqrt(np.linalg.inv(h)[1,1]); ll=-fun(r.x)
    return dict(Beta=b,SE=se,OR=np.exp(b),CI_low=np.exp(b-1.96*se),CI_high=np.exp(b+1.96*se),P_value=2*stats.norm.sf(abs(b/se)),LL=ll,AIC=2*k-2*ll,BIC=np.log(n)*k-2*ll,Status='ok')
def design(q,a,b,m):
    ids=q.index; bg=np.array([d.loc[p,'Mutation_Count']-len(events.get((p,a),set())|events.get((p,b),set())) for p in ids]); assert (bg>=0).all()
    x=[np.ones(len(q)),G.loc[ids,a].astype(float)]; levels=[s for s in L+['POLE'] if s in set(q.Subtype)]
    if m>=2: x.append(np.log1p(bg))
    if m==3: x.extend((q.Subtype==s).astype(float) for s in levels[1:])
    return G.loc[ids,b].astype(float),np.column_stack(x)
rec=read(R/'subtype_reconciliation.tsv').set_index('Patient_ID'); a=rec['stad_pancan_patient.tsv']; b=rec['stad_tcga_pub_sample.tsv']; fallback=d.assign(Subtype=rec.Fallback_Subtype.reindex(d.index)); concord=d.loc[d.index.intersection(rec.index[(a==b)&a.isin(L)])]; cohorts={'primary':primary,'including_POLE':d[d.Subtype.isin(L+['POLE'])],'fallback':fallback[fallback.Subtype.isin(L)],'concordant':concord,'full_baseline':d}
rows=[]
for name,q in cohorts.items():
    prev=None
    for m in range(1,3 if name=='full_baseline' else 4):
        y,x=design(q,'TP53','ARID1A',m); f=fit(y,x); lr=2*(f['LL']-prev['LL']) if prev else np.nan; df=x.shape[1]-prev['k'] if prev else 0
        rows.append(dict(Cohort=name,Model=m,N=len(q),LR=lr,LR_df=df,LR_P=stats.chi2.sf(max(0,lr),df) if df and np.isfinite(lr) else np.nan,**f)); prev=f|{'k':x.shape[1]}
sens=pd.DataFrame(rows); save(sens,'subtype_sensitivity_analysis')
pairs=read(P/'adjusted_cooccurrence.tsv'); assert len(pairs)==435 and not pairs.duplicated(['Gene_A','Gene_B']).any(); rows=[]
for a,b in pairs[['Gene_A','Gene_B']].itertuples(index=False,name=None):
    y,x=design(primary,a,b,3); rows.append(dict(Gene_A=a,Gene_B=b,N=len(y),**fit(y,x)))
pair=pd.DataFrame(rows); pair['FDR']=bh(pair.P_value); save(pair,'subtype_pair_python')
# Compare independent fits to Scala when available, without claiming validation of failed fits.
sp=O/'subtype_adjusted_cooccurrence.tsv'
if sp.exists():
    z=pair.merge(read(sp),on=['Gene_A','Gene_B'],suffixes=('_Python','_Scala'),validate='one_to_one'); assert len(z)==435
    z['Beta_difference']=abs(z.Beta_Python-z.Beta_Scala); z['SE_difference']=abs(z.SE_Python-z.SE_Scala); z['Validation']=np.where((z.Status_Python=='ok')&(z.Status_Scala=='ok')&(z.Beta_difference<1e-5)&(z.SE_difference<1e-5),'pass','review'); save(z,'subtype_pair_validation')
# Omnibus Pearson tests: require all expected cells >=5; sparse tests use deterministic permutation of subtype labels.
rng=np.random.default_rng(202606); labels=primary.Subtype.to_numpy(); membership=np.array([labels==s for s in L],int); sizes=membership.sum(axis=1)
def associations(matrix,prefix):
    x=matrix.loc[primary.index].to_numpy(dtype=int); totals=x.sum(axis=0); obs=membership@x; expected=sizes[:,None]*totals/len(primary); den=expected*(1-totals/len(primary)); eligible=(totals>=5)&(totals<=len(primary)-5); score=np.sum(np.divide((obs-expected)**2,den,out=np.zeros_like(expected),where=den>0),axis=0); p=np.ones(len(totals)); dense=eligible&(expected.min(axis=0)>=5)&((sizes[:,None]-expected).min(axis=0)>=5); p[dense]=stats.chi2.sf(score[dense],3)
    sparse=eligible&~dense; from scipy.sparse import csr_matrix; xs=csr_matrix(x[:,sparse]); hits=np.zeros(xs.shape[1],int)
    # 999 permutations: limited resolution, explicitly exploratory.
    for _ in range(999):
        o=(xs.T@membership[:,rng.permutation(len(primary))].T).T; st=((o-expected[:,sparse])**2/den[:,sparse]).sum(axis=0); hits+=st>=score[sparse]-1e-10
    p[sparse]=(hits+1)/1000
    t=pd.DataFrame({'Feature':matrix.columns,'Mutated':totals,'Statistic':score,'P_value':p,'Method':np.where(dense,'Pearson',np.where(sparse,'permutation_999','not_tested'))}); t['FDR']=1.; t.loc[eligible,'FDR']=bh(p[eligible]); save(t,prefix+'_association'); freq=pd.DataFrame(obs/sizes[:,None],index=L,columns=matrix.columns).T; freq.index.name='Feature'; save(freq.reset_index(),prefix+'_prevalence'); return t,freq
# Use sparse multiplication for the large gene matrix.
gt,gf=associations(G,'subtype_gene'); pm=read(P/'pathway_patient_matrix.tsv'); assert not pm.duplicated(['Patient_ID','Pathway']).any(); W=pm.pivot(index='Patient_ID',columns='Pathway',values='Mutated').reindex(d.index); assert not W.isna().any().any(); assert W.isin([0,1]).all().all(); pt,pf=associations(W,'subtype_pathway')
rows=[]
for a,b in itertools.combinations(L,2):
    x=primary.loc[primary.Subtype==a,'Mutation_Count']; y=primary.loc[primary.Subtype==b,'Mutation_Count']; t=stats.mannwhitneyu(x,y); rows.append([a,b,t.statistic,t.pvalue,2*t.statistic/(len(x)*len(y))-1])
t=pd.DataFrame(rows,columns=['A','B','U','P_value','Rank_biserial']); t['FDR']=bh(t.P_value); save(t,'subtype_mutation_pairwise'); k=stats.kruskal(*[primary.loc[primary.Subtype==s,'Mutation_Count'] for s in L]); save(pd.DataFrame([dict(H=k.statistic,P_value=k.pvalue)]),'subtype_mutation_omnibus'); save(d.groupby('Subtype').Mutation_Count.agg(['size','median','min','max','mean']).reset_index(),'subtype_mutation_burden')
inc=d.index.isin(primary.index); u=stats.mannwhitneyu(d.loc[inc,'Mutation_Count'],d.loc[~inc,'Mutation_Count']); save(pd.DataFrame([dict(Included=inc.sum(),Excluded=(~inc).sum(),Included_median=d.loc[inc,'Mutation_Count'].median(),Excluded_median=d.loc[~inc,'Mutation_Count'].median(),P_value=u.pvalue)]),'subtype_missingness')
rows=[]; tables=[]
for s in L:
    q=primary[primary.Subtype==s]; t=pd.crosstab(q.TP53,q.ARID1A).reindex(index=[0,1],columns=[0,1],fill_value=0).to_numpy(); tables.append(t); r=odds_ratio(t); ci=r.confidence_interval(); rows.append(dict(Subtype=s,N=len(q),Neither=t[0,0],ARID1A_only=t[0,1],TP53_only=t[1,0],Both=t[1,1],OR=r.statistic,CI_low=ci.low,CI_high=ci.high,P_value=stats.fisher_exact(t).pvalue))
st=pd.DataFrame(rows); st['FDR']=bh(st.P_value); save(st,'stratified_exact'); cm=StratifiedTable(tables); ci=cm.oddsratio_pooled_confint(); save(pd.DataFrame([dict(OR=cm.oddsratio_pooled,CI_low=ci[0],CI_high=ci[1],CMH_P=cm.test_null_odds().pvalue,Heterogeneity_P=cm.test_equal_odds(adjust=True).pvalue)]),'stratified_pooled')
def plot(name,draw,size=(8,5)):
    f,ax=plt.subplots(figsize=size); draw(ax); f.tight_layout();
    for ext in ['png','svg']: f.savefig(F/f'{name}.{ext}',dpi=160)
    plt.close(f)
def bars(ax):
    c=primary.Subtype.value_counts().reindex(L); ax.bar(c.index,c); ax.set_ylabel('Patients'); ax.bar_label(ax.containers[0])
plot('subtype_distribution',bars)
def burden(ax):
    for i,s in enumerate(L):
        y=primary.loc[primary.Subtype==s,'Mutation_Count']; ax.scatter(i+rng.uniform(-.12,.12,len(y)),y,s=8,alpha=.35); ax.plot([i-.2,i+.2],[y.median()]*2,color='black')
    ax.set_xticks(range(4),L); ax.set_yscale('log'); ax.set_ylabel('Mutation count')
plot('subtype_mutation_counts',burden)
def heat(ax,m,title):
    im=ax.imshow(m,aspect='auto',vmin=0,vmax=1); ax.set_yticks(range(len(m)),m.index); ax.set_xticks(range(len(m.columns)),m.columns,rotation=30,ha='right'); ax.set_title(title); ax.figure.colorbar(im,ax=ax,label='Mutation prevalence')
top=G.loc[primary.index].sum().nlargest(20).index; plot('subtype_gene_heatmap',lambda ax:heat(ax,gf.loc[top],'Most recurrent genes'),(7,8))
ncg=read(P/'cancer_gene_recurrence.tsv'); cg=[g for g in G.loc[primary.index].sum().sort_values(ascending=False).index if g in set(ncg.Gene)][:20]; plot('subtype_cancer_genes',lambda ax:heat(ax,gf.loc[cg],'Curated cancer genes'),(7,8))
pp=pt.sort_values(['FDR','P_value']).Feature.head(15); plot('subtype_pathway_heatmap',lambda ax:heat(ax,pf.loc[pp],'Pathway mutation prevalence'),(13,8))
def onco(ax):
    ids=primary.sort_values(['Subtype','Mutation_Count']).index; im=ax.imshow(G.loc[ids,top].T,aspect='auto',interpolation='nearest',vmin=0,vmax=1); ax.set_yticks(range(len(top)),top); ax.set_xlabel('Patients grouped by subtype'); ax.set_xticks([]); ax.figure.colorbar(im,ax=ax,ticks=[0,1]);
    for i in np.flatnonzero(primary.loc[ids].Subtype.to_numpy()[1:]!=primary.loc[ids].Subtype.to_numpy()[:-1]): ax.axvline(i+.5,color='white')
plot('subtype_oncoplot',onco,(12,7))
def dot(ax):
    q=pt.sort_values(['FDR','P_value']).head(15); ax.scatter(-np.log10(q.FDR.clip(lower=1e-300)),range(len(q)),s=20+q.Mutated/4); ax.set_yticks(range(len(q)),q.Feature); ax.invert_yaxis(); ax.set_xlabel('-log10 FDR (size = mutated patients)')
plot('subtype_pathway_association',dot,(13,8))
def forest(ax,q,names):
    for i,r in enumerate(q.itertuples()):
        if np.isfinite(r.OR) and r.OR>0 and np.isfinite(r.CI_high) and r.CI_low>0: ax.errorbar(r.OR,i,xerr=[[r.OR-r.CI_low],[r.CI_high-r.OR]],fmt='o')
        else: ax.text(1,i,'boundary / unbounded',ha='center')
    ax.set_yticks(range(len(q)),names); ax.axvline(1,ls='--'); ax.set_xscale('log'); ax.set_xlabel('Odds ratio (95% CI)'); ax.invert_yaxis()
plot('tp53_arid1a_models',lambda ax:forest(ax,sens[sens.Cohort=='primary'],['Unadjusted','Mutation count','Count + subtype']))
plot('subtype_stratified_forest',lambda ax:forest(ax,st,st.Subtype))
plot('subtype_metadata_coverage',lambda ax:d.Subtype.value_counts().plot.bar(ax=ax))
print(sens[['Cohort','Model','N','OR','P_value','Status']].to_string(index=False)); print('Pair fits:',pair.Status.value_counts().to_dict())
