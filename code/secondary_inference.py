#!/usr/bin/env python3
"""Reproduce secondary comparator, categorical and composition-adjusted tests.
Numerical methods extracted from the executed figure-production source; no plotting or editorial inputs.
"""
import argparse, io, itertools
from pathlib import Path
from zipfile import ZipFile
import numpy as np
import pandas as pd
from scipy import stats
A5=['germ_cell','somatic_stromal','somatic_Sertoli','immune_myeloid','vascular_endothelial']
A7=['spermatogonia_early_germ_cell','meiotic_spermatocyte','meiotic_postmeiotic_transition_germ_cell','round_elongating_spermatid','spermatid_flagellar_germ_cell','elongating_late_spermatid']
SUBS={'full_31':('Full (31)',lambda x:x>=0),'exclude_SCOS_24':('No SCOS (24)',lambda x:x<4),'arrest_only_20':('Arrest only (20)',lambda x:(x>0)&(x<4))}
RNA=['non_obstructive_azoospermia','obstructive_azoospermia','varicocele','commercial_normal_testis']

def need(ok,msg):
 if not ok:raise ValueError(msg)

def bh(p):
 p=np.array(p,float);o=np.argsort(p);q=np.empty(len(p));q[o]=np.minimum.accumulate((p[o]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1);return q

def rankperm(a,b):
 y=np.r_[a,b];n=len(a);r=np.rint(2*stats.rankdata(y)).astype(int);center=n*(len(y)+1);obs=r[:n].sum();tot=tail=0
 for ix in itertools.combinations(range(len(y)),n):
  tot+=1;tail+=abs(r[list(ix)].sum()-center)>=abs(obs-center)
 return tail/tot,int(tail),tot

def welch(a,b):
 d=float(a.mean()-b.mean());v1=a.var(ddof=1)/len(a);v2=b.var(ddof=1)/len(b);df=(v1+v2)**2/(v1*v1/(len(a)-1)+v2*v2/(len(b)-1));h=stats.t.ppf(.975,df)*np.sqrt(v1+v2);return d,d-h,d+h

def adj(y,x,g):
 X=np.c_[np.ones(len(y)),x,g];need(np.linalg.matrix_rank(X)==3,'rank deficiency');b=np.linalg.lstsq(X,y,rcond=None)[0];e=y-X@b;inv=np.linalg.inv(X.T@X);df=len(y)-3;se=np.sqrt((e@e/df)*inv[1,1]);h=np.einsum('ij,jk,ik->i',X,inv,X);hs=np.sqrt((inv@(X.T@((e/(1-h))[:,None]**2*X))@inv)[1,1]);crit=stats.t.ppf(.975,df)
 return dict(beta=b[1],se=se,p=2*stats.t.sf(abs(b[1]/se),df),ci_low=b[1]-crit*se,ci_high=b[1]+crit*se,hc3_se=hs,hc3_p=2*stats.t.sf(abs(b[1]/hs),df),vif=1/(1-np.corrcoef(x,g)[0,1]**2))

def main(args):
 with ZipFile(args.projection) as z:
  sco=pd.read_csv(io.BytesIO(z.read('P147_C_Sample_Scores.tsv')),sep='\t')
  meta=pd.read_csv(io.BytesIO(z.read('P147_C_Sample_Metadata.tsv')),sep='\t')
 sco=sco.merge(meta,on=['dataset','sample_id'],validate='many_to_one');sco=sco[sco.family.isin(['A5','A7']) & sco.expression_filter.eq('none')]
 rows=[];kws=[];adjs=[]
 for sc,pol in [('baseline','exact'),('baseline','primary'),('primary_singlet_mt_lt_20','primary')]:
  part=sco[sco.scenario.eq(sc)&sco.mapping_policy.eq(pol)];need(len(part)==495 and part.score.notna().all(),'secondary score census')
  rna=part[part.dataset.eq('GSE216907')];arr=part[part.dataset.eq('GSE45885')];
  cons=[('NOA_vs_all_non_NOA',RNA[1:])]+[('NOA_vs_'+v,[g]) for v,g in zip(['OA','VARICOCELE','COMMERCIAL_NORMAL'],RNA[1:])]+[('NOA_vs_all_non_NOA_EXCLUDE_'+v,[h for h in RNA[1:] if h!=g]) for v,g in zip(['OA','VARICOCELE','COMMERCIAL_NORMAL'],RNA[1:])]
  for name,groups in cons:
   block=[]
   for p in A5:
    a=rna[(rna.programme==p)&(rna.disease_group_curated==RNA[0])].score.to_numpy();b=rna[(rna.programme==p)&rna.disease_group_curated.isin(groups)].score.to_numpy();need(len(a)==8 and len(b)==2*len(groups),'RNA group count');d,lo,hi=welch(a,b);pv,tail,tot=rankperm(a,b);old=stats.mannwhitneyu(a,b,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue;block.append(dict(scenario=sc,mapping_policy=pol,programme=p,subset=name,n_NOA=len(a),n_comparator=len(b),mean_NOA=a.mean(),mean_comparator=b.mean(),effect=d,ci_low=lo,ci_high=hi,raw_p=pv,permutation_tail=tail,permutation_total=tot,original_asymptotic_p=old,exploratory=len(b)==2))
   for r,q,oq in zip(block,bh([r['raw_p'] for r in block]),bh([r['original_asymptotic_p'] for r in block])):r.update(BH=q,original_asymptotic_BH=oq)
   rows.extend(block)
  broad=arr[arr.programme.eq('germ_cell')].set_index('sample_id').score
  for family,prs in [('A5',A5),('A7',A7)]:
   for sub,(_,mask) in SUBS.items():
    if family=='A5' and sub=='arrest_only_20':continue
    block=[];ab=[]
    for p in prs:
     a=arr[arr.programme.eq(p)].sort_values('sample_id');a=a[mask(a.spermatogenic_failure_severity)];x=a.spermatogenic_failure_severity.to_numpy();y=a.score.to_numpy();groups=[y[x==g] for g in sorted(set(x))];h,pv=stats.kruskal(*groups);block.append(dict(scenario=sc,mapping_policy=pol,family=family,programme=p,subset=sub,n=len(y),n_groups=len(groups),kruskal_H=h,raw_p=pv))
     if family=='A5' and p!='germ_cell':ab.append(dict(scenario=sc,mapping_policy=pol,family=family,programme=p,subset=sub,n=len(y),**adj(y,x,broad.loc[a.sample_id].to_numpy())))
    for r,q in zip(block,bh([r['raw_p'] for r in block])):r['BH']=q
    kws.extend(block)
    if ab:
     for r,q,hq in zip(ab,bh([r['p'] for r in ab]),bh([r['hc3_p'] for r in ab])):r.update(BH=q,hc3_BH=hq)
     adjs.extend(ab)
 co=pd.DataFrame(rows);kw=pd.DataFrame(kws);ad=pd.DataFrame(adjs);need((len(co),len(kw),len(ad))==(105,84,24),'secondary counts')

 out=args.output;out.mkdir(parents=True,exist_ok=False)
 for df,n in [(co,'Comparator_Sensitivity'),(kw,'Categorical_Kruskal_Wallis'),(ad,'Compartment_Adjusted_OLS')]:df.to_csv(out/(n+'.tsv'),sep='\t',index=False,float_format='%.17g')
 print('SECONDARY_RECORDS=213')

if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--projection',type=Path,required=True);p.add_argument('--output',type=Path,required=True);main(p.parse_args())
