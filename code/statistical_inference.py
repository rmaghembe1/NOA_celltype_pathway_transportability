#!/usr/bin/env python3
"""P147_D: inference from frozen P147_C scores; no new projections or source edits.
Usage: python3 -B SCRIPT --projection PATH --qc PATH --output NEW_ZIP
Requires NumPy and SciPy. The archived parent data are authenticated before use.
"""
import argparse, csv, io, itertools, json, math, sys
from collections import Counter, defaultdict
from hashlib import sha256
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
import numpy as np
import scipy
from scipy import stats

C_SHA='49fff211f551bcd256b2dc35b76b96c41cb7657aa5dc23c9f4a9ed24d0065a95'
Q_SHA='15c4da07c3dd5aff5ed5c2028d25d9bd2aaeed09c0712bee862432b960bff343'
KEY=('dataset','scenario','family','programme','mapping_policy','expression_filter')
IDX=np.array(list(itertools.combinations(range(14),8)),dtype=np.int64)
NA='NA'
def need(ok,msg):
    if not ok: raise ValueError(msg)
def digest(b): return sha256(b).hexdigest()
def loadzip(p,h):
    need(p.is_file() and not p.is_symlink(),'invalid source '+str(p)); b=p.read_bytes(); need(digest(b)==h,'source hash '+str(p)); z=ZipFile(io.BytesIO(b)); need(z.testzip() is None and len(z.namelist())==len(set(z.namelist())),'zip structure'); return z
def table(z,n):
    return list(csv.DictReader(io.StringIO(z.read(n).decode('utf-8')),delimiter='\t'))
def key(r): return tuple(r[k] for k in KEY)
def unique(rows,fn):
    d={fn(r):r for r in rows}; need(len(d)==len(rows),'duplicate keys'); return d
def bh(rows,p,q):
    # Use the planned family size even if one test is unavailable.
    have=sorted((float(r[p]),i) for i,r in enumerate(rows) if r[p]!=NA)
    val=1.
    for j in range(len(have)-1,-1,-1):
        x,i=have[j]; val=min(val,len(rows)*x/(j+1)); rows[i][q]=val
    for r in rows: r.setdefault(q,NA)
def sign(x): return NA if x==NA else int(np.sign(float(x)))
def signif(x): return NA if x==NA else float(x)<.05
def p_t(t,df): return float(2*stats.t.sf(abs(t),df))
def corr(a,b):
    if np.ptp(a)==0 or np.ptp(b)==0:return NA
    return float(np.corrcoef(a,b)[0,1])
def exact_rank(y,noa):
    ranks=np.rint(2*stats.rankdata(y)).astype(np.int64)
    # doubled midranks; center = 2 * 8 * (14+1)/2 = 120
    obs=int(ranks[noa].sum()); perm=ranks[IDX].sum(axis=1)
    tail=int(np.sum(abs(perm-120)>=abs(obs-120)))
    return tail/len(IDX),tail,obs/2-36

def welch(a,b):
    va=float(np.var(a,ddof=1))/len(a); vb=float(np.var(b,ddof=1))/len(b)
    delta=float(np.mean(a)-np.mean(b)); v=va+vb
    if v==0:return delta,NA,NA,NA,NA
    df=v*v/(va*va/(len(a)-1)+vb*vb/(len(b)-1)); se=math.sqrt(v); w=float(stats.t.ppf(.975,df))*se
    return delta,delta-w,delta+w,se,df

def ols(y,x,g):
    X=np.column_stack((np.ones(len(y)),x,g)); df=len(y)-3
    if np.linalg.matrix_rank(X)<3:return {'adjusted_status':'HOLD_RANK_DEFICIENT'}
    b=np.linalg.lstsq(X,y,rcond=None)[0]; e=y-X@b; rss=float(e@e); inv=np.linalg.inv(X.T@X); hat=np.einsum('ij,jk,ik->i',X,inv,X); mse=rss/df
    if mse<=0:return {'adjusted_status':'HOLD_ZERO_RESIDUAL_VARIANCE'}
    se=math.sqrt(mse*inv[1,1]); t=float(b[1]/se); crit=float(stats.t.ppf(.975,df))
    c=corr(x,g); vif=1/(1-c*c) if c!=NA and abs(c)<1 else NA
    cook=(e*e/(3*mse))*hat/(1-hat)**2
    hc3=inv@(X.T@((e/(1-hat))[:,None]**2*X))@inv
    hs=math.sqrt(max(0,float(hc3[1,1])))
    loo=[]
    for j in range(len(y)):
        a=np.arange(len(y))!=j
        if np.linalg.matrix_rank(X[a])==3:loo.append(float(np.linalg.lstsq(X[a],y[a],rcond=None)[0][1]))
    return dict(adjusted_status='PASS',adjusted_beta=float(b[1]),adjusted_se=se,adjusted_ci_low=float(b[1]-crit*se),adjusted_ci_high=float(b[1]+crit*se),adjusted_p=p_t(t,df),adjusted_df=df,germ_score_predictor_corr=c,predictor_vif=vif,max_leverage=float(max(hat)),max_cooks_distance=float(max(cook)),hc3_se=hs,hc3_p=p_t(float(b[1])/hs,df) if hs>0 else NA,loo_beta_min=min(loo) if loo else NA,loo_beta_max=max(loo) if loo else NA,loo_valid=len(loo))

def tsv(rows):
    fields=list(dict.fromkeys(k for r in rows for k in r)); s=io.StringIO(newline=''); w=csv.DictWriter(s,fieldnames=fields,delimiter='\t',lineterminator='\n',restval=NA);w.writeheader();w.writerows(rows);return s.getvalue().encode()
def main(args):
    need(not args.output.exists() and not args.output.is_symlink(),'output exists')
    z=loadzip(args.projection,C_SHA); q=loadzip(args.qc,Q_SHA)
    m=json.loads(z.read('Evidence_manifest.json')); need(len(m)==6 and set(z.namelist())=={r['member'] for r in m}|{'Evidence_manifest.json'},'manifest census')
    for r in m:
        b=z.read(r['member']);need(len(b)==r['bytes'] and digest(b)==r['sha256'],'manifest parity')
    p='P147_C_'; rec=unique(table(z,p+'Projection_Recovery.tsv'),key); comp=unique(table(z,p+'Projection_Comparisons.tsv'),key); meta=table(z,p+'Sample_Metadata.tsv'); scores=table(z,p+'Sample_Scores.tsv')
    need(len(rec)==1143 and set(rec)==set(comp) and len(scores)==22479,'projection census'); need(Counter(r['status'] for r in rec.values())=={'PASS':1130,'HOLD_FEWER_THAN_5_MATCHED_GENES':4,'HOLD_A7_FEWER_THAN_3_DONORS':9},'status census')
    md={ds:sorted([r for r in meta if r['dataset']==ds],key=lambda r:r['sample_id']) for ds in ('GSE216907','GSE45885')}; need([len(md[d]) for d in md]==[14,31],'metadata counts')
    ids={ds:[r['sample_id'] for r in v] for ds,v in md.items()}; need(all(len(v)==len(set(v)) for v in ids.values()),'metadata duplicates')
    noa=np.array([r['disease_group_curated']=='non_obstructive_azoospermia' for r in md['GSE216907']]); need(sum(noa)==8 and Counter(r['disease_group_curated'] for r in md['GSE216907'])=={'non_obstructive_azoospermia':8,'obstructive_azoospermia':2,'varicocele':2,'commercial_normal_testis':2},'RNA group census')
    sev=np.array([int(r['spermatogenic_failure_severity']) for r in md['GSE45885']]); need(Counter(sev)=={0:4,1:11,2:7,3:2,4:7},'array histology census')
    groupnames={0:'full_spermatogenesis',1:'postmeiotic_arrest',2:'meiotic_arrest',3:'premeiotic_arrest',4:'SCOS'}
    samplemap=defaultdict(dict)
    for r in scores:
        k=key(r);need(k in rec and r['sample_id'] not in samplemap[k] and r['status']==rec[k]['status'],'score identity/status');samplemap[k][r['sample_id']]=r['score']
    arrays={}
    for k,r in rec.items():
        need(set(samplemap[k])==set(ids[k[0]]) and int(r['sample_count'])==len(ids[k[0]]) and r['status']==comp[k]['status'],'sample/group parity')
        a=[samplemap[k][i] for i in ids[k[0]]]
        if r['status']=='PASS':
            a=np.array([float(x) for x in a]);need(np.isfinite(a).all() and int(r['used_genes'])>=5,'valid score')
            arrays[k]=a
        else:need(all(x in (NA,'') for x in a),'non-NA hold score')
    need(len(arrays)==1130,'evaluable arrays')
    print('P147_C_MANIFEST=6/6_PASS; PROJECTION_GROUPS=1143; SAMPLE_RECORDS=22479',flush=True)
    rows=[]; histdesc=[]; catdesc=[]; exact_replay=[]
    for k,r in sorted(rec.items()):
        ds,sc,fam,pr,pol,flt=k; y=arrays.get(k); valid=y is not None
        base=dict(zip(KEY,k)); base.update(projection_status=r['status'],used_genes=int(r['used_genes']))
        # Historical comparators are descriptive only; no reintroduced tiers or inferential claims.
        if fam.startswith('historical'):
            h=dict(base)
            if valid and ds=='GSE216907':h.update(effect_type='mean_difference_NOA_minus_comparator',effect=float(y[noa].mean()-y[~noa].mean()),separation=bool(y[noa].max()<y[~noa].min() or y[noa].min()>y[~noa].max()))
            elif valid:h.update(effect_type='Spearman_rho_full_31',effect=corr(stats.rankdata(y),stats.rankdata(sev)))
            histdesc.append(h);continue
        # Categorical means, SDs and pointwise t intervals (descriptive, not multiplicity adjusted).
        categories=[('NOA',noa),('comparator',~noa)] if ds=='GSE216907' else [(name,sev==j) for j,name in groupnames.items()]
        for name,mask in categories:
            v=dict(base,category=name,n=int(mask.sum()))
            if valid:
                a=y[mask]; sd=float(np.std(a,ddof=1)); mean=float(np.mean(a)); half=float(stats.t.ppf(.975,len(a)-1))*sd/math.sqrt(len(a));v.update(mean=mean,sd=sd,ci_low=mean-half,ci_high=mean+half,median=float(np.median(a)),minimum=float(a.min()),maximum=float(a.max()))
            catdesc.append(v)
        sets=[('NOA8_comparator6',np.ones(14,dtype=bool))] if ds=='GSE216907' else [('full_31',sev>=0),('exclude_SCOS_24',sev<4)]+([('arrest_only_20',(sev>0)&(sev<4))] if fam=='A7' else [])
        for sub,mask in sets:
            s=dict(base,subset=sub,n=int(mask.sum()),effect_type='mean_difference_NOA_minus_comparator' if ds=='GSE216907' else 'Spearman_rho',effect=NA,raw_p=NA,original_method_p=NA,adjusted_status='NOT_APPLICABLE' if fam=='A5' else 'HOLD_PROJECTION',adjusted_beta=NA,adjusted_se=NA,adjusted_p=NA,hc3_p=NA,separation=NA)
            s['test_method']='exact_two_sided_rank_sum_label_permutation' if ds=='GSE216907' else 'Spearman_midrank_asymptotic_t'
            if valid:
                if ds=='GSE216907':
                    a,b=y[noa],y[~noa]; delta,lo,hi,se,df=welch(a,b); pv,tail,u=exact_rank(y,noa)
                    s.update(effect=delta,ci_low=lo,ci_high=hi,welch_se=se,welch_df=df,n_NOA=8,n_comparator=6,mean_NOA=float(a.mean()),mean_comparator=float(b.mean()),raw_p=pv,permutation_tail=tail,permutation_total=3003,U=u,original_method_p=float(stats.mannwhitneyu(a,b,alternative='two-sided',method='asymptotic',use_continuity=True).pvalue),separation=bool(a.max()<b.min() or a.min()>b.max()))
                else:
                    rho=corr(stats.rankdata(y[mask]),stats.rankdata(sev[mask]));pv=NA if rho==NA else (0. if abs(rho)>=1 else p_t(rho*math.sqrt((sum(mask)-2)/(1-rho*rho)),sum(mask)-2));s.update(effect=rho,raw_p=pv,original_method_p=pv)
                if fam=='A7':
                    g=arrays[(ds,sc,'A5','germ_cell',pol,flt)]; s.update(ols(y[mask],(noa.astype(float) if ds=='GSE216907' else sev.astype(float))[mask],g[mask]))
            rows.append(s)
    need(len(rows)==1200 and len(histdesc)==351 and sum(r['raw_p']!=NA for r in rows)==1185,'inference census')
    need(sum(r['adjusted_status']=='PASS' for r in rows)==705,'adjusted census')
    families=defaultdict(list)
    for r in rows:families[tuple(r[x] for x in ('dataset','scenario','family','mapping_policy','expression_filter','subset'))].append(r)
    for group in families.values():
        need(len(group)==(5 if group[0]['family']=='A5' else 6),'family census')
        for p,qname in [('raw_p','BH'),('original_method_p','original_method_BH'),('adjusted_p','adjusted_BH'),('hc3_p','hc3_BH')]:bh(group,p,qname)
    # Replay all comparable previously calculated exact-name/no-filter statistics.
    idx=unique(rows,lambda r:key(r)+(r['subset'],))
    prior=table(q,'QC3/P145_QC3_A_Statistical_Sensitivity.tsv'); maxdelta=0.; nfields=0
    comparisons={'effect':'effect','raw_p':'original_method_p','BH_within_family_subset':'original_method_BH','adjusted_beta':'adjusted_beta','adjusted_se':'adjusted_se','adjusted_p':'adjusted_p','adjusted_BH_within_family_subset':'adjusted_BH'}
    for a in prior:
        k=(a['dataset'],a['scenario'],a['family'],a['programme'],'exact','none',a['subset']); b=idx[k]; n=0; maxd=0.
        for old,new in comparisons.items():
            v=a[old];w=b[new];need((v==NA)==(w==NA),'replay missingness '+str(k)+' '+old)
            if v!=NA:
                d=abs(float(v)-float(w));need(d<=1e-10,'prior numeric replay '+str(k)+' '+old+' '+str(d));maxd=max(maxd,d);n+=1
        if a['separation']!=NA:need((a['separation']=='TRUE')==b['separation'],'separation replay')
        nfields+=n;maxdelta=max(maxdelta,maxd);exact_replay.append(dict(zip(KEY,k[:6]),subset=k[6],numeric_fields=n,max_abs_delta=maxd,status='PASS'))
    need(len(exact_replay)==312,'prior statistical records');print(f'ORIGINAL_METHOD_STATISTICAL_REPLAY=312/312; NUMERIC_FIELDS={nfields}; MAX_ABS_DELTA={maxdelta:.3g}',flush=True)
    sens=[]
    for a in rows:
        b=idx[(a['dataset'],'baseline',a['family'],a['programme'],'primary','none',a['subset'])]
        e=idx[(a['dataset'],'baseline',a['family'],a['programme'],'exact','none',a['subset'])]
        s={x:a[x] for x in KEY+('subset','projection_status','effect','BH','adjusted_beta','adjusted_BH','separation')}
        for prefix,ref in [('primary_baseline',b),('original_exact',e)]:
            for name,fn in [('effect',sign),('BH',signif),('adjusted_beta',sign),('adjusted_BH',signif),('separation',lambda x:x)]:
                va=a[name];vb=ref[name];s[prefix+'_'+name]=vb;s['same_'+prefix+'_'+name]=NA if va==NA or vb==NA else fn(va)==fn(vb)
        sens.append(s)
    primary=[r for r in rows if r['scenario']=='baseline' and r['mapping_policy']=='primary' and r['expression_filter']=='none'];need(len(primary)==39,'primary census')
    # Separate display-friendly categorical summaries, all scores available in parent archive.
    outputs={'P147_D_All_Adult_Normal_Inference.tsv':tsv(rows),'P147_D_Primary_Inference.tsv':tsv(primary),'P147_D_Sensitivity_Comparison.tsv':tsv(sens),'P147_D_Categorical_Score_Summaries.tsv':tsv(catdesc),'P147_D_Historical_Descriptive.tsv':tsv(histdesc),'P147_D_Original_Method_Replay.tsv':tsv(exact_replay),'NOA_R2_P147_D_Statistical_Inference_20261203.py':Path(__file__).read_bytes()}
    receipt=dict(status='PASS_P147_D_FINAL_INFERENCE',source_sha256={'projection':C_SHA,'qc':Q_SHA},versions={'python':sys.version,'numpy':np.__version__,'scipy':scipy.__version__},projection_groups=1143,adult_inference_rows=len(rows),evaluable_unadjusted=1185,evaluable_adjusted=705,primary_rows=39,primary_policy='baseline; primary (conservative); none',historical_descriptive_rows=len(histdesc),prior_statistical_replay={'rows':312,'numeric_fields':nfields,'max_abs_delta':maxdelta,'tolerance':1e-10},methods={'GSE216907':'two-sided absolute centered midrank sum; enumerate all 3003 label allocations conditional on exchangeability; include ties; Welch t pointwise 95% CI for mean difference, not permutation CI','GSE45885':'Spearman midranks with asymptotic t P, original ordinal coding and subsets; categorical descriptive mean and pointwise t CIs','adjusted':'A7 OLS with NOA indicator or ordinal severity and same-scenario A5 germ score; conventional t interval and P; HC3 SE/P with t reference and leave-one-out beta ranges as diagnostics','multiplicity':'BH separately by dataset, scenario, mapping policy, expression filter, family, subset and inference type, planned n=5/6 even for unavailable test; sensitivity analyses not independent confirmations','historical':'descriptive effects only; no historical tiers; no rankings','interpretation':'observational associations; heterogeneous comparator; germ-cell-score adjustment is proxy, not proof of intrinsic biology; small n and post hoc sensitivities'},new_projection_runs=0,new_signature_derivations=0,new_doublet_models=0,frozen_submission_files_modified=0)
    outputs['P147_D_Receipt.json']=(json.dumps(receipt,indent=2)+'\n').encode()
    manifest=[dict(member=k,bytes=len(v),sha256=digest(v)) for k,v in outputs.items()]
    with ZipFile(args.output,'x',compression=ZIP_DEFLATED) as out:
        for k,v in outputs.items():out.writestr(k,v)
        out.writestr('Evidence_manifest.json',json.dumps(manifest,indent=2)+'\n')
    with ZipFile(args.output) as out:
        need(out.testzip() is None and all(digest(out.read(x['member']))==x['sha256'] for x in manifest),'output readback')
    print('INFERENCE=1200_ROWS; UNADJUSTED=1185; ADJUSTED=705; PRIMARY=39');print('ZIP_BYTES='+str(args.output.stat().st_size));print('ZIP_SHA256='+digest(args.output.read_bytes()));print('OUTPUT='+str(args.output));print('FINAL_STATUS=PASS_P147_D_FINAL_INFERENCE')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--projection',type=Path,required=True);p.add_argument('--qc',type=Path,required=True);p.add_argument('--output',type=Path,required=True);main(p.parse_args())
