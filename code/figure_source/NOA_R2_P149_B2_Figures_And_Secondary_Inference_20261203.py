#!/usr/bin/env python3
"""Build R2 Figures 4-6 and preserve S1. New bounded secondary tests only.
Usage: python script.py --source-dir DIR --out-dir NEW_DIR
Required parents: P147_E, P147_C, P147_D, P148_B, P149_B1 archives.
"""
import argparse, hashlib, io, itertools, json, math, sys, zipfile
from pathlib import Path
import numpy as np
import pandas as pd
import scipy
from scipy import stats
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib import colors
from matplotlib.lines import Line2D
from PIL import Image
from openpyxl import load_workbook

PARENTS={
 'E':('P147_E_Scientific_Result_Freeze_20261203.zip','7a3e4ddec1fd243f74c8d4ceac23111d7f1e9a2b5e8113322bbc7bbdba8457c8'),
 'C':('P147_C_Integrated_Harmonized_Projection_20261203.zip','829cb340bdd012eed85205be88e865e28b32999bf66f5e753d650f6af48ae9d0'),
 'D':('P147_D_Final_Inference_20261203.zip','cfb13c7b8b8fa61bde00bc76902a9a75b9a8ab564ef2a561944b0b399f050207'),
 'B':('P148_B_Figure_Source_And_Specificity_20261203.zip','da7642358ed349169b1d59fddfc4525cabf02437a72e40b411440a85c6eeb6f2'),
 'F':('P149_B1_Figures_1_2_3_S2_Staging_20261203.zip','1a154f12e584d13fdcd4f2875782e1bf0cc4ffd542db0d5c352b0f2ceed1fcf5')}
A5=['germ_cell','somatic_stromal','somatic_Sertoli','immune_myeloid','vascular_endothelial']
A7=['spermatogonia_early_germ_cell','meiotic_spermatocyte','meiotic_postmeiotic_transition_germ_cell','round_elongating_spermatid','spermatid_flagellar_germ_cell','elongating_late_spermatid']
LABEL=dict(zip(A5+A7,['Germ cell','Somatic stromal','Sertoli','Immune-myeloid','Vascular-endothelial','Spermatogonia / early','Meiotic spermatocyte*','Meiotic-postmeiotic','Round-elongating','Spermatid flagellar','Elongating-late']))
SUBS={'full_31':('Full (31)',lambda x:x>=0),'exclude_SCOS_24':('No SCOS (24)',lambda x:x<4),'arrest_only_20':('Arrest only (20)',lambda x:(x>0)&(x<4))}
RNA=['non_obstructive_azoospermia','obstructive_azoospermia','varicocele','commercial_normal_testis']
RNAL=['NOA\n(n=8)','OA\n(n=2)','Varicocele\n(n=2)','Commercial\nnormal\n(n=2)']
HIST=['Full\nspermatogenesis\n(n=4)','Postmeiotic\narrest\n(n=11)','Meiotic\narrest\n(n=7)','Premeiotic\narrest\n(n=2)','SCOS\n(n=7)']
HISTSHORT=['Full sperm.','Postmeiotic','Meiotic','Premeiotic','SCOS']
RNA_COL=['#A95743','#41769A','#087E83','#775A9C']; HCOL=['#315D85','#5480A6','#716FA5','#B88748','#A94E63']
INK='#19364C'; MUTED='#557083'; TEAL='#087E83'; GRAY='#E9EFF1'; GRID='#E1E8EC'
plt.rcParams.update({'font.family':'Liberation Sans','font.size':8,'axes.labelsize':8,'axes.titlesize':9,'axes.titleweight':'bold','axes.spines.top':False,'axes.spines.right':False,'axes.edgecolor':'#A3B3BE','axes.labelcolor':INK,'xtick.color':INK,'ytick.color':INK,'text.color':INK,'xtick.labelsize':7.4,'ytick.labelsize':7.4,'svg.fonttype':'none','figure.facecolor':'white','savefig.facecolor':'white','axes.unicode_minus':True})
def sha(b):return hashlib.sha256(b).hexdigest()
def need(ok,msg):
 if not ok:raise ValueError(msg)
def read(z,n):return pd.read_csv(io.BytesIO(z.read(n)),sep='\t')
def wbtab(z,n,s):
 w=load_workbook(io.BytesIO(z.read('R1_frozen_assets/'+n+'.xlsx')),read_only=True,data_only=True);ws=w[s];ws.reset_dimensions();r=list(ws.values);w.close();return pd.DataFrame(r[1:],columns=r[0])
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

def panel(fig,x,y,letter,txt):fig.text(x,y,letter,fontsize=13,fontweight='bold',color=TEAL,va='top');fig.text(x+.033,y-.002,txt,fontsize=9.5,fontweight='bold',va='top')
def qfmt(q):return f'{q:.3g}'
def scatter(ax,d,pr,ds,ci=None):
 sub=d[(d.programme==pr)&(d.dataset==ds)];groups=RNA if ds=='GSE216907' else list(range(5));gcol='disease_group_curated' if ds=='GSE216907' else 'spermatogenic_failure_severity';cols=RNA_COL if ds=='GSE216907' else HCOL;labs=RNAL if ds=='GSE216907' else HIST
 for i,(g,col) in enumerate(zip(groups,cols)):
  v=sub[sub[gcol]==g].sort_values('sample_id').score.to_numpy();need(len(v)>0,'empty score group');offs=np.linspace(-.14,.14,len(v)) if len(v)>1 else [0];ax.scatter(i+offs,v,s=17,c=col,edgecolors='white',linewidths=.35,zorder=3)
  if ci is not None:
   row=ci.iloc[i];m=float(row['mean']);lo=float(row.ci_low);hi=float(row.ci_high);ax.errorbar(i,m,yerr=[[m-lo],[hi-m]],fmt='D',markersize=3.3,color=INK,capsize=3,lw=.9,zorder=4)
  else:ax.hlines(v.mean(),i-.25,i+.25,color=INK,lw=1.5,zorder=4)
 ax.set_title(LABEL[pr],pad=5);ax.set_xticks(range(len(groups)),labs,fontsize=6.0 if ds=='GSE216907' else 6.8);
 if ds=='GSE45885':
  width=ax.get_position().width
  long=['Full spermatogenesis\n(n=4)','Postmeiotic arrest\n(n=11)','Meiotic arrest\n(n=7)','Premeiotic arrest\n(n=2)','SCOS\n(n=7)'];ax.set_xticks(range(5),long,rotation=72 if width<.3 else 60,ha='right',rotation_mode='anchor',fontsize=6.5 if width<.3 else 6.8)
 ax.set_xlim(-.45,len(groups)-.55);ax.grid(axis='y',color=GRID,lw=.6);ax.set_axisbelow(True);ax.tick_params(length=2.5,pad=3);ax.axhline(0,color='#9AAEBA',lw=.65,zorder=1)

def forest(ax,df,prs,typ='effect',xlabel='Mean difference (NOA - comparator)',qcol='BH',hccol=None):
 d=df.set_index('programme').loc[prs];yy=np.arange(len(prs));low='ci_low' if typ=='effect' else 'adjusted_ci_low';high='ci_high' if typ=='effect' else 'adjusted_ci_high';v=d[typ].to_numpy();lo=d[low].to_numpy();hi=d[high].to_numpy();need(np.all(lo<=v) and np.all(v<=hi),'interval ordering')
 mn=min(0,lo.min());mx=max(0,hi.max());span=mx-mn;ax.set_xlim(mn-.055*span,mx+.08*span);ax.set_ylim(len(prs)-.48,-.52);ax.axvline(0,color='#7D96A4',ls='--',lw=.85)
 for i,r in enumerate(d.itertuples()):
  c=TEAL if getattr(r,qcol)<.05 else '#778996';ax.errorbar(v[i],i,xerr=[[v[i]-lo[i]],[hi[i]-v[i]]],fmt='o',markersize=4.2,capsize=2.5,lw=1.15,color=c,zorder=3)
  txt='q='+qfmt(getattr(r,qcol));
  if hccol:txt+=' / '+qfmt(getattr(r,hccol))
  ax.text(1.035,i,txt,transform=ax.get_yaxis_transform(),va='center',ha='left',fontsize=7.1,clip_on=False)
 ax.set_yticks(yy,[LABEL[p] for p in prs]);ax.set_xlabel(xlabel);ax.grid(axis='y',color=GRID,lw=.5);ax.tick_params(axis='y',length=0);ax.spines['left'].set_visible(False);ax.set_axisbelow(True)

def tiles(ax,d,prs,subs,val,qcol,fmt,head=None):
 ax.set_xlim(0,len(subs));ax.set_ylim(len(prs),0);ax.axis('off');
 for j,s in enumerate(subs):ax.text(j+.5,-.12,(head or {}).get(s,SUBS.get(s,(s,))[0]),ha='center',va='bottom',fontsize=7.3)
 for i,p in enumerate(prs):
  ax.text(-.055,i+.5,LABEL[p],ha='right',va='center',fontsize=7.4)
  for j,s in enumerate(subs):
   r=d[(d.programme==p)&(d['subset']==s)];need(len(r)==1,'tile cardinality');r=r.iloc[0];q=float(r[qcol]);fc=TEAL if q<.05 else GRAY;ax.add_patch(plt.Rectangle((j+.018,i+.035),.964,.93,color=fc,lw=0));ax.text(j+.5,i+.5,fmt(float(r[val]))+'   q='+qfmt(q),ha='center',va='center',fontsize=7.1,color='white' if q<.05 else INK)

def save(fig,out,n):
 fig.savefig(out/(n+'.svg'));fig.savefig(out/(n+'.png'),dpi=1200);fig.savefig(out/(n+'_preview.png'),dpi=150)
 fig.savefig(out/(n+'.tif'),dpi=600,pil_kwargs={'compression':'tiff_lzw'});plt.close(fig)
 # Matplotlib TIFF may be RGBA: convert to RGB, preserving dpi and LZW.
 p=out/(n+'.tif');im=Image.open(p);need(im.n_frames==1,'multi-frame');rgb=im.convert('RGB');im.close();rgb.save(p,compression='tiff_lzw',dpi=(600,600));rgb.close();need(p.stat().st_size<10_000_000,'TIFF exceeds 10 MB')
 with Image.open(p) as im:need(im.mode=='RGB' and im.n_frames==1 and im.size[0]>=789 and max(im.size)<=10000,'TIFF structure')

def main(args):
 z={};out=args.out_dir;out.mkdir(parents=True,exist_ok=False)
 for k,(n,h) in PARENTS.items():
  p=args.source_dir/n;b=p.read_bytes();need(sha(b)==h,'parent hash '+n);q=zipfile.ZipFile(io.BytesIO(b));need(q.testzip() is None,'zip');m=json.loads(q.read('Evidence_manifest.json'));need(set(q.namelist())=={r['member'] for r in m}|{'Evidence_manifest.json'},'manifest census');
  for r in m:bb=q.read(r['member']);need(sha(bb)==r['sha256'] and len(bb)==r['bytes'],'member hash')
  z[k]=q
 points=read(z['E'],'primary/Bulk_Sample_Points.tsv');inf=read(z['E'],'primary/Primary_Inference.tsv');cat=read(z['E'],'primary/Categorical_Summaries.tsv');need(len(points)==495 and len(inf)==39 and len(cat)==77,'freeze census');need(z['E'].read('primary/Primary_Inference.tsv')==z['D'].read('P147_D_Primary_Inference.tsv'),'inference parity')
 # P147_C all score records + metadata; use only exact baseline, conservative baseline, and principal combined QC conservative.
 sco=read(z['C'],'P147_C_Sample_Scores.tsv');meta=read(z['C'],'P147_C_Sample_Metadata.tsv');sco=sco.merge(meta,on=['dataset','sample_id'],validate='many_to_one');sco=sco[sco.family.isin(['A5','A7']) & sco.expression_filter.eq('none')]
 replay=0;maxdelta=0.;rows=[];kws=[];adjs=[]
 for sc,pol in [('baseline','exact'),('baseline','primary'),('primary_singlet_mt_lt_20','primary')]:
  part=sco[sco.scenario.eq(sc)&sco.mapping_policy.eq(pol)];need(len(part)==495 and part.score.notna().all(),'secondary score census')
  if sc=='baseline' and pol=='primary':
   chk=part.merge(points,on=['dataset','family','programme','sample_id'],suffixes=('_C','_E'),validate='one_to_one');need(len(chk)==495 and (chk.score_C==chk.score_E).all(),'primary point parity')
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
 def compare(old,new,keys,pairs):
  nonlocal replay,maxdelta
  x=old.merge(new,on=keys,validate='one_to_one',suffixes=('_old','_new'));need(len(x)==len(old)==len(new),'replay row count');
  for a,b in pairs:
   aa=a+'_old' if a in new.columns else a;bb=b+'_new' if b in old.columns else b;delta=np.max(np.abs(x[aa].astype(float)-x[bb].astype(float)));need(delta<=1e-10,'replay '+a+' '+str(delta));replay+=len(x);maxdelta=max(maxdelta,float(delta))
 old=wbtab(z['B'],'S3_Table','A6_G216_Comparator_Sensitivity').rename(columns={'signature':'programme','contrast':'subset'});compare(old,co[co.mapping_policy.eq('exact')],['programme','subset'],[('mean_difference','effect'),('p','original_asymptotic_p'),('FDR_BH_5','original_asymptotic_BH')])
 for sheet,fam in [('A6_G458_Categorical_KW','A5'),('A7_G458_KW','A7')]:
  old=wbtab(z['B'],'S4_Table',sheet).rename(columns={'signature':'programme','analysis_set':'subset'});compare(old,kw[kw.mapping_policy.eq('exact')&kw.family.eq(fam)],['programme','subset'],[('kruskal_H','kruskal_H'),('kruskal_p','raw_p'),('FDR_BH_5' if fam=='A5' else 'kruskal_FDR_BH_6','BH')])
 old=wbtab(z['B'],'S4_Table','A6_G458_Germ_Adjusted').rename(columns={'signature':'programme','analysis_set':'subset'});compare(old,ad[ad.mapping_policy.eq('exact')],['programme','subset'],[('severity_beta','beta'),('severity_SE','se'),('severity_p','p'),('severity_FDR_BH_4','BH')]);need(replay==221,'replay field census')
 for df,n in [(co,'Comparator_Sensitivity'),(kw,'Categorical_Kruskal_Wallis'),(ad,'Compartment_Adjusted_OLS')]:df.to_csv(out/(n+'.tsv'),sep='\t',index=False,float_format='%.17g')
 print('SECONDARY_REPLAY_NUMERIC_FIELDS',replay,'MAX_DELTA',maxdelta,flush=True)
 co=co[co.scenario.eq('baseline')&co.mapping_policy.eq('primary')];
 # Confirm recalculated pooled rows coincide with frozen primary inference.
 a=co[co['subset']=='NOA_vs_all_non_NOA'].set_index('programme').loc[A5];b=inf[(inf.dataset=='GSE216907')&(inf.family=='A5')].set_index('programme').loc[A5];need(np.max(np.abs(a[['effect','ci_low','ci_high','raw_p','BH']].to_numpy()-b[['effect','ci_low','ci_high','raw_p','BH']].to_numpy()))<1e-10,'pooled primary parity');
 kw=kw[kw.scenario.eq('baseline')&kw.mapping_policy.eq('primary')];ad_all=ad[ad.mapping_policy.eq('primary')].copy();ad=ad[ad.scenario.eq('baseline')&ad.mapping_policy.eq('primary')];
 # Figure 4: three distribution plots, all five effects, all five omission contrasts.
 f=plt.figure(figsize=(7.45,5.2));panel(f,.025,.985,'A','Individual RNA-seq projection scores')
 for i,p in enumerate([A5[0],A5[3],A5[1]]):
  ax=f.add_axes([.08+i*.307,.615,.25,.275]);scatter(ax,points,p,'GSE216907');
  if i==0:ax.set_ylabel('Projection score')
 panel(f,.025,.49,'B','Pooled contrast (8 vs 6)');panel(f,.53,.49,'C','Comparator omission (8 vs 4)')
 ax=f.add_axes([.205,.12,.21,.29]);forest(ax,inf[(inf.dataset=='GSE216907')&(inf.family=='A5')],A5,xlabel='Mean difference (95% CI)')
 ax=f.add_axes([.635,.14,.34,.265]);subs=['NOA_vs_all_non_NOA_EXCLUDE_'+v for v in ['OA','VARICOCELE','COMMERCIAL_NORMAL']];tiles(ax,co,A5,subs,'effect','BH',lambda x:f'{x:+.2f}',dict(zip(subs,['Omit OA','Omit varicocele','Omit normal'])));f.text(.63,.075,'Mean difference; exact P with BH correction',fontsize=7.2);f.text(.025,.018,'Each point is one sample; bars in A show means. OA = obstructive azoospermia.',fontsize=7.1,color=MUTED);save(f,out,'Fig4')
 # Figure 5: primary scores only; categorical pointwise CIs replace historical connected means.
 f=plt.figure(figsize=(7.45,8.65));panel(f,.025,.986,'A','Individual scores by histological category')
 for i,p in enumerate([A5[0],A5[3],A5[1]]):
  ax=f.add_axes([.09+i*.304,.805,.235,.115]);scatter(ax,points,p,'GSE45885');
  if i==0:ax.set_ylabel('Projection score')
 panel(f,.025,.672,'B','Other compartment scores: means and 95% CIs')
 for i,p in enumerate([A5[2],A5[4]]):
  ax=f.add_axes([.11+i*.49,.515,.36,.11]);cc=cat[(cat.dataset=='GSE45885')&(cat.programme==p)].set_index('category').loc[['full_spermatogenesis','postmeiotic_arrest','meiotic_arrest','premeiotic_arrest','SCOS']].reset_index();scatter(ax,points,p,'GSE45885',cc)
  if i==0:ax.set_ylabel('Projection score')
 panel(f,.025,.39,'C','Ordinal associations');panel(f,.51,.39,'D','Categorical tests')
 ax=f.add_axes([.20,.195,.235,.145]);r=inf[(inf.dataset=='GSE45885')&(inf.family=='A5')];
 for j,sub in enumerate(['full_31','exclude_SCOS_24']):
  rr=r[r['subset']==sub].set_index('programme').loc[A5];cc=['#315D85',TEAL][j];ax.scatter(rr.effect,np.arange(5)+(-.13 if j==0 else .13),s=24,facecolors=[cc if q<.05 else 'white' for q in rr.BH],edgecolors=cc,linewidths=.85,marker=['o','s'][j],label=['Full (31)','No SCOS (24)'][j],zorder=3)
 ax.axvline(0,color='#8298A4',lw=.8,ls='--');ax.set_xlim(-.85,.85);ax.set_yticks(range(5),[LABEL[p] for p in A5]);ax.set_ylim(4.5,-.5);ax.grid(axis='y',color=GRID,lw=.5);ax.set_xlabel('Spearman rho');ax.tick_params(axis='y',length=0);ax.legend(loc='lower left',bbox_to_anchor=(-.05,1.015),ncol=2,fontsize=6.8,frameon=False,handletextpad=.3,columnspacing=.6,borderaxespad=0)
 ax=f.add_axes([.70,.195,.275,.145]);tiles(ax,kw[kw.family=='A5'],A5,['full_31','exclude_SCOS_24'],'kruskal_H','BH',lambda x:f'H={x:.1f}')
 panel(f,.025,.132,'E','Germ-score-adjusted histology models')
 ax=f.add_axes([.26,.022,.715,.075]);ad_all['subset']=np.where(ad_all.scenario.eq('baseline'),'primary_','qc_')+ad_all['subset'];subs=['primary_full_31','primary_exclude_SCOS_24','qc_full_31','qc_exclude_SCOS_24'];tiles(ax,ad_all,[p for p in A5 if p!='germ_cell'],subs,'beta','BH',lambda x:f'b={x:+.2f}',dict(zip(subs,['Primary: full','Primary: no SCOS','Combined QC: full','Combined QC: no SCOS'])))
 save(f,out,'Fig5')
 # Figure 6: stage order, estimates, CIs, categorical/ordinal/adjusted sensitivity.
 f=plt.figure(figsize=(7.45,8.7));panel(f,.025,.988,'A','RNA-seq pooled contrast (8 vs 6)');panel(f,.52,.988,'B','Germ-score-adjusted RNA-seq model')
 d=inf[(inf.dataset=='GSE216907')&(inf.family=='A7')];ax=f.add_axes([.205,.795,.205,.145]);forest(ax,d,A7,xlabel='Mean difference (95% CI)');ax=f.add_axes([.675,.795,.16,.145]);forest(ax,d,A7,typ='adjusted_beta',xlabel='Adjusted coefficient (95% CI)',qcol='adjusted_BH',hccol='hc3_BH');f.text(.675,.95,'q = conventional / HC3',fontsize=6.8)
 panel(f,.025,.742,'C','Representative histology scores')
 for i,p in enumerate([A7[-1],A7[0]]):
  ax=f.add_axes([.11+i*.49,.59,.36,.10]);scatter(ax,points,p,'GSE45885');
  if i==0:ax.set_ylabel('Projection score')
 sub=list(SUBS);dd=inf[(inf.dataset=='GSE45885')&(inf.family=='A7')]
 for y,letter,title,df,val,q,fmt in [(.476,'D','Ordinal histology associations',dd,'effect','BH',lambda x:f'rho={x:+.2f}'),(.316,'E','Categorical Kruskal-Wallis tests',kw[kw.family=='A7'],'kruskal_H','BH',lambda x:f'H={x:.1f}'),(.156,'F','Germ-score-adjusted histology models',dd,'adjusted_beta','adjusted_BH',lambda x:f'b={x:+.2f}')]:
  panel(f,.025,y,letter,title);ax=f.add_axes([.285,y-.132,.69,.095]);tiles(ax,df,A7,sub,val,q,fmt)
 f.text(.025,.009,'* Meiotic spermatocyte: exploratory. Teal tiles: within-family BH q < 0.05.',fontsize=7.0,color=MUTED);save(f,out,'Fig6')
 (out/'S1_fig.pdf').write_bytes(z['B'].read('R1_frozen_assets/S1_fig.pdf'))
 receipt={'status':'PASS_P149_B2_FIGURE_AND_SECONDARY_EVIDENCE','parent_sha256':{k:h for k,(_,h) in PARENTS.items()},'secondary_records':{'comparator':105,'KW':84,'A5_adjusted':24},'secondary_scenarios':['baseline exact replay','baseline conservative','primary singlets + MT <20% conservative'],'original_numeric_fields_replayed':replay,'max_abs_replay_delta':maxdelta,'P147_E_primary_records_changed':0,'new_projections':0,'new_signature_derivations':0,'new_doublet_models':0,'new_secondary_tests':True,'S1_preserved_sha256':sha((out/'S1_fig.pdf').read_bytes()),'versions':{'python':sys.version,'numpy':np.__version__,'pandas':pd.__version__,'scipy':scipy.__version__,'matplotlib':matplotlib.__version__}}
 (out/'P149_B2_Receipt.json').write_text(json.dumps(receipt,indent=2)+'\n');print(receipt)
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--source-dir',type=Path,required=True);p.add_argument('--out-dir',type=Path,required=True);main(p.parse_args())
