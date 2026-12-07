#!/usr/bin/env python3
"""NOA R2 P147_C: bounded projection only; no signature refitting or inference."""
from pathlib import Path
from hashlib import sha256
from zipfile import ZipFile, ZIP_DEFLATED
from collections import defaultdict, Counter
import csv, io, json, math, sys

ROOT = Path(__file__).resolve().parents[1]
R2 = ROOT / 'inputs'
R1 = R2
MAPPING = R2 / 'mapping.zip'
AUDIT = R2 / 'expression_audit.zip'
QC = R2 / 'qc_aggregate.zip'
Z5 = R1 / 'A5_baseline.zip'
Z7 = R1 / 'A7_baseline.zip'
OUT = None
MATRICES = {
 'GSE216907': ROOT / 'data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv',
 'GSE45885': ROOT / 'data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv'
}
EXPECTED = {
 MAPPING:'9242f03d17b9e820772c3601725d5fb4a1a5e75b64a57e71087d9d0b62ffec82',
 AUDIT:'a3e143359c12036f52946488df69b15cef64d1fb5a1a27e0adc0251c63003ddd',
 QC:'15c4da07c3dd5aff5ed5c2028d25d9bd2aaeed09c0712bee862432b960bff343',
 Z5:'7d531f421fea512ca416e7beeaa5e5391b933817d559444bf56589a4bf6af6ff',
 Z7:'50735c1c163a8f22c1247faeee889b6ded975fbd399894d94f239c6654064315',
 MATRICES['GSE216907']:'5b8de22cfff2c72d11246b0626756fbf4124ab9f395e499e18d810a85c31111f',
 MATRICES['GSE45885']:'b7d45ad57eb1b73a648d36b6fd90c93324e30582968eafd8d353d061451b8ec7'
}
A5=('germ_cell','somatic_stromal','somatic_Sertoli','immune_myeloid','vascular_endothelial')
A7=('elongating_late_spermatid','round_elongating_spermatid','spermatid_flagellar_germ_cell','meiotic_postmeiotic_transition_germ_cell','spermatogonia_early_germ_cell','meiotic_spermatocyte')
SCENARIOS=('baseline','mt_lt_10','mt_lt_20','mt_lt_40','primary_singlet','primary_singlet_mt_lt_20','alternative_singlet','alternative_singlet_mt_lt_20')
POLICIES=('exact','primary','extended')
KEY=('dataset','scenario','family','programme')
NONE='none'; FILTER='TPM_ge1_in_ge2_samples'; TOL=1e-10

def need(ok,msg):
    if not ok: raise SystemExit('STOP_'+msg)

def digest(p):
    h=sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''): h.update(b)
    return h.hexdigest()

def rows(b):
    return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter='\t'))

def member(z,name):
    hits=[n for n in z.namelist() if Path(n).name==name]
    need(len(hits)==1,'ZIP_MEMBER_'+name)
    return z.read(hits[0])

def checked_zip(p,manifest_type):
    z=ZipFile(p)
    need(z.testzip() is None and len(set(z.namelist()))==len(z.namelist()),'ZIP_INTEGRITY_'+p.name)
    if manifest_type:
        mf='Evidence_manifest.json' if manifest_type=='json' else 'Aggregate_Evidence_SHA256.tsv'
        rr=json.loads(z.read(mf)) if manifest_type=='json' else rows(z.read(mf))
        names=[r['member' if manifest_type=='json' else 'archive_member'] for r in rr]
        need(len(names)==len(set(names)) and set(names)==set(z.namelist())-{mf},'MANIFEST_MEMBER_SET_'+p.name)
        for n,r in zip(names,rr):
            b=z.read(n); need(len(b)==int(r['bytes']) and sha256(b).hexdigest()==r['sha256'],'MANIFEST_HASH_'+n)
    return z

def index(rr,fields):
    out={tuple(r[k] for k in fields):r for r in rr}
    need(len(out)==len(rr),'DUPLICATE_KEY_'+'_'.join(fields)); return out

def value(s):
    if s in ('NA','','NaN',None):return None
    v=float(s); need(math.isfinite(v),'NONFINITE_VALUE'); return v

def mean(xs): return math.fsum(xs)/len(xs)

def std(xs):
    m=mean(xs); return math.sqrt(math.fsum((x-m)**2 for x in xs)/(len(xs)-1))

def standardize(xs,logtpm):
    need(len(xs)>1 and all(math.isfinite(x) for x in xs),'INVALID_EXPRESSION')
    need(not logtpm or min(xs)>=0,'NEGATIVE_TPM')
    ys=[math.log2(x+1) for x in xs] if logtpm else list(xs)
    if all(x==ys[0] for x in ys): return (0.0,)*len(ys)
    m=mean(ys); sd=std(ys)
    need(sd>0 and math.isfinite(sd),'INVALID_SD')
    return tuple((x-m)/sd for x in ys)

def rank(xs):
    order=sorted(range(len(xs)),key=lambda i:xs[i]); ranks=[0.0]*len(xs); i=0
    while i<len(order):
        j=i+1
        while j<len(order) and xs[order[j]]==xs[order[i]]:j+=1
        v=(i+1+j)/2
        for k in order[i:j]:ranks[k]=v
        i=j
    return ranks

def cor(a,b):
    if a is None or b is None:return None
    x=mean(a); y=mean(b)
    xx=[v-x for v in a]; yy=[v-y for v in b]
    denom=math.sqrt(math.fsum(t*t for t in xx)*math.fsum(t*t for t in yy))
    return max(-1.,min(1.,math.fsum(i*j for i,j in zip(xx,yy))/denom)) if denom else None

def comparison(a,b):
    if a is None or b is None:return {'pearson':None,'spearman':None,'rmse':None,'max_abs_delta':None}
    need(len(a)==len(b),'COMPARISON_LENGTH')
    d=[x-y for x,y in zip(a,b)]
    return {'pearson':cor(a,b),'spearman':cor(rank(a),rank(b)), 'rmse':math.sqrt(mean([v*v for v in d])),'max_abs_delta':max(abs(x) for x in d)}

def targets(es,policy):
    ts=[(r['source'] if r['decision']=='EXACT' else '') if policy=='exact' else r[policy+'_target'] for r in es]
    ts=[t for t in ts if t]; need(len(ts)==len(set(ts)),'TARGET_COLLISION'); return ts

def score(z,ts):
    if len(ts)<5:return None
    return tuple(mean(v) for v in zip(*(z[t] for t in ts)))

def filter_fields(ds,x):
    isrna=ds=='GSE216907'
    return {'samples':str(len(x)),'zero_variance':str(int(all(v==x[0] for v in x))),
            'positive_samples':str(sum(v>0 for v in x)),
            'samples_TPM_ge1':str(sum(v>=1 for v in x)) if isrna else 'NA',
            'sensitivity_keep':str(int(sum(v>=1 for v in x)>=2)) if isrna else 'NA'}

def read_expression(p,ds,fa):
    z={}; observed=set(); use={}; isrna=ds=='GSE216907'
    with p.open(encoding='utf-8-sig',newline='') as f:
        reader=csv.reader(f,delimiter='\t'); header=next(reader); ids=header[1:]
        need(header[0]=='SYMBOL' and len(header)==len(set(header)) and len(ids)==(14 if isrna else 31),'MATRIX_HEADER_'+ds)
        for r in reader:
            need(len(r)==len(header) and r[0] and r[0] not in observed,'MATRIX_ROW_'+ds)
            g=r[0]; observed.add(g); x=tuple(float(v) for v in r[1:]); need(all(math.isfinite(v) for v in x),'MATRIX_NONFINITE_'+g)
            check=filter_fields(ds,x); need((ds,g) in fa,'MATRIX_GENE_NOT_IN_AUDIT_'+g)
            for k,v in check.items():need(v==fa[ds,g][k],'FEATURE_FILTER_PARITY_'+ds+'_'+g+'_'+k)
            z[g]=standardize(x,isrna);use[g]=check['sensitivity_keep']=='1'
    need(observed=={g for d,g in fa if d==ds},'FEATURE_NAMESPACE_'+ds)
    need(len(observed)==(34856 if isrna else 20003),'MATRIX_DIMENSIONS_'+ds)
    print('FEATURE_AUDIT_PARITY='+ds+' '+str(len(observed)),flush=True)
    return ids,z,use

def tsv(rr):
    need(bool(rr),'EMPTY_OUTPUT_TABLE')
    buf=io.StringIO(newline='');w=csv.DictWriter(buf,fieldnames=list(rr[0]),delimiter='\t',lineterminator='\n');w.writeheader()
    for r in rr:w.writerow({k:'NA' if v is None else v for k,v in r.items()})
    return buf.getvalue().encode()

def load_evidence(mapping,audit,qc,z5,z7):
    with checked_zip(mapping,'json') as m,checked_zip(audit,'json') as b,checked_zip(qc,'json') as q,checked_zip(z5,None) as a5,checked_zip(z7,None) as a7:
        mr=json.loads(member(m,'P146_C_Receipt.json')); br=json.loads(member(b,'P147_B_Receipt.json'))
        need(mr['status']=='PASS_P146_C_CONSERVATIVE_MAPPING_FREEZE' and br['status']=='PASS_P147_B_DIRECT_ABUNDANCE_EXPRESSION_AUDIT','PARENT_STATUS')
        need(br['mapping_sha256']==EXPECTED[MAPPING],'P147_B_MAPPING_PARENT')
        es=rows(member(m,'P146_C_Entry_Decisions.tsv')); need(len(es)==22300,'ENTRY_COUNT')
        g=defaultdict(list)
        for r in es:g[tuple(r[k] for k in KEY)].append(r)
        need(len(g)==252,'GROUP_COUNT')
        for k,v in g.items():
            v.sort(key=lambda x:int(x['rank']))
            need([int(x['rank']) for x in v]==list(range(1,len(v)+1)) and len(set(x['source'] for x in v))==len(v),'SOURCE_RANK_OR_DUPLICATE')
        fa=index(rows(member(b,'P147_B_Feature_Filter_Audit.tsv')),('dataset','gene')); need(len(fa)==54859,'FEATURE_AUDIT_CENSUS')
        pa=index(rows(member(b,'P147_B_Programme_Filter_Audit.tsv')),KEY+('policy',));need(len(pa)==756,'PROGRAMME_AUDIT_CENSUS')
        recovery=index(rows(member(m,'P146_C_Programme_Recovery.tsv')),KEY);need(set(recovery)==set(g),'RECOVERY_GROUPS')
        qcs=index(rows(member(q,'P145_QC3_A_Bulk_Sample_Scores.tsv')),KEY+('sample_id',));need(len(qcs)==3960,'QC_SCORE_ROWS')
        qs=index(rows(member(q,'P145_QC3_A_Signature_Robustness.tsv')),('scenario','family','programme'));need(len(qs)==88,'QC_SIGNATURE_ROWS')
        qgenes=rows(member(q,'P145_QC3_A_Sensitivity_Signatures.tsv'));need(len(qgenes)==8700,'QC_GENE_ROWS')
        ref=defaultdict(list)
        for r in qgenes:ref[(r['scenario'],r['family'],r['programme'])].append((int(r['rank']),r['gene']))
        for ds in MATRICES:
            for k,r in qs.items():
                key=(ds,)+k
                if r['status']=='PASS':
                    need(key in g and [(int(v['rank']),v['source']) for v in g[key]]==sorted(ref[k]),'QC_SIGNATURE_PARITY_'+str(key))
                else:need(key not in g and not ref[k],'FAILED_SIGNATURE_PRESENT')
        meta={}; frozen={}
        for ds in MATRICES:
            b5=index(rows(member(a5,f'A5_{ds}_normal_only_scores_wide.tsv')),('sample_id',))
            b7=index(rows(member(a7,f'A7_{ds}_normal_only_maturation_scores_wide.tsv')),('sample_id',))
            need(set(b5)==set(b7) and len(b5)==(14 if ds=='GSE216907' else 31),'ARCHIVE_SAMPLE_CENSUS')
            meta[ds]={}
            for (sid,),r in b5.items():
                u=b7[(sid,)]; labels=('disease_group_curated',) if ds=='GSE216907' else ('histology_group_curated','spermatogenic_failure_severity')
                need(all(r[k]==u[k] for k in labels),'ARCHIVE_METADATA_PARITY')
                need(abs(float(r['germ_cell'])-float(u['broad_normal_only_germ_cell']))<=TOL,'ARCHIVE_BROAD_GERM_PARITY')
                meta[ds][sid]={'dataset':ds,'sample_id':sid,'sample_short':r.get('sample_short','NA'),'disease_group_curated':r.get('disease_group_curated','NA'),'histology_group_curated':r.get('histology_group_curated','NA'),'spermatogenic_failure_severity':r.get('spermatogenic_failure_severity','NA')}
                for fam,programmes,rr in [('A5',A5,r),('A7',A7,u)]:
                    for t in programmes:frozen[ds,'baseline',fam,t,sid]=float(rr[t])
            counts=Counter((r['disease_group_curated'] if ds=='GSE216907' else r['histology_group_curated']) for r in meta[ds].values())
            expected={'non_obstructive_azoospermia':8,'obstructive_azoospermia':2,'varicocele':2,'commercial_normal_testis':2} if ds=='GSE216907' else {'control_full_spermatogenesis':4,'NOA_postmeiotic_arrest':11,'NOA_meiotic_arrest':7,'NOA_premeiotic_arrest':2,'NOA_Sertoli_cell_only_syndrome':7}
            need(counts==expected,'GROUP_COUNTS_'+ds)
    # Reconcile mapping audit against source labels, feature eligibility and frozen recovery.
    for k,es in g.items():
        ds=k[0]; r=recovery[k]; need(int(r['signature_entries'])==len(es),'SIGNATURE_ENTRY_COUNT')
        for p in POLICIES:
            ts=targets(es,p); f=[fa[ds,t] for t in ts]; rr=pa[k+(p,)]
            need(len(ts)==int(r[p+'_matches'])==int(rr['mapped_genes']) and len(es)==int(rr['selected_genes']),'RECOVERY_PARITY')
            need(sum(int(x['zero_variance']) for x in f)==int(rr['zero_variance_mapped']),'ZERO_VARIANCE_PARITY')
            if ds=='GSE216907':need(sum(int(x['sensitivity_keep']) for x in f)==int(rr['mapped_after_TPM_ge1_in_ge2_samples']),'FILTER_COUNT_PARITY')
    return g,fa,pa,qs,qcs,meta,frozen

def main():
    print('GATE=NOA_R2_P147_C\nMODE=INTEGRATED_PROJECTION_NO_INFERENCE',flush=True)
    need(R2.is_dir() and not R2.is_symlink(),'R2_DIRECTORY')
    need(not OUT.exists() and not OUT.is_symlink(),'OUTPUT_EXISTS')
    for p,h in EXPECTED.items():
        need(p.is_file() and not p.is_symlink() and digest(p)==h,'INPUT_HASH_'+p.name);print('AUTHENTICATED='+p.name,flush=True)
    groups,fa,pa,qs,qcs,meta,frozen=load_evidence(MAPPING,AUDIT,QC,Z5,Z7)
    print('MAPPING_FILTER_GROUPS=756/756_PASS',flush=True)
    matrices={ds:read_expression(p,ds,fa) for ds,p in MATRICES.items()}
    for ds,(ids,z,use) in matrices.items():need(set(ids)==set(meta[ds]),'SAMPLE_MATRIX_PARITY_'+ds)
    # Explicitly preserve the unavailable A7 programme rather than omit it.
    allgroups=dict(groups)
    for ds in MATRICES:
        for (sc,fam,pr),r in qs.items():
            if r['status']!='PASS':allgroups[ds,sc,fam,pr]=[]
    need(len(allgroups)==254,'PLANNED_GROUP_CENSUS')
    result={}; summaries={}; scores=[]
    for k,es in sorted(allgroups.items()):
        ds,sc,fam,pr=k; ids,z,use=matrices[ds]
        for p in POLICIES:
            ts=targets(es,p)
            for fl in ([NONE,FILTER] if ds=='GSE216907' else [NONE]):
                key=k+(p,fl); used=ts if fl==NONE else [t for t in ts if use[t]]
                if es:
                    rr=pa[k+(p,)]; n=int(rr['mapped_genes'] if fl==NONE else rr['mapped_after_TPM_ge1_in_ge2_samples']); need(len(used)==n,'FINAL_SCORE_FEATURE_COUNT')
                status='HOLD_REFERENCE_'+qs[sc,fam,pr]['status'] if not es else ('PASS' if len(used)>=5 else 'HOLD_FEWER_THAN_5_MATCHED_GENES')
                # Avoid a doubled HOLD prefix in the recorded reference status.
                if not es:status=qs[sc,fam,pr]['status']
                vals=score(z,used) if status=='PASS' else None
                result[key]=vals
                summaries[key]=dict(zip(KEY+('mapping_policy','expression_filter'),key),status=status,selected_genes=len(es),mapped_before_filter=len(ts),used_genes=len(used),zero_variance_used=sum(int(fa[ds,t]['zero_variance']) for t in used),used_targets='|'.join(used),sample_count=len(ids))
                for i,sid in enumerate(ids):scores.append(dict(zip(KEY+('mapping_policy','expression_filter'),key),sample_id=sid,score=None if vals is None else vals[i],status=status))
    need(len(result)==1143,'PROJECTION_PLAN_COUNT')
    # Exact-name replay of ALL original adult-normal QC scenarios, including the held one.
    replay=[]; replay_rows=0; held=0; maximum=0.0
    for (ds,sc,fam,pr),es in sorted(allgroups.items()):
        if fam not in ('A5','A7'):continue
        ids=matrices[ds][0]; new=result[ds,sc,fam,pr,'exact',NONE]
        old=[value(qcs[ds,sc,fam,pr,sid]['score']) for sid in ids]; replay_rows+=len(ids)
        if new is None:
            need(all(v is None for v in old),'EXACT_HOLD_REPLAY');err=None;held+=1
        else:
            need(all(v is not None for v in old),'EXACT_REPLAY_MISSING')
            err=max(abs(x-y) for x,y in zip(new,old));need(err<=TOL,'EXACT_QC_SCORE_REPLAY_'+str((ds,sc,fam,pr))+' '+str(err));maximum=max(maximum,err)
        if sc=='baseline':
            need(new is not None and all(abs(v-frozen[ds,sc,fam,pr,sid])<=TOL for sid,v in zip(ids,new)),'ORIGINAL_ARCHIVE_SCORE_REPLAY')
        replay.append(dict(dataset=ds,scenario=sc,family=fam,programme=pr,n_samples=len(ids),max_abs_delta=err,status='PASS_EXPECTED_HOLD' if new is None else 'PASS'))
    need(len(replay)==176 and held==2 and replay_rows==3960,'EXACT_REPLAY_CENSUS')
    print('ADULT_NORMAL_EXACT_REPLAY=174_NUMERIC_2_EXPECTED_HOLDS MAX_ABS_DELTA='+str(maximum),flush=True)
    print('ORIGINAL_A5_A7_ARCHIVE_SCORE_REPLAY=22/22_PASS',flush=True)
    comparisons=[]
    for key,a in sorted(result.items()):
        ds,sc,fam,pr,p,fl=key; row=dict(zip(KEY+('mapping_policy','expression_filter'),key),status=summaries[key]['status'])
        # Separate mapping, reference QC and expression-filter effects.
        for label,refkey in [('vs_original_exact',(ds,'baseline',fam,pr,'exact',NONE)),('vs_same_scenario_exact',(ds,sc,fam,pr,'exact',fl)),('vs_baseline_same_policy_filter',(ds,'baseline',fam,pr,p,fl)),('vs_same_scenario_unfiltered',(ds,sc,fam,pr,p,NONE))]:
            for metric,v in comparison(a,result[refkey]).items():row[label+'_'+metric]=v
        comparisons.append(row)
    statuses=Counter(x['status'] for x in summaries.values());need(statuses['PASS']==1130,'EVALUABLE_PROJECTION_COUNT')
    need(len(scores)==22479,'SAMPLE_SCORE_CENSUS')
    print('PROJECTION_STATUS='+json.dumps(dict(statuses)),flush=True)
    print('=== PRINCIPAL ADULT-NORMAL PROJECTION COMPARISONS ===')
    for r in comparisons:
        if r['family'] in ('A5','A7') and r['mapping_policy']=='primary' and ((r['scenario']=='baseline' and r['expression_filter']==NONE) or (r['scenario']=='primary_singlet_mt_lt_20' and r['expression_filter']==NONE) or (r['scenario']=='baseline' and r['expression_filter']==FILTER)):
            print('\t'.join(str(r[k]) for k in (*KEY,'mapping_policy','expression_filter','vs_original_exact_pearson','vs_original_exact_rmse','vs_baseline_same_policy_filter_pearson','vs_same_scenario_unfiltered_pearson')))
    receipt={'status':'PASS_P147_C_INTEGRATED_HARMONIZED_PROJECTION','input_sha256':{str(p.relative_to(ROOT)):h for p,h in EXPECTED.items()},'python':sys.version,'group_count_including_holds':len(allgroups),'planned_projections':len(result),'projection_status_counts':dict(statuses),'sample_score_rows':len(scores),'exact_qc_replay':{'numeric_groups':174,'expected_hold_groups':2,'sample_rows':replay_rows,'max_abs_delta':maximum,'tolerance':TOL,'original_A5_A7_archived_groups':22},'primary_policy':'baseline adult-normal A5/A7, conservative mappings, no explicit low-expression filter','qc_sensitivity':'same mapping policy applied to all seven alternate reference-cell scenarios','extended_policy':'sensitivity only; no unresolved mappings introduced','rna_filter':FILTER+'; separate sensitivity, never applied to GSE45885','score':'mean of gene-wise sample-SD standardized values; log2(TPM+1) for RNA, existing log-scale array; constant rows zero; minimum five matched genes','historical_scores':'recomputed descriptively from frozen historical signatures; original historical numeric score file not independently replayed here; no tier classifications','inference':'not run; P147_D pending','microarray_caveat':'original probe-collapsed matrix preserved; existing exact-match rows may contain multi-gene probes','new_signature_derivations':0,'new_doublet_models':0,'frozen_submission_files_modified':0}
    outputs={'P147_C_Projection_Recovery.tsv':tsv(list(summaries.values())), 'P147_C_Sample_Scores.tsv':tsv(scores),'P147_C_Projection_Comparisons.tsv':tsv(comparisons),'P147_C_Exact_Adult_Normal_Replay.tsv':tsv(replay),'P147_C_Sample_Metadata.tsv':tsv([r for ds in meta.values() for r in ds.values()]),'P147_C_Receipt.json':(json.dumps(receipt,indent=2)+'\n').encode()}
    manifest=[{'member':n,'bytes':len(b),'sha256':sha256(b).hexdigest()} for n,b in outputs.items()]
    with ZipFile(OUT,'x',compression=ZIP_DEFLATED) as z:
        for n,b in outputs.items():z.writestr(n,b)
        z.writestr('Evidence_manifest.json',json.dumps(manifest,indent=2)+'\n')
    with checked_zip(OUT,'json') as z:need(len(z.namelist())==7,'OUTPUT_ARCHIVE_COUNT')
    print('NEW_SIGNATURE_DERIVATIONS=0\nNEW_DOUBLET_MODELS=0\nNEW_INFERENCE_RUNS=0\nFROZEN_SUBMISSION_FILES_MODIFIED=0')
    print('ZIP_BYTES='+str(OUT.stat().st_size)+'\nZIP_SHA256='+digest(OUT)+'\nUPLOAD_FILE='+str(OUT))
    print(receipt['status'].join(['FINAL_STATUS=','']))

def self_test():
    x=standardize([1.,2.,3.],False);need(x==(-1.,0.,1.),'SELF_Z')
    need(standardize([4.,4.,4.],False)==(0.,0.,0.),'SELF_CONSTANT')
    need(standardize([0.,1.,3.],True)==(-1.,0.,1.),'SELF_LOG')
    need(rank([4,1,1,2])==[4.,1.5,1.5,3.],'SELF_TIE_RANK')
    need(abs(comparison([1,2,3],[2,4,6])['pearson']-1)<TOL,'SELF_COR')
    need(comparison(None,[1,2])['pearson'] is None,'SELF_HOLD')
    z={str(i):x for i in range(5)};need(score(z,list(z))==x and score(z,list(z)[:4]) is None,'SELF_MINIMUM_MATCH')
    need(filter_fields('GSE216907',[0,1,1])['sensitivity_keep']=='1' and filter_fields('GSE216907',[0,1,0])['sensitivity_keep']=='0','SELF_FILTER')
    e=[{'source':'A','decision':'EXACT','primary_target':'A','extended_target':'A'},{'source':'B','decision':'PRIMARY_CORROBORATED','primary_target':'C','extended_target':'C'},{'source':'D','decision':'EXTENDED_HGNC_ONLY','primary_target':'','extended_target':'E'}]
    need(targets(e,'exact')==['A'] and targets(e,'primary')==['A','C'] and targets(e,'extended')==['A','C','E'],'SELF_POLICY')
    print('SELF_TEST=PASS')

if __name__ == '__main__':
    import argparse
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--self-test', action='store_true')
    parser.add_argument('--output', type=Path)
    args = parser.parse_args()
    if args.self_test:
        self_test()
    else:
        if args.output is None:
            parser.error('--output is required')
        OUT = args.output.resolve()
        main()
