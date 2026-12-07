#!/usr/bin/env python3
"""Bounded R2 nomenclature mapping; exact matches preserved, no score calculation."""
import csv, gzip, hashlib, io, json, re, sys, xml.etree.ElementTree as ET
from collections import Counter, defaultdict
from pathlib import Path
from zipfile import ZipFile, ZIP_DEFLATED
ROOT=Path(__import__("os").environ.get("NOA_PROJECT_ROOT", str(Path.cwd())))
R2=ROOT/'revision/PLOS_R2_20261203'
OUT=R2/'P146_C_Conservative_Mapping_20261203.zip'
PARENT=R2/'P146_A_R1_Annotation_Completion_20261203.zip'
A=R2/'P144_A_Comprehensive_Identifier_Evidence_20261203/P144_A_Entry_Evidence.tsv'
B=R2/'P144_B2_HGNC_Identity_Screen_20261203/P144_B2_Unmatched_Identity_Evidence.tsv'
H=B.parent/'HGNC_complete_set.tsv'
Q=R2/'P145_QC3_A_Signature_Robustness_20261203/P145_QC3_A_Sensitivity_Signatures.tsv'
RAW=ROOT/'data/raw/GSE149512/extracted/GSM4504181_LZ002matrix.csv.gz'
M={
'GSE216907':ROOT/'data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv',
'GSE45885':ROOT/'data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv'}
TX=ROOT/'results/qc/GSE216907/GSE216907_transcript_to_gene_symbol_mapping_gencode_v39.tsv'
SER=ROOT/'data/raw/GSE45885/GSE45885_series_matrix.txt.gz'
GTF=ROOT/'data/external_gene_sets/gencode/gencode.v39.annotation.gtf.gz'
PLATFORM=ROOT/'data/raw/GSE45885/platform/GPL6244_platform_table.tsv'
HEX={PARENT:'18eb8fd2ede3df5466267d3e3f78172ec11878eb01e8e17c74c964a9140fd112',A:'fe71d16b044c0aa830e3a2662d1661b1bbe904c292309c3d436dc09b84960793',B:'fdf923d22fa9977542187a7e4203c817a02d0ffc54fd1ae1cb366322b6d217f2',H:'93072525b78fe9af096a1ce20faf94aaa2f82344ee45bf690bd7111cf8937d6f',Q:'f35af4f3c053638cfbde817e0ec5290964297abdbee1977d87c70917f73ec04b',RAW:'fb222eef2c7d46fc21306c020758fb9dd90b57dbc7d75f58de6702e89336cafc',M['GSE216907']:'5b8de22cfff2c72d11246b0626756fbf4124ab9f395e499e18d810a85c31111f',M['GSE45885']:'b7d45ad57eb1b73a648d36b6fd90c93324e30582968eafd8d353d061451b8ec7',GTF:'bcb44a66c1cf567c8ebc941a12d3fe9565710d8aee10b0833a6f5b47d63c5c3a'}
csv.field_size_limit(sys.maxsize)
def need(ok,msg):
    if not ok: raise SystemExit('STOP_'+msg)
def sha(b): return hashlib.sha256(b).hexdigest()
def digest(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1048576),b''):h.update(b)
    return h.hexdigest()
def check(p,h=None):
    need(p.is_file() and not p.is_symlink() and p.stat().st_size>0,'INPUT_'+str(p))
    v=digest(p); need(h is None or h==v,'HASH_'+p.name); return v
def rows(p):
    with p.open(encoding='utf-8-sig',newline='') as f:return list(csv.DictReader(f,delimiter='\t'))
def textrows(b):return list(csv.DictReader(io.StringIO(b.decode('utf-8-sig')),delimiter='\t'))
def tsv(rs):
    need(bool(rs),'EMPTY_TABLE'); f=io.StringIO(newline=''); w=csv.DictWriter(f,fieldnames=list(rs[0]),delimiter='\t',lineterminator='\n'); w.writeheader(); w.writerows(rs); return f.getvalue().encode()
def unpack(v):return [x.strip() for x in (v or '').split('|') if x.strip()]
def join(v):return '|'.join(sorted(set(v)))
def stripver(v):return re.sub(r'\.[0-9]+$','',v)
def norm(v):return v.replace('-','.')
def lookup(idx,g):
    s=set(idx.get(g,())); m=re.fullmatch(r'(ENSG[0-9]+)\.[0-9]+',g)
    if m:s.update(idx.get(m[1],()))
    return s
def valid(v):return v not in ('','NA','na','---',None)
def symbols(v):return [x.strip() for x in re.split(r'///|//|;',v or '') if valid(x.strip())]
def matrix(p,n):
    with p.open(encoding='utf-8-sig',newline='') as f:
        it=csv.reader(f,delimiter='\t'); head=next(it); need(head[0]=='SYMBOL','MATRIX_HEADER'); ss=[]
        for r in it:
            need(len(r)==len(head) and r[0],'MATRIX_ROW'); ss.append(r[0])
    need(len(ss)==len(set(ss))==n,'MATRIX_NAMESPACE');return set(ss)
def archive_manifest(z):
    need(z.testzip() is None,'ARCHIVE_CRC'); m=json.loads(z.read('Evidence_manifest.json'))
    need({r['member'] for r in m}==set(z.namelist())-{'Evidence_manifest.json'},'ARCHIVE_MEMBERS')
    for r in m:
        b=z.read(r['member']); need(len(b)==r['bytes'] and sha(b)==r['sha256'],'ARCHIVE_HASH')
    return m

def author_index(blob):
    ns='{http://schemas.openxmlformats.org/spreadsheetml/2006/main}'
    with ZipFile(io.BytesIO(blob)) as z:
        strings=[''.join(t.text or '' for t in e.iter(ns+'t')) for e in ET.fromstring(z.read('xl/sharedStrings.xml'))]
        sheet=ET.fromstring(z.read('xl/worksheets/sheet1.xml'))
    idx=defaultdict(list); count=0
    for row in sheet.iter(ns+'row'):
        n=int(row.attrib['r']); vals={}
        for cell in row.iter(ns+'c'):
            col=re.match('[A-Z]+',cell.attrib['r']).group(); v=cell.findtext(ns+'v')
            if cell.get('t')=='s' and v is not None:vals[col]=strings[int(v)]
            elif cell.get('t')=='inlineStr':vals[col]=''.join(x.text or '' for x in cell.iter(ns+'t'))
        if n==1:
            need(vals.get('A')=='gene_name' and vals.get('E')=='gene_description','AUTHOR_SCHEMA');continue
        count+=1; name=vals.get('A',''); desc=vals.get('E','')
        # Numeric/date cells and placeholder values are not reconstructed as genes.
        if name and name!='-//-':idx[norm(name)].append((n,name,desc))
    need(count==33694,'AUTHOR_ROW_CENSUS');return idx

def gencode_index(blob):
    idx=defaultdict(list)
    for l in blob.decode().splitlines():
        if l.startswith('#'):continue
        f=l.split('\t');need(len(f)==9 and f[2]=='gene','GTF_GENE_RECORD'); a=dict(re.findall(r'(\w+) "([^"]+)"',f[8]));idx[a['gene_name']].append((a['gene_id'],a.get('hgnc_id','')))
    need(len(idx)==60286 and sum(map(len,idx.values()))==61533,'GENCODE_CENSUS');return idx

def platform_index(blob,probe_ids=None):
    # Reproduce script 31 first-symbol and deterministic duplicate-ID selection.
    allrows=textrows(blob);need(len(allrows)==33297,'GPL_ROW_CENSUS')
    d=defaultdict(list)
    for r in allrows:
        sy=symbols(r['Gene symbol']);ids=symbols(r['Gene ID']);pid=r['ID']
        if sy and valid(pid) and (probe_ids is None or pid in probe_ids): d[pid].append((sy[0],tuple(sy),tuple(ids)))
    out=defaultdict(list)
    for pid,rs in d.items():
        first=min(x[0] for x in rs)
        for s,sy,ids in rs:
            if s==first:out[s].append((pid,sy,ids))
    return out

def probe_names(path):
    ids=[]; inside=False; done=False; head=None
    with gzip.open(path,'rt',encoding='utf-8-sig',newline='') as f:
        for l in f:
            if l.strip()=='!series_matrix_table_begin':inside=True;continue
            if l.strip()=='!series_matrix_table_end':done=True;break
            if inside:
                r=next(csv.reader([l],delimiter='\t'))
                if head is None:head=r;need(head[0]=='ID_REF' and len(head)==32,'SERIES_HEADER')
                else:need(len(r)==len(head),'SERIES_ROW');ids.append(r[0])
    need(done and len(ids)==len(set(ids)) and len(ids)>20003,'SERIES_PROBES');return set(ids)

def main():
    print('GATE=NOA_R2_P146_C',flush=True);print('MODE=CONSERVATIVE_NOMENCLATURE_FREEZE_NO_SCORING',flush=True)
    need(R2.is_dir() and not OUT.exists() and not OUT.is_symlink(),'OUTPUT_EXISTS_OR_R2_MISSING')
    hashes={str(p):check(p,h) for p,h in HEX.items()}
    with ZipFile(PARENT) as z:
        archive_manifest(z)
        author=z.read('recovery/author_human_gene_annotation.xlsx');need(hashlib.sha1(('blob '+str(len(author))+'\0').encode()+author).hexdigest()=='0a69b401ee92f5ab13c436926eaada46891c1120','AUTHOR_BLOB')
        with ZipFile(io.BytesIO(z.read('parent/P146_A_Bounded_Annotation_Evidence_20261203.zip'))) as p:
            manifest=archive_manifest(p);gtf=p.read('annotation/01_gencode.v39.annotation.gtf.gz.metadata.txt');plat=p.read('platform/GPL6244_platform_table.tsv')
    hashes[str(PLATFORM)]=check(PLATFORM,sha(plat))
    hashes[str(TX)]=check(TX);hashes[str(SER)]=check(SER)
    print('PARENT_AND_INPUT_HASHES=PASS',flush=True)
    ai=author_index(author);gi=gencode_index(gtf)
    ms={d:matrix(p,34856 if d=='GSE216907' else 20003) for d,p in M.items()}
    # Confirm actual expressed-probe lineage; no new matrix or probe aggregation.
    pi=platform_index(plat,probe_names(SER));need(set(pi)==ms['GSE45885'],'GPL_EXPRESSED_NAMESPACE_PARITY')
    tx=defaultdict(set);tr=rows(TX);need(tr and {'target_id','gene_name','ENSEMBLGENE','gene_id_versioned'}<=set(tr[0]),'TX_MAPPING_SCHEMA')
    need(len({r['target_id'] for r in tr})==len(tr),'TX_DUPLICATE_IDS')
    for r in tr:
        if valid(r['gene_name']):tx[r['gene_name']].add(r['ENSEMBLGENE'])
    need(set(tx)==ms['GSE216907'],'TX_MAPPING_NAMESPACE_PARITY')
    print('ACTUAL_PLATFORM_NAMESPACES=PASS',flush=True)
    # HGNC aliases, previous symbols, current approved IDs; source-only dot equivalence.
    di=defaultdict(set);si=defaultdict(set);hg={}
    for r in rows(H):
        if r['status']!='Approved':continue
        hid=r['hgnc_id'];need(hid not in hg,'HGNC_DUPLICATE');hg[hid]=r
        for s in [r['symbol']]+unpack(r['alias_symbol'])+unpack(r['prev_symbol']):
            di[s].add(hid);si[s].add(hid);si[norm(s)].add(hid)
        for s in unpack(r['ensembl_gene_id']):di[s].add(hid);si[s].add(hid)
    need(len(hg)==45585 and 'entrez_id' in next(iter(hg.values())),'HGNC_SCHEMA')
    with gzip.open(RAW,'rt',encoding='utf-8-sig',newline='') as f:
        need(len(next(csv.reader([f.readline()])))==5435,'RAW_HEADER'); ref=[next(csv.reader([l.split(',',1)[0]]))[0] for l in f]
    need(len(ref)==len(set(ref))==44453,'RAW_NAMESPACE');ref=set(ref)
    ri=defaultdict(set);ti={}
    for g in ref:
        for hid in lookup(si,g):ri[hid].add(g)
    for ds,ss in ms.items():
        ti[ds]=defaultdict(set)
        for g in ss:
            for hid in lookup(di,g):ti[ds][hid].add(g)
    base=rows(A); old=rows(B); qc=rows(Q)
    need(len(base)==7100 and len(old)==1432 and len(qc)==8700,'ENTRY_CENSUS')
    entries=[dict(dataset=x['dataset'],scenario='baseline',family=x['family'],programme=x['signature'],rank=x['entry_order'],source=x['submitted_gene']) for x in base]
    need(all((e['source'] in ms[e['dataset']])==(x['exact_match']=='1') for e,x in zip(entries,base)),'BASELINE_EXACT_PARITY')
    qkeys={(x['family'],x['programme'],x['rank'],x['gene']) for x in qc if x['scenario']=='baseline'}
    need(qkeys=={(e['family'],e['programme'],e['rank'],e['source']) for e in entries if e['family'] in ('A5','A7')},'QC_BASELINE_MEMBERSHIP')
    for x in qc:
        if x['scenario']=='baseline':continue
        for ds in ms:entries.append(dict(dataset=ds,scenario=x['scenario'],family=x['family'],programme=x['programme'],rank=x['rank'],source=x['gene']))
    need(len(entries)==22300,'COMBINED_ENTRY_CENSUS')
    group=lambda e:(e['dataset'],e['scenario'],e['family'],e['programme'])
    sg=defaultdict(set);sids=defaultdict(Counter)
    for e in entries:
        k=group(e);g=e['source'];need(g not in sg[k],'DUPLICATE_SIGNATURE_LABEL');sg[k].add(g)
        for hid in lookup(si,g):sids[k][hid]+=1
    oldidx={(x['dataset'],x['family'],x['signature'],x['entry_order'],x['submitted_gene']):x for x in old}
    candidates=Counter(); detailed=[]; ev={}
    for e in entries:
        ds,scenario,fam,prog,rank,g=(e[k] for k in ('dataset','scenario','family','programme','rank','source')); k=group(e)
        status='EXACT'; hid=''; target=''; aev=''; pev=''; screen='EXACT'; extended=''; source_author_rows=0; source_author_hgnc=''; source_author_entrez=''
        if g in ms[ds]:target=g; primary=g; extended=g
        else:
            primary='';ids=lookup(si,g);hits=sorted({t for h in ids for t in ti[ds].get(h,())})
            ar=ai[norm(g)]; source_author_rows=len(ar)
            source_author_hgnc=join(v for _,_,desc in ar for v in re.findall(r'HGNC:\d+',desc))
            source_author_entrez=join(v for _,_,desc in ar for v in re.findall(r'Source:NCBI gene;Acc:(\d+)',desc))
            hid=next(iter(ids)) if len(ids)==1 else '';target=hits[0] if len(hits)==1 else ''
            screen='HOLD_NO_HGNC_SOURCE_ID'
            if g not in ref:screen='HOLD_SOURCE_NOT_IN_INSPECTED_RAW_SAMPLE'
            elif len(ids)>1:screen='HOLD_MULTIPLE_HGNC_SOURCE_IDS'
            elif len(ids)==1:
                if ri[hid]!={g}:screen='HOLD_REFERENCE_ID_COLLISION'
                elif sids[k][hid]>1:screen='HOLD_SIGNATURE_ID_COLLISION'
                elif not hits:screen='NO_TARGET_MATCH_IN_HGNC_SCREEN'
                elif len(hits)>1:screen='HOLD_MULTIPLE_TARGET_ROWS'
                elif lookup(di,target)!={hid}:screen='HOLD_TARGET_ID_AMBIGUITY'
                elif target in sg[k]:screen='HOLD_TARGET_ALREADY_IN_SIGNATURE'
                else:screen='UNAMBIGUOUS_SYMBOL_LEVEL_CANDIDATE'
            if scenario=='baseline':
                o=oldidx[(ds,fam,prog,rank,g)];need(o['status']==screen and o['hgnc_ids']==join(ids) and o['candidate_matrix_labels']==join(hits),'B2_BASELINE_SCREEN_PARITY')
            status=screen
            if screen=='UNAMBIGUOUS_SYMBOL_LEVEL_CANDIDATE':
                ar=ai[norm(g)]; ah={v for _,_,desc in ar for v in re.findall(r'HGNC:\d+',desc)}; an={v for _,_,desc in ar for v in re.findall(r'Source:NCBI gene;Acc:(\d+)',desc)}
                aev='; '.join(str(n)+':'+name+':'+desc for n,name,desc in ar)
                # Historical source evidence must be unique, with no conflicting accession.
                entrez=set(unpack(hg[hid].get('entrez_id','')))
                contradiction=(bool(ah) and ah!={hid}) or (bool(an) and an!=entrez)
                corroborated=len(ar)==1 and not contradiction and (ah=={hid} or (not ah and g==norm(target) and g!=target and ar[0][1]==target))
                if ds=='GSE216907':
                    gr=gi.get(target,[]);pev=join(a+':'+b for a,b in gr)+'; transcript_loci='+join(tx.get(target,set()))
                    target_ok=len(gr)==1 and gr[0][1]==hid and tx.get(target)=={stripver(gr[0][0])}
                else:
                    pr=pi.get(target,[]);pev='; '.join(pid+':'+','.join(sy)+':'+','.join(eid) for pid,sy,eid in pr)
                    target_ok=bool(pr) and len(entrez)==1 and all(sy==(target,) and set(eid)==entrez and len(eid)==1 for _,sy,eid in pr)
                if contradiction or len(ar)>1:status='HOLD_AUTHOR_ID_CONFLICT_OR_MULTIPLICITY'
                elif not target_ok:status='HOLD_PLATFORM_LOCUS_OR_PROBE_AMBIGUITY'
                elif corroborated:status='PRIMARY_CORROBORATED';primary=target;extended=target
                else:status='EXTENDED_HGNC_ONLY';extended=target
                if scenario=='baseline':candidates[(ds,g,target)]+=1
                ek=(ds,g,target); rec=dict(dataset=ds,source_label=g,target_label=target,hgnc_id=hid,approved_symbol=hg[hid]['symbol'],entrez_id=join(entrez),author_rows=len(ar),author_evidence=aev,platform_evidence=pev,decision=status)
                if ek in ev:need(ev[ek]==rec,'PAIR_DECISION_INCONSISTENT')
                else:ev[ek]=rec
        detailed.append(dict(**e,screen=screen,hgnc_id=hid,candidate_target=target,author_annotation_rows=source_author_rows,author_hgnc_ids=source_author_hgnc,author_entrez_ids=source_author_entrez,decision=status,primary_target=primary,extended_target=extended))
    need(len(candidates)==80 and sum(candidates.values())==145,'B2_CANDIDATE_PARITY')
    need(sum(r['scenario']=='baseline' and r['screen']=='EXACT' for r in detailed)==5668,'BASELINE_EXACT_COUNT')
    print('BASELINE_HGNC_SCREEN_PARITY=145_OBSERVATIONS_80_PAIRS',flush=True)
    groups=defaultdict(list)
    for r in detailed:groups[group(r)].append(r)
    summ=[]
    for k,rr in sorted(groups.items()):
        pr=[r['primary_target'] for r in rr if r['primary_target']];ex=[r['extended_target'] for r in rr if r['extended_target']]
        need(len(pr)==len(set(pr)) and len(ex)==len(set(ex)),'FINAL_SIGNATURE_TARGET_COLLISION')
        counts=Counter(r['decision'] for r in rr)
        summ.append(dict(zip(('dataset','scenario','family','programme'),k),signature_entries=len(rr),exact_matches=counts['EXACT'],primary_matches=len(pr),extended_matches=len(ex),unresolved_primary=len(rr)-len(pr),unresolved_extended=len(rr)-len(ex)))
    need(len(summ)==252,'PROGRAMME_CENSUS')
    # Extended results are sensitivity-only. Baseline exact labels are never rewritten.
    pairs=[]
    for k,v in sorted(ev.items()):
        v=dict(v,baseline_candidate_observations=candidates[k]);pairs.append(v)
    baseline_counts=Counter(r['decision'] for r in detailed if r['scenario']=='baseline')
    for k,v in sorted(baseline_counts.items()): print('BASELINE_DISPOSITION',k,v,sep='\t')
    for ds in ms:
        for f in ('historical_major','historical_refined','A5','A7'):
            ss=[r for r in summ if r['dataset']==ds and r['scenario']=='baseline' and r['family']==f];print('RECOVERY',ds,f,sum(r['exact_matches'] for r in ss),sum(r['primary_matches'] for r in ss),sum(r['extended_matches'] for r in ss),sep='\t')
    payload={'P146_C_Entry_Decisions.tsv':tsv(detailed),'P146_C_Pair_Evidence.tsv':tsv(pairs),'P146_C_Programme_Recovery.tsv':tsv(summ)}
    receipt=dict(status='PASS_P146_C_CONSERVATIVE_MAPPING_FREEZE',input_sha256=hashes,baseline_dispositions=dict(baseline_counts),entries=len(detailed),programme_rows=len(summ),candidate_pairs=len(pairs),baseline_candidate_pairs=len(candidates),primary_rule='historical author HGNC agreement or unique formatting restoration; unique actual target locus/probe identity; no reference or signature collision',extended_rule='HGNC-only source identity with unambiguous target provenance; sensitivity only',exact_rows_preserved=True,scientific_reruns=0,frozen_submission_files_modified=0,caveat='Operational nomenclature mapping, not original per-feature stable-ID authentication; unresolved labels retained. GPL original first-symbol matrix unchanged; mixed-probe candidates held. No transcript abundance completeness claim.')
    payload['P146_C_Receipt.json']=(json.dumps(receipt,indent=2)+'\n').encode();manifest=[dict(member=n,bytes=len(b),sha256=sha(b)) for n,b in payload.items()]
    with ZipFile(OUT,'x',ZIP_DEFLATED) as z:
        for n,b in payload.items():z.writestr(n,b)
        z.writestr('Evidence_manifest.json',json.dumps(manifest,indent=2)+'\n')
    with ZipFile(OUT) as z:archive_manifest(z)
    print('ZIP_BYTES='+str(OUT.stat().st_size));print('ZIP_SHA256='+digest(OUT));print('UPLOAD_FILE='+str(OUT));print('FINAL_STATUS=PASS_P146_C_CONSERVATIVE_MAPPING_FREEZE')
if __name__=='__main__':main()
