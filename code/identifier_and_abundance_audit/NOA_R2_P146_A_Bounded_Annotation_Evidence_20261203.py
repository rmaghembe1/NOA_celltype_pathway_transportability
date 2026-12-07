#!/usr/bin/env python3
"""Bounded annotation evidence acquisition; no mapping approvals or expression analysis."""
from pathlib import Path
from hashlib import sha256, sha1
from urllib.request import Request, urlopen
from urllib.parse import quote, urlparse
from zipfile import ZipFile, ZIP_DEFLATED
import gzip, io, json, re

ROOT = Path(__import__("os").environ.get("NOA_PROJECT_ROOT", str(Path.cwd())))
R2 = ROOT / 'revision/PLOS_R2_20261203'
OUT = R2 / 'P146_A_Bounded_Annotation_Evidence_20261203.zip'
REPO = 'zlyingithub/17-testis-single-cell-R-github-data'
LIMIT = 25 * 1024**2


def need(ok, msg):
    if not ok:
        raise SystemExit('STOP_' + msg)


def digest(p):
    h = sha256()
    with p.open('rb') as f:
        for block in iter(lambda: f.read(1048576), b''):
            h.update(block)
    return h.hexdigest()


def authenticate(rel, expected):
    p = R2 / rel
    need(p.is_file() and not p.is_symlink(), 'PARENT_MISSING_' + p.name)
    need(digest(p) == expected, 'PARENT_HASH_' + p.name)
    print('AUTHENTICATED=' + p.name, flush=True)
    return p


def fetch(url, limit):
    need(urlparse(url).scheme == 'https' and urlparse(url).hostname in
         {'api.github.com', 'raw.githubusercontent.com'}, 'UNEXPECTED_PUBLIC_HOST')
    req = Request(url, headers={'User-Agent': 'NOA-R2-annotation-evidence',
                               'Accept': 'application/json' if 'api.github.com' in url else '*/*'})
    with urlopen(req, timeout=60) as r:
        if urlparse(r.geturl()).hostname not in {'api.github.com', 'raw.githubusercontent.com'}:
            raise ValueError('Unexpected redirect host')
        data = r.read(limit + 1)
        if not data or len(data) > limit:
            raise ValueError('Empty or oversized response')
        return data, {'url':url, 'final_url':r.geturl(),
                      'etag':r.headers.get('ETag'), 'last_modified':r.headers.get('Last-Modified')}


def main():
    print('GATE=NOA_R2_P146_A', flush=True)
    print('MODE=BOUNDED_ANNOTATION_EVIDENCE_NO_SCORING', flush=True)
    need(R2.is_dir() and not R2.is_symlink(), 'R2_INVALID')
    need(not OUT.exists() and not OUT.is_symlink(), 'OUTPUT_EXISTS')
    cluster = authenticate('P145_QC3_D_Cluster_Dominance_And_QC.tsv',
                           'cbd90fc18c35caf0925a0ba29fbb7fec16681f1c9a04ce6e89216779f0e11f98')
    b2 = 'P144_B2_HGNC_Identity_Screen_20261203/'
    authenticate(b2+'P144_B2_Unmatched_Identity_Evidence.tsv',
                 'fdf923d22fa9977542187a7e4203c817a02d0ffc54fd1ae1cb366322b6d217f2')
    authenticate(b2+'P144_B2_Receipt.json',
                 '3c651acc140a3d32511c48e39d8eee2876f6817fe64c8aea0ba55ce2d9fe815b')
    authenticate(b2+'HGNC_complete_set.tsv',
                 '93072525b78fe9af096a1ce20faf94aaa2f82344ee45bf690bd7111cf8937d6f')
    p27 = ROOT/'scripts/27_GSE216907_transcript_to_gene_matrices_gencode.R'
    need(p27.is_file() and not p27.is_symlink(), 'SCRIPT27_MISSING')
    scripts = [p27] + sorted(p for p in (ROOT/'scripts').glob('*GSE45885*.R') if p.is_file() and not p.is_symlink())
    need(len(scripts) <= 20, 'SCRIPT_SCOPE_EXCEEDED')
    plat = ROOT/'data/raw/GSE45885/platform'
    platform = [plat/'GPL6244.annot.gz', plat/'GPL6244_platform_table.tsv']
    for p in platform:
        need(p.is_file() and not p.is_symlink() and 0 < p.stat().st_size <= 50*1024**2,
             'PLATFORM_INPUT_INVALID_' + p.name)
    manifest = []
    source_status = []
    staged = {}
    def add_file(p, name):
        need(name not in staged, 'DUPLICATE_MEMBER')
        staged[name] = p
        manifest.append({'member':name,'bytes':p.stat().st_size,'sha256':digest(p),'source':str(p)})
    def add_data(name, data, source):
        need(name not in staged, 'DUPLICATE_MEMBER')
        staged[name] = data
        manifest.append({'member':name,'bytes':len(data),'sha256':sha256(data).hexdigest(),'source':source})
    add_file(cluster, 'qc/'+cluster.name)
    for p in scripts:
        add_file(p, 'code/'+p.name)
        print('SOURCE_CODE='+p.name)
    for p in platform:
        add_file(p,'platform/'+p.name)
        print('PLATFORM_SOURCE='+p.name)
    # Limit the local search to dataset annotation/reference directories and explicit file literals.
    roots = [ROOT/x for x in ('data/raw/GSE216907','data/processed/GSE216907',
             'data/reference','data/references','data/annotation','data/annotations',
             'reference','references','annotation','annotations')]
    code = p27.read_text(encoding='utf-8',errors='replace')
    pattern = re.compile(r'(gencode|tx2gene|transcript.to.gene|transcript_gene)',re.I)
    suffix = re.compile(r'\.(?:gtf|gff3?|fa|fasta|fna|tsv|csv|txt|rds)(?:\.gz)?$',re.I)
    candidates = set()
    for literal in re.findall(r'''["']([^"'\r\n]+)["']''',code):
        if suffix.search(literal) and pattern.search(literal):
            p = Path(literal)
            if not p.is_absolute(): p = ROOT/p
            if p.is_file() and not p.is_symlink() and p.resolve().is_relative_to(ROOT.resolve()) and not re.search(r"matrix|scores|overlap|contrast|coverage",p.name,re.I):
                candidates.add(p)
    scanned = 0
    for root in roots:
        if not root.is_dir() or root.is_symlink(): continue
        for p in root.rglob('*'):
            scanned += 1
            need(scanned <= 20000, 'LOCAL_ANNOTATION_SCOPE_EXCEEDED')
            if not p.is_file() or p.is_symlink(): continue
            if not p.resolve().is_relative_to(ROOT.resolve()): continue
            if pattern.search(p.name) and suffix.search(p.name) and not re.search(r'matrix|scores|overlap|contrast|coverage',p.name,re.I):
                candidates.add(p)
    need(len(candidates) <= 30, 'ANNOTATION_CANDIDATE_SCOPE_EXCEEDED')
    inventory = []
    for i,p in enumerate(sorted(candidates),1):
        name = p.name
        size = p.stat().st_size
        inv={'path':str(p),'bytes':size,'sha256':None,'evidence_member':None}
        # Capture annotation metadata, not sequence or sample expression matrices.
        if re.search(r'\.(gtf|gff3?|fa|fasta|fna)(\.gz)?$',name,re.I):
            op = gzip.open if name.endswith('.gz') else open
            is_fasta = bool(re.search(r'\.(fa|fasta|fna)(\.gz)?$',name,re.I))
            content = io.StringIO()
            with op(p,'rt',encoding='utf-8',errors='strict') as f:
                for line in f:
                    if is_fasta:
                        if line.startswith('>'): content.write(line)
                    elif line.startswith('#') or (len(line.split('\t',3)) >= 3 and line.split('\t',3)[2]=='gene'):
                        content.write(line)
            data=content.getvalue().encode()
            need(len(data) <= 150*1024**2 and len(data)>0, 'ANNOTATION_METADATA_SIZE')
            member=f'annotation/{i:02d}_{name}.metadata.txt'
            inv['sha256']=digest(p); inv['evidence_member']=member
            add_data(member,data,str(p)+' (metadata only)')
        elif 0<size<=LIMIT and not re.search(r'\.rds(\.gz)?$',name,re.I):
            # Tables must actually be annotation maps, not expression files; capture header for review.
            op = gzip.open if name.endswith('.gz') else open
            with op(p,'rt',encoding='utf-8',errors='replace') as f: header=f.readline(4096)
            inv['header']=header.strip()
            if re.search(r'transcript|gene_id|gene_name|ensembl|ENST|ENSG',header,re.I) and not re.search(r'GSM[0-9]+|SRR[0-9]+|sample_[0-9]+',header,re.I):
                member=f'annotation/{i:02d}_{name}'
                add_file(p,member); inv['sha256']=digest(p); inv['evidence_member']=member
        inventory.append(inv)
        print('LOCAL_ANNOTATION='+str(p)+' EXPORTED='+str(bool(inv['evidence_member'])))
    add_data('annotation/Local_annotation_inventory.json',json.dumps(inventory,indent=2).encode(), 'local bounded scope and script27 literals')
    # One public directory read, then only the two named annotation files; verify Git blob identity.
    url='https://api.github.com/repos/'+REPO+'/contents/'+quote('annotation list')+'?ref=master'
    targets={'gene list':'author_gene_list', '\u4eba\u6240\u6709\u57fa\u56e0\u6ce8\u91ca.xlsx':'author_human_gene_annotation.xlsx'}
    try:
        listing_raw, meta=fetch(url, 2*1024**2)
        listing=json.loads(listing_raw)
        if not isinstance(listing,list): raise ValueError('Unexpected directory response')
        add_data('author/Directory_listing.json',listing_raw,url)
        for name, dest in targets.items():
            try:
                matches=[x for x in listing if x.get('name')==name and x.get('type')=='file']
                if len(matches)!=1: raise ValueError('Target is missing or nonunique')
                item=matches[0]
                data, m=fetch(item['download_url'],LIMIT)
                blob=sha1(b'blob '+str(len(data)).encode()+b'\0'+data).hexdigest()
                if len(data)!=item['size'] or blob!=item['sha']: raise ValueError('Git blob mismatch')
                if dest.endswith('.xlsx'):
                    with ZipFile(io.BytesIO(data)) as zz:
                        if zz.testzip() is not None or 'xl/workbook.xml' not in zz.namelist(): raise ValueError('Invalid XLSX')
                add_data('author/'+dest,data,m['final_url'])
                source_status.append({'source':name,'status':'PASS_GIT_BLOB_IDENTITY','git_blob_sha1':blob,**m})
                print('AUTHOR_ANNOTATION=PASS '+dest,flush=True)
            except Exception as e:
                source_status.append({'source':name,'status':'HOLD','error':str(e)})
                print('AUTHOR_ANNOTATION=HOLD '+dest+' '+str(e),flush=True)
    except Exception as e:
        source_status.append({'source':'author_directory','status':'HOLD','error':str(e)})
        print('AUTHOR_DIRECTORY=HOLD '+str(e),flush=True)
    receipt={'status':'PASS_P146_A_EVIDENCE_COLLECTION', 'author_status':source_status,
             'local_annotation_candidates':len(inventory),'local_annotation_evidence_files':sum(bool(x['evidence_member']) for x in inventory),
             'approved_aliases':0,'scientific_reruns':0,'frozen_submission_files_modified':0,
             'caveat':'Acquisition only; author annotation and exact platform input provenance must be adjudicated. Missing public sources remain HOLD.'}
    add_data('P146_A_Receipt.json',json.dumps(receipt,indent=2).encode(),'executor')
    need(sum(x['bytes'] for x in manifest)<=300*1024**2,'EVIDENCE_TOTAL_SIZE')
    with ZipFile(OUT,'x',compression=ZIP_DEFLATED,compresslevel=6) as z:
        for name, v in staged.items():
            if isinstance(v,Path): z.write(v,name)
            else: z.writestr(name,v)
        z.writestr('Evidence_manifest.json',json.dumps(manifest,indent=2))
    with ZipFile(OUT) as z:
        need(z.testzip() is None,'ZIP_CRC')
        for row in manifest:
            with z.open(row['member']) as f:
                h=sha256()
                for b in iter(lambda:f.read(1048576),b''): h.update(b)
                need(h.hexdigest()==row['sha256'],'ZIP_MEMBER_HASH')
    print('LOCAL_ANNOTATION_EVIDENCE_FILES='+str(receipt['local_annotation_evidence_files']))
    print('AUTHOR_FILES_VERIFIED='+str(sum(x['status']=='PASS_GIT_BLOB_IDENTITY' for x in source_status)))
    print('APPROVED_ALIASES=0\nSCIENTIFIC_RERUNS=0\nFROZEN_SUBMISSION_FILES_MODIFIED=0')
    print('ZIP_BYTES='+str(OUT.stat().st_size))
    print('ZIP_SHA256='+digest(OUT))
    print('UPLOAD_FILE='+str(OUT))
    print('FINAL_STATUS=PASS_P146_A_EVIDENCE_COLLECTION')

if __name__=='__main__':
    main()
