#!/usr/bin/env python3
"""Offline verification from supplied processed matrices, fixed signature and mapping inputs.
Creates new output directory only; never modifies input files or reruns single-cell analysis.
"""
from pathlib import Path
from zipfile import ZipFile
import argparse,csv,hashlib,importlib.util,io,json,math,subprocess,sys
from types import SimpleNamespace
ROOT=Path(__file__).resolve().parent
TOL=1e-10

def need(ok,message):
 if not ok:raise RuntimeError(message)
def sha(b):return hashlib.sha256(b).hexdigest()
def read_rows(b):return list(csv.DictReader(io.StringIO(b.decode()),delimiter='\t'))
def compare(a,b):
 # Tested pinned environment gives byte equality; allow numeric roundoff elsewhere, not label/missingness changes.
 x,y=read_rows(a),read_rows(b)
 need(len(x)==len(y) and bool(x) and x[0].keys()==y[0].keys(),'table shape mismatch')
 if a==b:return dict(rows=len(x),byte_identical=True,max_abs_delta=0.0,numeric_differences=0)
 mx=0.;n=0
 for i,(r,s) in enumerate(zip(x,y)):
  for k in r:
   if r[k]==s[k]:continue
   try:v,w=float(r[k]),float(s[k]);d=abs(v-w)
   except (ValueError,TypeError):raise RuntimeError('text or missingness mismatch at row '+str(i+1)+' field '+k)
   need(math.isfinite(d) and d<=TOL,'numeric mismatch row '+str(i+1)+' field '+k)
   # Never allow a changed significance classification or integer count.
   if k in ('BH','adjusted_BH','hc3_BH','original_method_BH','original_asymptotic_BH'):
    need((v<.05)==(w<.05),'significance classification changed')
   n+=1;mx=max(mx,d)
 return dict(rows=len(x),byte_identical=False,max_abs_delta=mx,numeric_differences=n)
def check_manifest(z):
 need(z.testzip() is None,'archive integrity')
 m=json.loads(z.read('Evidence_manifest.json'));need(len(z.namelist())==len(m)+1 and set(z.namelist())=={r['member'] for r in m}|{'Evidence_manifest.json'},'manifest members')
 for r in m:
  b=z.read(r['member']);need(len(b)==r['bytes'] and sha(b)==r['sha256'],'member digest '+r['member'])
def load_module(path):
 spec=importlib.util.spec_from_file_location('statistical_inference',path);m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m);return m

def main():
 p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args();out=a.output.resolve()
 need(not out.exists() and not a.output.is_symlink(),'output directory already exists')
 # Validate all release files before executing any analytical code.
 manifest=ROOT/'SHA256SUMS.tsv'
 need(manifest.is_file(),'release manifest missing')
 for r in read_rows(manifest.read_bytes()):
  f=ROOT/r['path'];need(f.is_file() and not f.is_symlink() and sha(f.read_bytes())==r['sha256'] and f.stat().st_size==int(r['bytes']),'release file hash '+r['path'])
 out.mkdir(parents=True,exist_ok=False); cp=out/'projection.zip'; dp=out/'inference.zip'; sp=out/'secondary'
 subprocess.run([sys.executable,'-B',str(ROOT/'code/integrated_projection.py'),'--self-test'],check=True)
 subprocess.run([sys.executable,'-B',str(ROOT/'code/integrated_projection.py'),'--output',str(cp)],check=True)
 report={}
 with ZipFile(cp) as z,ZipFile(ROOT/'inputs/projection.zip') as e:
  check_manifest(z);check_manifest(e);names=sorted(n for n in z.namelist() if n.endswith('.tsv'));need(len(names)==5,'projection TSV count')
  report['projection']={n:compare(z.read(n),e.read(n)) for n in names}
 # The only hash substitution is the newly generated archive, already checked against all expected scientific tables.
 stat=load_module(ROOT/'code/statistical_inference.py');stat.C_SHA=sha(cp.read_bytes());stat.main(SimpleNamespace(projection=cp,qc=ROOT/'inputs/qc_aggregate.zip',output=dp))
 with ZipFile(dp) as z:
  check_manifest(z);names=sorted(n for n in z.namelist() if n.endswith('.tsv'));need(len(names)==6,'inference TSV count')
  report['inference']={n:compare(z.read(n),(ROOT/'expected'/n).read_bytes()) for n in names}
 subprocess.run([sys.executable,'-B',str(ROOT/'code/secondary_inference.py'),'--projection',str(cp),'--output',str(sp)],check=True)
 report['secondary']={f.name:compare(f.read_bytes(),(ROOT/'support/F'/f.name).read_bytes()) for f in sorted(sp.glob('*.tsv'))};need(len(report['secondary'])==3,'secondary TSV count')
 report['status']='PASS_PROCESSED_MATRIX_TO_FINAL_INFERENCE';report['scope']='fixed signatures, mapping decisions and processed matrices; not raw-to-reference reconstruction';report['tolerance']=TOL
 (out/'verification.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
if __name__=='__main__':main()
