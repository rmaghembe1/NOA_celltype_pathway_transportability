#!/usr/bin/env python3
"""P147_B: direct abundance-file mapping coverage and pre-z expression audit.
Offline; no changes to frozen matrices, mapping register or source files.
"""
from pathlib import Path
from hashlib import sha256
from collections import defaultdict, Counter
from array import array
from zipfile import ZipFile, ZIP_DEFLATED
import csv, io, json, gzip, tarfile, re, math, os, sys

ROOT = Path(__import__("os").environ.get("NOA_PROJECT_ROOT", str(Path.cwd())))
R2 = ROOT / "revision/PLOS_R2_20261203"
PD = ROOT / "data/processed/GSE216907"
RAW = ROOT / "data/raw/GSE216907"
SAMPLES = tuple("GSM"+str(n) for n in range(6697637,6697651))
MAPPING = R2 / "P146_C_Conservative_Mapping_20261203.zip"
GTF = ROOT / "data/external_gene_sets/gencode/gencode.v39.annotation.gtf.gz"
MAP = ROOT / "results/qc/GSE216907/GSE216907_transcript_to_gene_symbol_mapping_gencode_v39.tsv"
TPM = PD / "GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv"
COUNTS = PD / "GSE216907_gene_symbol_est_counts_matrix_gencode_v39.tsv"
TXTPM = PD / "GSE216907_transcript_tpm_matrix.tsv"
TXCOUNTS = PD / "GSE216907_transcript_est_counts_matrix.tsv"
ARRAY = ROOT / "data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv"
OUT = R2 / "P147_B_Direct_Abundance_And_Expression_Audit_20261203.zip"
EXPECTED = {
 MAPPING: "c24707a9150113ff72cf6979aec354239a708b6582cedfabc7649622d94039fc",
 GTF: "bcb44a66c1cf567c8ebc941a12d3fe9565710d8aee10b0833a6f5b47d63c5c3a",
 MAP: "65242b95e5cd2e1a90984b42fd73ae235c67e79201696a0eec9fc680f45f4d8d",
 TPM: "5b8de22cfff2c72d11246b0626756fbf4124ab9f395e499e18d810a85c31111f",
 ARRAY: "b7d45ad57eb1b73a648d36b6fd90c93324e30582968eafd8d353d061451b8ec7",
 ROOT/"scripts/27_GSE216907_transcript_to_gene_matrices_gencode.R": "4e9b230d39d0ac396f92e420e21231d0f9961e982bade416a62169397ee9af74",
 ROOT/"scripts/28_GSE216907_score_GSE149512_signatures.R": "4a7c8c52233a5ed1625bd7e3c4cf58312f2861aa51411acb175ab9b75b9735cd",
 ROOT/"scripts/33_GSE45885_score_GSE149512_signatures.R": "f611d4031c004fc838a1300fe38850e0cca97457fc8d7a56ba180769f862400a",
 ROOT/"NOA_PLOS_R1_A5_R3_normal_only_signature_sensitivity_20261022.R": "ab6f32191e0bd5da1da16289d4270bf61460f561db86ff53acc68721a76eb0a4",
 ROOT/"NOA_PLOS_R1_A7_normal_only_germ_maturation_20261022.R": "940fb7751a19f550de8e5c87066e1d8562cd5a63c2b74cd367ac32123bf52f5f"
}
def need(ok, msg):
    if not ok:
        raise SystemExit("HOLD_"+msg)
def digest(p):
    h=sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""):
            h.update(b)
    return h.hexdigest()
def valid(p):
    need(p.is_file() and not p.is_symlink() and p.stat().st_size>0,"INPUT_INVALID "+str(p))
def stripver(x):
    return re.sub(r"\.[0-9]+$","",x)
def present(x):
    return x not in ("","NA")
def readtsv(p):
    with p.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f,delimiter="\t"))
def table(rows):
    need(bool(rows),"EMPTY_OUTPUT_TABLE")
    s=io.StringIO(newline="")
    w=csv.DictWriter(s,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
    w.writeheader()
    w.writerows(rows)
    return s.getvalue().encode()
def finite_num(s):
    x=float(s)
    need(math.isfinite(x),"NONFINITE_NUMERIC_VALUE")
    return x
def near(a,b):
    return math.isclose(a,b,rel_tol=1e-10,abs_tol=1e-8)
def pct(a,b):
    return 100*a/b if b else "NA"
def read_matrix(path, key, expected_ids=None, nonnegative=False):
    """Column-oriented arrays avoid millions of boxed float objects."""
    with path.open(encoding="utf-8-sig",newline="") as f:
        reader=csv.reader(f,delimiter="\t")
        header=next(reader)
        need(header[0]==key and len(header)==len(set(header)),"MATRIX_HEADER "+path.name)
        samples=header[1:]
        if expected_ids is not None:
            need(set(samples)==set(expected_ids),"MATRIX_SAMPLE_SET "+path.name)
        cols={s:array("d") for s in samples}
        ids=[]
        seen=set()
        for r in reader:
            need(len(r)==len(header) and r[0] and r[0] not in seen,"MATRIX_ROW "+path.name)
            seen.add(r[0]); ids.append(r[0])
            for s,v in zip(samples,r[1:]):
                x=finite_num(v)
                if nonnegative: need(x>=0,"NEGATIVE_MATRIX "+path.name)
                cols[s].append(x)
    need(bool(ids),"EMPTY_MATRIX "+path.name)
    return ids, cols
def file_gsm(name):
    # Exact 14 public GSM IDs; a filename is a locator, not proof of row content.
    ids=set(re.findall(r"GSM[0-9]+",Path(name).name))
    return next(iter(ids)) if len(ids)==1 and next(iter(ids)) in SAMPLES else None
def candidate(name):
    return name.lower().endswith((".tsv",".tsv.gz",".txt",".txt.gz",".csv",".csv.gz")) and file_gsm(name) is not None
def choose_names(names):
    out={}
    for s in SAMPLES:
        candidates=[n for n in names if file_gsm(n)==s and candidate(n)]
        named=[n for n in candidates if "abundance" in Path(n).name.lower()]
        chosen=named or candidates
        if len(chosen)>1:
            need(False,"AMBIGUOUS_RAW_FILES "+s+" "+"|".join(chosen))
        if chosen: out[s]=chosen[0]
    return out
def find_sources():
    need(RAW.is_dir() and not RAW.is_symlink(),"RAW_DIRECTORY_MISSING")
    files=[]
    for d,dirs,names in os.walk(RAW,followlinks=False):
        dirs[:]=sorted(x for x in dirs if not (Path(d)/x).is_symlink())
        for n in sorted(names):
            p=Path(d)/n
            if p.is_file() and not p.is_symlink():
                files.append(str(p))
    direct=choose_names(files)
    if len(direct)==14:
        return "DIRECT_FILES",direct,None
    archives=[Path(x) for x in files if Path(x).name=="GSE216907_RAW.tar"]
    need(len(archives)==1,"RAW_ABUNDANCE_LOCATOR direct="+str(len(direct))+" archives="+str(len(archives)))
    archive=archives[0]
    with tarfile.open(archive,"r:*") as t:
        members=t.getmembers()
        names=[m.name for m in members if m.isfile()]
        need(len(names)==len(set(names)),"DUPLICATE_TAR_MEMBER")
        selected=choose_names(names)
    need(len(selected)==14,"TAR_ABUNDANCE_CENSUS "+str(len(selected)))
    return "RAW_TAR_MEMBERS",selected,archive
def raw_bytes(mode, name, archive=None):
    if mode=="DIRECT_FILES":
        p=Path(name); valid(p)
        need(p.stat().st_size<=128*1024**2,"RAW_FILE_SIZE_LIMIT")
        b=p.read_bytes()
    else:
        with tarfile.open(archive,"r:*") as t:
            m=t.getmember(name)
            need(m.isfile() and m.size<=128*1024**2,"TAR_MEMBER_SIZE_LIMIT")
            with t.extractfile(m) as f: b=f.read()
            need(len(b)==m.size,"TAR_MEMBER_TRUNCATION")
    # no extraction into source directories
    raw=b
    if name.lower().endswith(".gz"):
        with gzip.GzipFile(fileobj=io.BytesIO(b)) as f:
            raw=f.read(128*1024**2+1)
    need(len(raw)<=128*1024**2,"DECOMPRESSED_SIZE_LIMIT")
    return raw,sha256(b).hexdigest(),len(b)
def parse_abundance(raw):
    reader=csv.DictReader(io.StringIO(raw.decode("utf-8-sig")),delimiter="\t")
    need(reader.fieldnames is not None and len(reader.fieldnames)==len(set(reader.fieldnames)) and
         {"target_id","est_counts","tpm"}<=set(reader.fieldnames),"RAW_ABUNDANCE_SCHEMA")
    seen=set()
    for r in reader:
        tx=r["target_id"]
        need(tx and tx not in seen,"RAW_TRANSCRIPT_DUPLICATE")
        seen.add(tx)
        c=finite_num(r["est_counts"]); t=finite_num(r["tpm"])
        need(c>=0 and t>=0,"RAW_NEGATIVE_ABUNDANCE")
        yield tx,c,t
def annotation(path):
    out=defaultdict(set)
    pat=re.compile(r'([A-Za-z_]+) "([^"]+)"')
    with gzip.open(path,"rt",encoding="utf-8") as f:
        for line in f:
            if line.startswith("#"): continue
            r=line.rstrip("\n").split("\t",8)
            if len(r)!=9 or r[2]!="transcript": continue
            a=dict(pat.findall(r[8]))
            if not a.get("transcript_id") or not a.get("gene_name"): continue
            need(a.get("gene_id") and a.get("gene_type"),"GTF_TRANSCRIPT_ATTRIBUTES")
            out[stripver(a["transcript_id"])].add((a["transcript_id"],a["gene_id"],a["gene_name"],a["gene_type"]))
    need(len(out)>100000,"GTF_TRANSCRIPT_CENSUS")
    return out
def validate_map(rows,ann,ids):
    need(len(rows)==len(ids),"MAPPING_ROW_COUNT")
    d={}
    ambiguous=0; mapped=0; version_exact=0
    for r in rows:
        tx=r["target_id"]; u=stripver(tx)
        need(tx not in d and r["ENSEMBLTRANS"]==u,"MAPPING_TRANSCRIPT_ID")
        candidates=ann.get(u,set())
        has=present(r["gene_name"])
        need(has==bool(candidates),"GTF_MAPPING_PRESENCE "+tx)
        if has:
            candidate=(r["transcript_id_versioned"],r["gene_id_versioned"],r["gene_name"],r["gene_type"])
            need(candidate in candidates and stripver(r["gene_id_versioned"])==r["ENSEMBLGENE"],"GTF_MAPPING_LOCUS "+tx)
            ambiguous+=len({(stripver(x[1]),x[2]) for x in candidates})>1
            mapped+=1
            version_exact+=any(x[0]==tx for x in candidates)
            d[tx]=r["gene_name"]
        else:
            d[tx]=""
    need(set(d)==set(ids),"MAP_TRANSCRIPT_NAMESPACE")
    return d,{"distinct_targets":len(ids),"mapped_targets":mapped,"mapping_pct":pct(mapped,len(ids)),
              "exact_versioned_transcript_matches":version_exact,"unversioned_mapping_only":mapped-version_exact,
              "mapped_targets_with_multiple_possible_loci_or_symbols":ambiguous}
def audit_sample(raw,s,tx_index,mapping,ann,txc,txt,gene_index,gc,gt):
    gene_c=defaultdict(float); gene_t=defaultdict(float)
    count_all=count_mapped=tpm_all=tpm_mapped=0.
    n=mapped=expressed=expressed_mapped=count_positive=count_positive_mapped=0
    tx_err_c=tx_err_t=0.
    for tx,c,t in parse_abundance(raw):
        n+=1
        need(tx in tx_index,"RAW_TARGET_NOT_IN_MATRIX "+s+" "+tx)
        j=tx_index[tx]
        tx_err_c=max(tx_err_c,abs(c-txc[s][j]))
        tx_err_t=max(tx_err_t,abs(t-txt[s][j]))
        need(near(c,txc[s][j]) and near(t,txt[s][j]),"RAW_MATRIX_NUMERIC_MISMATCH "+s+" "+tx)
        count_all+=c; tpm_all+=t; expressed+=t>0; count_positive+=c>0
        direct=bool(ann.get(stripver(tx)))
        g=mapping[tx]
        need(direct==bool(g),"RAW_GTF_MAPPING_PARITY "+s+" "+tx)
        if direct:
            mapped+=1; count_mapped+=c; tpm_mapped+=t
            expressed_mapped+=t>0; count_positive_mapped+=c>0
            gene_c[g]+=c; gene_t[g]+=t
    need(n==len(tx_index),"RAW_TARGET_COUNT "+s)
    need(set(gene_c)==set(gene_index)==set(gene_t),"RAW_AGGREGATED_GENE_NAMESPACE "+s)
    ge_c=ge_t=0.
    for g,j in gene_index.items():
        c=gene_c[g]; t=gene_t[g]
        ge_c=max(ge_c,abs(c-gc[s][j])); ge_t=max(ge_t,abs(t-gt[s][j]))
        need(near(c,gc[s][j]) and near(t,gt[s][j]),"RAW_GENE_AGGREGATION_MISMATCH "+s+" "+g)
    return dict(sample_id=s,transcript_rows=n,mapped_rows=mapped,mapped_row_pct=pct(mapped,n),
                tpm_positive_rows=expressed,mapped_tpm_positive_rows=expressed_mapped,
                mapped_tpm_positive_row_pct=pct(expressed_mapped,expressed),
                count_positive_rows=count_positive,mapped_count_positive_rows=count_positive_mapped,
                mapped_count_positive_row_pct=pct(count_positive_mapped,count_positive),
                total_est_counts=count_all,mapped_est_counts=count_mapped,mapped_est_count_mass_pct=pct(count_mapped,count_all),
                total_tpm=tpm_all,mapped_tpm=tpm_mapped,mapped_tpm_mass_pct=pct(tpm_mapped,tpm_all),
                max_abs_raw_to_tx_count_error=tx_err_c,max_abs_raw_to_tx_tpm_error=tx_err_t,
                max_abs_gene_count_error=ge_c,max_abs_gene_tpm_error=ge_t)
def pool(rows):
    keys=["transcript_rows","mapped_rows","tpm_positive_rows","mapped_tpm_positive_rows",
          "count_positive_rows","mapped_count_positive_rows","total_est_counts","mapped_est_counts",
          "total_tpm","mapped_tpm"]
    a={k:sum(r[k] for r in rows) for k in keys}
    return dict(unit="sample_transcript_observations",samples=len(rows),**a,
      mapped_row_pct=pct(a["mapped_rows"],a["transcript_rows"]),
      mapped_tpm_positive_row_pct=pct(a["mapped_tpm_positive_rows"],a["tpm_positive_rows"]),
      mapped_count_positive_row_pct=pct(a["mapped_count_positive_rows"],a["count_positive_rows"]),
      mapped_est_count_mass_pct=pct(a["mapped_est_counts"],a["total_est_counts"]),
      mapped_tpm_mass_pct=pct(a["mapped_tpm"],a["total_tpm"]))
def filter_audit(ids,cols,dataset):
    samples=list(cols)
    out=[]
    for i,g in enumerate(ids):
        x=[cols[s][i] for s in samples]
        constant=all(v==x[0] for v in x)
        # Only RNA-seq TPM has a prespecified abundance threshold; not applied to arrays.
        out.append(dict(dataset=dataset,gene=g,samples=len(x),zero_variance=int(constant),
            positive_samples=sum(v>0 for v in x),samples_TPM_ge1=sum(v>=1 for v in x) if dataset=="GSE216907" else "NA",
            sensitivity_keep=int(sum(v>=1 for v in x)>=2) if dataset=="GSE216907" else "NA"))
    return out
def filter_by_programme(entries,feature_rows):
    f={(r["dataset"],r["gene"]):r for r in feature_rows}
    groups=defaultdict(list)
    for r in entries: groups[tuple(r[k] for k in ("dataset","scenario","family","programme"))].append(r)
    result=[]
    for (ds,sc,fa,pr),rows in sorted(groups.items()):
        for mode in ("exact","primary","extended"):
            ts=[r["source"] if r["decision"]=="EXACT" else "" for r in rows] if mode=="exact" else [r[mode+"_target"] for r in rows]
            ts=[t for t in ts if t]
            need(len(ts)==len(set(ts)),"PROGRAMME_TARGET_COLLISION")
            rr=[f[(ds,t)] for t in ts]
            n=len(rr)
            keep=sum(r["sensitivity_keep"]==1 for r in rr) if ds=="GSE216907" else "NA"
            result.append(dict(dataset=ds,scenario=sc,family=fa,programme=pr,policy=mode,
                selected_genes=len(rows),mapped_genes=n,zero_variance_mapped=sum(r["zero_variance"] for r in rr),
                mapped_after_TPM_ge1_in_ge2_samples=keep,
                filter_sensitivity_evaluable=int(keep>=5) if ds=="GSE216907" else "NA"))
    return result
def main():
    print("GATE=NOA_R2_P147_B",flush=True)
    print("MODE=DIRECT_RAW_ABUNDANCE_AND_EXPRESSION_AUDIT_NO_SCORING",flush=True)
    need(R2.is_dir() and not R2.is_symlink(),"R2_DIRECTORY")
    need(not OUT.exists() and not OUT.is_symlink(),"OUTPUT_EXISTS")
    fingerprints={}
    for p,h in EXPECTED.items():
        valid(p); observed=digest(p); need(observed==h,"INPUT_HASH "+str(p))
        fingerprints[str(p)]=observed; print("AUTHENTICATED="+p.name,flush=True)
    for p in (TXTPM,TXCOUNTS,COUNTS):
        valid(p); fingerprints[str(p)]=digest(p)
    with ZipFile(MAPPING) as z:
        need(z.testzip() is None,"P146_C_ZIP")
        for m in json.loads(z.read("Evidence_manifest.json")):
            b=z.read(m["member"])
            need(len(b)==m["bytes"] and sha256(b).hexdigest()==m["sha256"],"P146_C_MANIFEST")
        entries=list(csv.DictReader(io.StringIO(z.read("P146_C_Entry_Decisions.tsv").decode()),delimiter="\t"))
    need(len(entries)==22300,"P146_C_ENTRY_CENSUS")
    mode,files,archive=find_sources()
    print("RAW_SOURCE_MODE="+mode,flush=True)
    if archive: fingerprints[str(archive)]=digest(archive)
    ids,txc=read_matrix(TXCOUNTS,"target_id",SAMPLES,True)
    ids2,txt=read_matrix(TXTPM,"target_id",SAMPLES,True)
    need(ids==ids2,"TRANSCRIPT_MATRIX_ORDER")
    gi,gc=read_matrix(COUNTS,"SYMBOL",SAMPLES,True)
    gi2,gt=read_matrix(TPM,"SYMBOL",SAMPLES,True)
    need(gi==gi2 and len(gi)==34856,"GENE_MATRIX_PARITY")
    ai,ac=read_matrix(ARRAY,"SYMBOL")
    need(len(ai)==20003 and len(ac)==31,"ARRAY_DIMENSIONS")
    ann=annotation(GTF)
    mapping,identity=validate_map(readtsv(MAP),ann,ids)
    print("GTF_AND_FROZEN_TRANSCRIPT_MAPPING_PARITY=PASS",flush=True)
    print("DISTINCT_TRANSCRIPT_MAPPING="+json.dumps(identity),flush=True)
    index={t:i for i,t in enumerate(ids)}; gindex={g:i for i,g in enumerate(gi)}
    rows=[]; sources=[]
    for s in SAMPLES:
        name=files[s]
        raw,h,n=raw_bytes(mode,name,archive)
        r=audit_sample(raw,s,index,mapping,ann,txc,txt,gindex,gc,gt)
        rows.append(r)
        sources.append(dict(sample_id=s,source_mode=mode,source=name,archive=str(archive or ""),
                            bytes=n,sha256=h,uncompressed_bytes=len(raw),
                            uncompressed_sha256=sha256(raw).hexdigest()))
        print("SAMPLE",s,"ROWS",r["transcript_rows"],"MAPPED",r["mapped_rows"],
              "MAPPING_PCT",r["mapped_row_pct"],"MAPPED_TPM_MASS_PCT",r["mapped_tpm_mass_pct"],
              "RAW_TO_TRANSCRIPT_AND_GENE_PARITY=PASS",sep="\t",flush=True)
    p=pool(rows)
    features=filter_audit(gi,gt,"GSE216907")+filter_audit(ai,ac,"GSE45885")
    programme=filter_by_programme(entries,features)
    need(len(programme)==756,"FILTER_PROGRAMME_CENSUS")
    for ds in ("GSE216907","GSE45885"):
        rr=[r for r in features if r["dataset"]==ds]
        print("EXPRESSION_AUDIT",ds,"features",len(rr),"constant",sum(r["zero_variance"] for r in rr),
              "TPM_FILTER_KEEP",sum(r["sensitivity_keep"]==1 for r in rr) if ds=="GSE216907" else "NOT_APPLICABLE",sep="\t")
    receipt=dict(status="PASS_P147_B_DIRECT_ABUNDANCE_EXPRESSION_AUDIT",
                 input_sha256=fingerprints,raw_source_mode=mode,raw_samples=len(rows),
                 direct_mapping=identity,pooled=p,
                 original_low_expression_filter="NONE; recovered scoring scripts and exact replay; zero-variance rows assigned zero z-score",
                 tpm_sensitivity_rule="TPM >= 1 in >= 2 of all 14 samples (label-blind; sensitivity only; not applied to array)",
                 tolerances={"relative":1e-10,"absolute":1e-8},
                 interpretation="Transcript-row mapping and abundance-mass coverage are distinct; pooled rows are repeated sample-transcript observations. GTF membership independently evaluated on every abundance target. Ambiguous GTF loci counted, original recorded choice checked for membership, not reselected.",
                 caveat="Raw input fingerprints are local; no independent remote byte authentication. This audit does not change scoring matrices or apply the optional expression filter to scores.",
                 new_projection_runs=0,frozen_submission_files_modified=0)
    payload={"P147_B_Raw_Abundance_Sources.tsv":table(sources),
             "P147_B_Sample_Transcript_Mapping.tsv":table(rows),
             "P147_B_Pooled_Transcript_Mapping.tsv":table([p]),
             "P147_B_Feature_Filter_Audit.tsv":table(features),
             "P147_B_Programme_Filter_Audit.tsv":table(programme),
             "P147_B_Receipt.json":(json.dumps(receipt,indent=2)+"\n").encode()}
    manifest=[dict(member=n,bytes=len(b),sha256=sha256(b).hexdigest()) for n,b in payload.items()]
    with ZipFile(OUT,"x",compression=ZIP_DEFLATED) as z:
        for n,b in payload.items(): z.writestr(n,b)
        z.writestr("Evidence_manifest.json",json.dumps(manifest,indent=2)+"\n")
    with ZipFile(OUT) as z:
        need(z.testzip() is None,"OUTPUT_ZIP")
        for m in manifest:
            b=z.read(m["member"]); need(len(b)==m["bytes"] and sha256(b).hexdigest()==m["sha256"],"OUTPUT_READBACK")
    print("DIRECT_ABUNDANCE_FILES=14")
    print("POOLED_MAPPING="+json.dumps(p))
    print("NEW_PROJECTION_RUNS=0")
    print("FROZEN_SUBMISSION_FILES_MODIFIED=0")
    print("ZIP_BYTES="+str(OUT.stat().st_size))
    print("ZIP_SHA256="+digest(OUT))
    print("UPLOAD_FILE="+str(OUT))
    print("FINAL_STATUS=PASS_P147_B_DIRECT_ABUNDANCE_EXPRESSION_AUDIT")
def selftest():
    raw=b"target_id\tlength\teff_length\test_counts\ttpm\nENST1.1\t100\t75\t4\t8\nENST2.2\t100\t75\t6\t12\n"
    ann={"ENST1":{("ENST1.2","ENSG1.2","GENE1","protein_coding")}}
    tx={"ENST1.1":0,"ENST2.2":1}; mapping={"ENST1.1":"GENE1","ENST2.2":""}
    s="x"; r=audit_sample(raw,s,tx,mapping,ann,{s:[4,6]},{s:[8,12]},{"GENE1":0},{s:[4]},{s:[8]})
    assert r["mapped_row_pct"]==50 and r["mapped_tpm_mass_pct"]==40
    assert r["max_abs_gene_tpm_error"]==0
    assert pool([r,r])["mapped_row_pct"]==50
    a=filter_audit(["GENE1","GENE2"],{"s1":[1,0],"s2":[1,2]},"GSE216907")
    assert [v["sensitivity_keep"] for v in a]==[1,0]
    assert a[0]["zero_variance"]==1 and a[1]["zero_variance"]==0
    assert stripver("ENST1.2")=="ENST1"
    assert stripver("ENST1.2_PAR_Y")=="ENST1.2_PAR_Y"
    assert choose_names(["GSM6697637_NOA1_abundance.tsv.gz"])[SAMPLES[0]].endswith(".gz")
    m=[{"target_id":"ENST1.1","ENSEMBLTRANS":"ENST1","transcript_id_versioned":"ENST1.2",
        "gene_id_versioned":"ENSG1.2","gene_name":"GENE1","gene_type":"protein_coding","ENSEMBLGENE":"ENSG1"},
       {"target_id":"ENST2.2","ENSEMBLTRANS":"ENST2","gene_name":"NA"}]
    d,s=validate_map(m,ann,list(tx)); assert d==mapping and s["mapped_targets"]==1 and s["unversioned_mapping_only"]==1
    print("SELF_TEST=PASS")
if __name__=="__main__":
    if sys.argv[1:]==["--self-test"]: selftest()
    elif not sys.argv[1:]: main()
    else: raise SystemExit("USAGE: script [--self-test]")
