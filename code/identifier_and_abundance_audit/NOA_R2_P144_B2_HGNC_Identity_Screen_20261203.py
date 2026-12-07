#!/usr/bin/env python3
"""P144_B2: official HGNC snapshot and conservative identity screen; no approvals."""
import csv
import gzip
import hashlib
import io
import json
import re
import sys
from collections import Counter, defaultdict
from pathlib import Path
from urllib.request import Request, urlopen
from urllib.parse import urlparse

ROOT = Path(__import__("os").environ.get("NOA_PROJECT_ROOT", str(Path.cwd())))
R2 = ROOT / "revision/PLOS_R2_20261203"
PARENT = R2 / "P144_A_Comprehensive_Identifier_Evidence_20261203"
OUT = R2 / "P144_B2_HGNC_Identity_Screen_20261203"
URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
ENTRY_SHA = "fe71d16b044c0aa830e3a2662d1661b1bbe904c292309c3d436dc09b84960793"
SUMMARY_SHA = "c37c198f1d2a2eaf5faf337b382a33f58c83a8a87c134c2c11268657be7d5897"
RECEIPT_SHA = "9f507cae88d5afc35163933f3a8f96a0b3e1ca551a23e9860a80b0a066dcc776"
RAW = ROOT / "data/raw/GSE149512/extracted/GSM4504181_LZ002matrix.csv.gz"
RAW_SHA = "fb222eef2c7d46fc21306c020758fb9dd90b57dbc7d75f58de6702e89336cafc"
MATRICES = {
    "GSE216907": (ROOT / "data/processed/GSE216907/GSE216907_gene_symbol_tpm_matrix_gencode_v39.tsv",
                 "5b8de22cfff2c72d11246b0626756fbf4124ab9f395e499e18d810a85c31111f",34856),
    "GSE45885": (ROOT / "data/processed/GSE45885/GSE45885_gene_symbol_expression_matrix.tsv",
                 "b7d45ad57eb1b73a648d36b6fd90c93324e30582968eafd8d353d061451b8ec7",20003),
}
MAX_BYTES = 40 * 1024 * 1024
csv.field_size_limit(sys.maxsize)

def require(condition, label):
    if not condition:
        raise SystemExit("STOP_" + label)

def check_file(path, expected):
    require(path.is_file() and not path.is_symlink(), "INVALID_INPUT:" + str(path))
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1048576), b""):
            h.update(block)
    require(h.hexdigest() == expected, "HASH_MISMATCH:" + str(path))

def table(path):
    with path.open(encoding="utf-8-sig", newline="") as f:
        return list(csv.DictReader(f, delimiter="\t"))

def matrix_names(path, expected):
    with path.open(encoding="utf-8-sig", newline="") as f:
        rr = csv.reader(f, delimiter="\t")
        head = next(rr)
        require(head[0] == "SYMBOL", "MATRIX_HEADER")
        genes = []
        for row in rr:
            require(len(row) == len(head) and bool(row[0]), "MATRIX_ROW")
            genes.append(row[0])
    require(len(genes) == len(set(genes)) == expected, "MATRIX_NAMESPACE")
    return set(genes)

def raw_names(path):
    with gzip.open(path, "rt", encoding="utf-8-sig", newline="") as f:
        header = next(csv.reader([f.readline()]))
        require(len(header)==5435, "RAW_HEADER")
        genes = [next(csv.reader([line.split(",",1)[0]]))[0] for line in f]
    require(len(genes)==len(set(genes))==44453, "RAW_NAMESPACE")
    return set(genes)

def unpack(value):
    return [x.strip() for x in (value or "").split("|") if x.strip()]

def annotation_index(blob):
    rr = csv.DictReader(io.StringIO(blob.decode("utf-8-sig")), delimiter="\t")
    require({"hgnc_id","symbol","status","alias_symbol","prev_symbol","ensembl_gene_id"}
            <= set(rr.fieldnames or []), "HGNC_SCHEMA")
    direct, source, approved, names = defaultdict(set), defaultdict(set), {}, {}
    for row in rr:
        if row["status"] != "Approved":
            continue
        hid, sym = row["hgnc_id"], row["symbol"]
        require(bool(hid and sym) and hid not in names and sym not in approved,
                "HGNC_DUPLICATE_OR_EMPTY_ID")
        approved[sym], names[hid] = hid, sym
        for label in [sym] + unpack(row["alias_symbol"]) + unpack(row["prev_symbol"]):
            direct[label].add(hid)
            source[label].add(hid)
            source[label.replace("-", ".")].add(hid)
        for label in unpack(row["ensembl_gene_id"]):
            direct[label].add(hid)
            source[label].add(hid)
    require(len(names) >= 30000, "HGNC_SNAPSHOT_INCOMPLETE")
    return direct, source, approved, names

def lookup(index, label):
    result = set(index.get(label, ()))
    match = re.fullmatch(r"(ENSG[0-9]+)\.[0-9]+", label)
    if match:
        result.update(index.get(match.group(1), ()))
    return result

def main():
    print("GATE=NOA_R2_P144_B2", flush=True)
    print("MODE=ONE_PUBLIC_HGNC_DOWNLOAD_AND_READONLY_IDENTITY_SCREEN", flush=True)
    require(R2.is_dir() and not OUT.exists(), "OUTPUT_EXISTS_OR_PARENT_MISSING")
    paths = [PARENT/"P144_A_Entry_Evidence.tsv",
             PARENT/"P144_A_Programme_Summary.tsv", PARENT/"P144_A_Receipt.json"]
    for path, h in zip(paths, [ENTRY_SHA,SUMMARY_SHA,RECEIPT_SHA]):
        check_file(path,h)
    rec = json.loads(paths[2].read_text())
    require(rec["status"]=="PASS_P144_A_BASELINE_AND_IDENTIFIER_EVIDENCE", "PARENT_STATUS")
    entries = table(paths[0])
    require(len(entries)==7100 and all(x["mapping_approved"]=="NO" for x in entries),
            "PARENT_ENTRIES")
    missing = [x for x in entries if x["exact_match"]=="0"]
    require(len(missing)==1432 and len({x["submitted_gene"] for x in missing})==602,
            "PARENT_UNMATCHED")
    check_file(RAW, RAW_SHA)
    ref = raw_names(RAW)
    matrix_sets = {}
    for ds,(path,h,n) in MATRICES.items():
        check_file(path,h)
        matrix_sets[ds] = matrix_names(path,n)
    require(all((x["submitted_gene"] in matrix_sets[x["dataset"]]) ==
                (x["exact_match"]=="1") for x in entries), "PARENT_EXACT_PARITY")
    print("PARENT_AND_NAMESPACES=PASS", flush=True)

    # One bounded public-data GET, no other remote access; optional explicitly supplied snapshot.
    if len(sys.argv)==2:
        source_path=Path(sys.argv[1])
        require(source_path.is_file() and source_path.stat().st_size<=MAX_BYTES,"LOCAL_HGNC_INPUT")
        blob=source_path.read_bytes()
        provenance={"mode":"USER_SUPPLIED_LOCAL_SNAPSHOT","path":str(source_path),
                    "official_reference_url":URL}
    else:
        require(len(sys.argv)==1,"ARGUMENT_COUNT")
        with urlopen(Request(URL,headers={"User-Agent":"NOA-R2-annotation-audit/1.0"}),
                     timeout=90) as response:
            parsed=urlparse(response.geturl())
            require(parsed.scheme=="https" and parsed.hostname=="storage.googleapis.com",
                    "UNEXPECTED_HGNC_HOST")
            blob=response.read(MAX_BYTES+1)
            provenance={"mode":"OFFICIAL_HTTPS_GET","url":response.geturl(),
                        "last_modified":response.headers.get("Last-Modified",""),
                        "etag":response.headers.get("ETag","")}
    require(0<len(blob)<=MAX_BYTES,"HGNC_SIZE")
    direct, source, approved, names = annotation_index(blob)
    print("HGNC_APPROVED_RECORDS="+str(len(names)), flush=True)

    ref_ids=defaultdict(set)
    for gene in ref:
        for hid in lookup(source,gene):
            ref_ids[hid].add(gene)
    targets={}
    for ds,genes in matrix_sets.items():
        index=defaultdict(set)
        for gene in genes:
            for hid in lookup(direct,gene):
                index[hid].add(gene)
        targets[ds]=index

    # Check identity collisions even against baseline exact entries.
    sig_ids=defaultdict(Counter)
    sig_genes=defaultdict(set)
    for x in entries:
        key=(x["dataset"],x["family"],x["signature"])
        g=x["submitted_gene"]
        sig_genes[key].add(g)
        for hid in lookup(source,g):
            sig_ids[key][hid]+=1
    evidence=[]
    for x in missing:
        ds,g=x["dataset"],x["submitted_gene"]
        key=(ds,x["family"],x["signature"])
        ids=lookup(source,g)
        hits=sorted({t for hid in ids for t in targets[ds].get(hid,())})
        status="HOLD_NO_HGNC_SOURCE_ID"
        hid=next(iter(ids)) if len(ids)==1 else ""
        target=hits[0] if len(hits)==1 else ""
        if g not in ref:
            status="HOLD_SOURCE_NOT_IN_INSPECTED_RAW_SAMPLE"
        elif len(ids)>1:
            status="HOLD_MULTIPLE_HGNC_SOURCE_IDS"
        elif len(ids)==1:
            if ref_ids[hid]!={g}:
                status="HOLD_REFERENCE_ID_COLLISION"
            elif sig_ids[key][hid]>1:
                status="HOLD_SIGNATURE_ID_COLLISION"
            elif not hits:
                status="NO_TARGET_MATCH_IN_HGNC_SCREEN"
            elif len(hits)>1:
                status="HOLD_MULTIPLE_TARGET_ROWS"
            elif lookup(direct,target)!={hid}:
                status="HOLD_TARGET_ID_AMBIGUITY"
            elif target in sig_genes[key]:
                status="HOLD_TARGET_ALREADY_IN_SIGNATURE"
            else:
                status="UNAMBIGUOUS_SYMBOL_LEVEL_CANDIDATE"
        evidence.append(dict(
            dataset=ds,family=x["family"],signature=x["signature"],
            entry_order=x["entry_order"],submitted_gene=g,
            original_format_candidate=x["format_candidates"],
            in_inspected_raw=int(g in ref),
            hgnc_ids="|".join(sorted(ids)),
            approved_symbols="|".join(sorted(names[h] for h in ids)),
            reference_labels_for_unique_id="|".join(sorted(ref_ids.get(hid,()))),
            candidate_matrix_labels="|".join(hits),status=status,
            approved_for_scoring="NO"))
    require(len(evidence)==1432,"OUTPUT_ROW_COUNT")
    counts=Counter(x["status"] for x in evidence)
    OUT.mkdir(exist_ok=False)
    (OUT/"HGNC_complete_set.tsv").write_bytes(blob)
    with (OUT/"P144_B2_Unmatched_Identity_Evidence.tsv").open("x",encoding="utf-8",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(evidence[0]),delimiter="\t")
        writer.writeheader()
        writer.writerows(evidence)
    receipt=dict(status="PASS_P144_B2_HGNC_SCREEN_EVIDENCE",
                 hgnc_source=provenance,hgnc_sha256=hashlib.sha256(blob).hexdigest(),
                 hgnc_records=len(names),unmatched_observations=len(evidence),
                 unique_unmatched_identifiers=len({x["submitted_gene"] for x in missing}),
                 original_format_candidate_observations=sum(bool(x["original_format_candidate"]) for x in evidence),
                 disposition_counts=dict(counts),
                 approved_aliases=0,scientific_reruns=0,frozen_submission_files_modified=0,
                 caveat="Current HGNC nomenclature screen; original reference-era and platform-specific stable identity still requires adjudication.")
    with (OUT/"P144_B2_Receipt.json").open("x",encoding="utf-8") as f:
        json.dump(receipt,f,indent=2)
    for k,v in sorted(counts.items()):
        print("DISPOSITION",k,v,sep="\t")
    print("OUTPUT_DIR="+str(OUT))
    print("APPROVED_ALIASES=0")
    print("SCIENTIFIC_RERUNS=0")
    print("FROZEN_SUBMISSION_FILES_MODIFIED=0")
    print("FINAL_STATUS=PASS_P144_B2_HGNC_SCREEN_EVIDENCE")

if __name__=="__main__":
    main()
