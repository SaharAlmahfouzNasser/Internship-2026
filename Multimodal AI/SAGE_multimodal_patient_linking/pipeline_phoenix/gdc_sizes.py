import json,urllib.request,urllib.parse
def files(proj,extra,prim=True):
    c=[{"op":"=","content":{"field":"cases.project.project_id","value":proj}},{"op":"=","content":{"field":"access","value":"open"}}]
    if prim: c.append({"op":"=","content":{"field":"cases.samples.sample_type","value":"Primary Tumor"}})
    c+=[{"op":"=","content":{"field":k,"value":v}} for k,v in extra.items()]
    q=urllib.parse.urlencode({"filters":json.dumps({"op":"and","content":c}),"fields":"file_name,file_size,cases.submitter_id","size":20000})
    return json.load(urllib.request.urlopen("https://api.gdc.cancer.gov/files?"+q,timeout=90))["data"]["hits"]
for p in ["TCGA-KIRC","TCGA-HNSC"]:
    S={}
    for n,e in (("tissue",{"data_type":"Slide Image","experimental_strategy":"Tissue Slide"}),("diagnostic",{"data_type":"Slide Image","experimental_strategy":"Diagnostic Slide"}),
                ("RNA",{"data_type":"Gene Expression Quantification"}),("methylation",{"data_type":"Methylation Beta Value"}),("miRNA",{"data_type":"miRNA Expression Quantification"}),("RPPA",{"data_type":"Protein Expression Quantification"}),("clinical",{"data_category":"Clinical"})):
        h=files(p,e,n!="clinical"); S[n]=h
        print(p,n,"files",len(h),"cases",len({c["submitter_id"] for f in h for c in f["cases"]}),"GB",round(sum(f["file_size"] for f in h)/1e9,1))
    ids=lambda n:{c["submitter_id"] for f in S[n] for c in f["cases"]}
    both=ids("tissue")&ids("diagnostic")&ids("RNA")&ids("methylation")
    tum=lambda f: f["file_name"][13:15]=="01"
    for n in ("tissue","diagnostic"):
        fs=[f for f in S[n] if f["cases"][0]["submitter_id"] in both and tum(f)]
        by={}
        for f in fs: by.setdefault(f["cases"][0]["submitter_id"],[]).append(f["file_size"])
        print(p,n,"tumour-only, cases with both types + RNA + meth:",len(by),"files",len(fs),"GB",round(sum(map(sum,by.values()))/1e9,1),"| one smallest per case GB",round(sum(min(v) for v in by.values())/1e9,1))
