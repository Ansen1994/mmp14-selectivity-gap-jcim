#!/usr/bin/env python
# -*- coding: utf-8 -*-
import json
import urllib.parse
import urllib.request

BASE = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
UA = {"User-Agent": "manuscript-refcheck/1.0 (mailto:example@example.org)"}
ids = ["28860188", "37094433", "36997589", "40854889", "41539274",
       "25265401", "11923519", "42321836", "41961858"]


def get(url):
    req = urllib.request.Request(url, headers=UA)
    return urllib.request.urlopen(req, timeout=60).read().decode()


u = BASE + "esummary.fcgi?db=pubmed&retmode=json&id=" + ",".join(ids)
d = json.loads(get(u))["result"]
for i in ids:
    r = d.get(i, {})
    au = "; ".join(a["name"] for a in r.get("authors", [])[:4])
    doi = ""
    for aid in r.get("articleids", []):
        if aid.get("idtype") == "doi":
            doi = aid["value"]
    print("\nPMID", i)
    print("  title:", r.get("title"))
    print("  authors:", au)
    print("  journal:", r.get("source"), r.get("pubdate"),
          r.get("volume"), r.get("issue"), r.get("pages"))
    print("  doi:", doi)

# PMC10167624 -> PMID
esc = urllib.parse.quote("PMC10167624[pmc]")
j = json.loads(get(BASE + "esearch.fcgi?db=pubmed&retmode=json&term=" + esc))
print("\nPMC10167624 -> PMIDs:", j["esearchresult"].get("idlist"))
