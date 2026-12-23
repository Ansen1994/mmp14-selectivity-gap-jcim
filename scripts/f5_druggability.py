"""F5 step 2: druggability triage for the shortlisted genes.

Two public registries decide whether a target is workable in this project:
  1. ChEMBL - how many human IC50/Ki records exist, i.e. is there chemical
     matter to build a QSAR on (project filter: >= 300 IC50 records);
  2. RCSB PDB - how many experimental structures exist and how many carry a
     genuine drug-like ligand (a co-crystal to dock against), not just ions.

Implementation notes (learned the hard way):
  * the RCSB text service refuses the uniprot_accession attribute, so PDB IDs are
    taken from UniProt's own cross-references instead (exact, 3 s);
  * ligand counting uses one batched GraphQL call per gene, and ions/cryo
    additives are excluded so "with ligand" means something.

Usage: python scripts/f5_druggability.py
Output: results/f5/druggability.csv (rewritten incrementally, one row per gene)
"""
import csv
import json
import sys
import os
import time
import urllib.parse
import urllib.request

OUT = os.path.join("results", "f5", "druggability_extra.csv")
GENES = ["CTSB", "CTSS", "MMP9", "PLAUR", "FN1", "TNC", "ADAM12", "COL1A1",
         "SERPINA1", "LRP1"]
if len(sys.argv) > 1:            # allow a focused re-run, e.g. ... MMP14 TGFBI
    GENES = sys.argv[1:]
UA = {"User-Agent": "Mozilla/5.0 (target-discovery-research)"}
## ions, cryoprotectants and crystallisation additives do not count as ligands
JUNK = {"CA", "ZN", "MG", "NA", "CL", "K", "MN", "FE", "CU", "NI", "CD", "HG",
        "SO4", "PO4", "GOL", "EDO", "PEG", "ACT", "DMS", "MPD", "TRS", "FMT",
        "HOH", "IOD", "BR", "NO3", "SCN", "MES", "EPE", "IMD", "CIT", "TLA"}
## protein names used when the gene symbol is not indexed as a ChEMBL synonym
ALIAS = {"CTSB": "Cathepsin B", "TNC": "Tenascin", "FN1": "Fibronectin",
         "COL1A1": "Collagen alpha-1(I)", "LRP1": "LDL receptor-related protein 1",
         "SERPINA1": "Alpha-1-antitrypsin", "PLAUR": "Urokinase plasminogen activator surface receptor",
         "ADAM12": "ADAM12", "CTSS": "Cathepsin S", "MMP9": "Matrix metalloproteinase-9"}


def fetch(url, data=None, timeout=30):
    for i in range(3):
        try:
            req = urllib.request.Request(url, data=data,
                                         headers={**UA,
                                                  "Content-Type": "application/json"})
            with urllib.request.urlopen(req, timeout=timeout) as r:
                return json.loads(r.read().decode("utf-8"))
        except Exception as e:
            if i == 2:
                return {"_error": str(e)}
            time.sleep(2)


def chembl_target(gene):
    """Resolve a gene symbol to a human single-protein ChEMBL target.

    The ChEMBL text search is fuzzy (querying "FN1" returns coagulation factor
    XII, querying "CTSB" returns nothing), so a candidate is accepted only if the
    gene symbol appears verbatim among the target's GENE_SYMBOL synonyms, or the
    protein name matches an explicit alias.
    """
    alias = ALIAS.get(gene)
    for query, need_alias in ((gene, False), (alias, True)):
        if not query:
            continue
        d = fetch("https://www.ebi.ac.uk/chembl/api/data/target/search.json?q=%s&limit=25"
                  % urllib.parse.quote(query))
        for t in d.get("targets", []) or []:
            if t.get("organism") != "Homo sapiens":
                continue
            if t.get("target_type") != "SINGLE PROTEIN":
                continue
            hit = False
            acc = ""
            for c in t.get("target_components", []) or []:
                acc = c.get("accession", "") or acc
                for syn in c.get("target_component_synonyms", []) or []:
                    if syn.get("syn_type") == "GENE_SYMBOL" and syn.get("component_synonym") == gene:
                        hit = True
            if need_alias and not hit:
                hit = (t.get("pref_name") or "").lower().startswith(alias.lower())
            if hit:
                return {"id": t["target_chembl_id"], "name": t.get("pref_name"),
                        "uniprot": acc}
    return None


def count_activities(tid, stype):
    d = fetch("https://www.ebi.ac.uk/chembl/api/data/activity.json?"
              "target_chembl_id=%s&standard_type=%s&limit=1" % (tid, stype))
    return (d.get("page_meta") or {}).get("total_count", "")


def uniprot_pdb(acc):
    d = fetch("https://rest.uniprot.org/uniprotkb/%s.json?fields=xref_pdb" % acc)
    return [x["id"] for x in d.get("uniProtKBCrossReferences", [])
            if x["database"] == "PDB"]


def ligand_stats(pdb_ids):
    if not pdb_ids:
        return 0, 0, ""
    good = []
    for i in range(0, len(pdb_ids), 100):
        chunk = pdb_ids[i:i + 100]
        q = {"query": "{ entries(entry_ids: [%s]) { rcsb_id rcsb_entry_info "
                      "{ nonpolymer_bound_components } } }"
                      % ",".join('"%s"' % p for p in chunk)}
        d = fetch("https://data.rcsb.org/graphql", data=json.dumps(q).encode())
        for e in (d.get("data") or {}).get("entries") or []:
            comps = set(e["rcsb_entry_info"].get("nonpolymer_bound_components") or [])
            if comps - JUNK:
                good.append(e["rcsb_id"])
    return len(pdb_ids), len(good), ";".join(good[:6])


rows = []
for g in GENES:
    t = chembl_target(g)
    if not t:
        row = {"gene": g, "note": "no human single-protein ChEMBL target"}
        print(g, "-> no ChEMBL target")
    else:
        ic50 = count_activities(t["id"], "IC50")
        ki = count_activities(t["id"], "Ki")
        pdb = uniprot_pdb(t["uniprot"]) if t["uniprot"] else []
        n_pdb, n_lig, ex = ligand_stats(pdb)
        row = {"gene": g, "chembl_target": t["id"], "target_name": t["name"],
               "uniprot": t["uniprot"], "n_IC50": ic50, "n_Ki": ki,
               "n_pdb": n_pdb, "n_pdb_druglike_ligand": n_lig,
               "ligand_examples": ex,
               "pass_chemal_filter": "yes" if isinstance(ic50, int) and ic50 >= 300 else "no"}
        print("%-9s %-14s Uni=%-7s IC50=%-6s Ki=%-6s PDB=%-4s withLigand=%-3s %s"
              % (g, t["id"], t["uniprot"], ic50, ki, n_pdb, n_lig,
                 row["pass_chemal_filter"]))
    rows.append(row)

    keys = []
    for r in rows:
        for k in r:
            if k not in keys:
                keys.append(k)
    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    with open(OUT, "w", newline="", encoding="utf-8-sig") as fh:
        w = csv.DictWriter(fh, fieldnames=keys)
        w.writeheader()
        w.writerows(rows)

print("\nwritten:", OUT)
