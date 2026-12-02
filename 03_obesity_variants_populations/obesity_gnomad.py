#!/usr/bin/env python3
"""
Project 2: allele frequencies of established obesity variants across ancestries.
Queries the public gnomAD API (v4, genomes) for each rsID and writes gnomad_af.csv.
Uses only the Python standard library. No personal data is sent anywhere.

Run:  python3 obesity_gnomad.py
"""
import json, time, urllib.request, urllib.error, csv

VARIANTS = [  # rsID, gene
    ("rs17782313", "MC4R"),
    ("rs12970134", "MC4R"),
    ("rs571312",   "MC4R"),
    ("rs2229616",  "MC4R"),
    ("rs9939609",  "FTO"),
    ("rs4994",     "ADRB3"),
    ("rs6232",     "PCSK1"),
    ("rs6235",     "PCSK1"),
    ("rs1800592",  "UCP1"),
    ("rs1800849",  "UCP3"),
]

NAMES = {"afr": "African/African American", "ami": "Amish", "amr": "Admixed American",
         "asj": "Ashkenazi Jewish", "eas": "East Asian", "fin": "Finnish",
         "mid": "Middle Eastern", "nfe": "Non-Finnish European", "sas": "South Asian",
         "remaining": "Remaining"}

QUERY = """query($rsid: String, $vid: String) {
  variant(rsid: $rsid, variantId: $vid, dataset: gnomad_r4) {
    variant_id ref alt
    genome { ac an populations { id ac an } }
  }
}"""

SEARCH = """query($q: String!) { variant_search(query: $q, dataset: gnomad_r4) { variant_id } }"""

def post(query, variables):
    body = json.dumps({"query": query, "variables": variables}).encode()
    req = urllib.request.Request("https://gnomad.broadinstitute.org/api", data=body,
                                 headers={"Content-Type": "application/json"})
    for attempt in range(6):                      # retry if gnomAD says "too many requests"
        try:
            with urllib.request.urlopen(req, timeout=60) as r:
                return json.load(r)
        except urllib.error.HTTPError as e:
            if e.code != 429 or attempt == 5:
                raise
            wait = 20 * (attempt + 1)
            print(f"  gnomAD busy, waiting {wait} s and retrying...")
            time.sleep(wait)

def variant_ids(rsid):
    """Return the gnomAD variant(s) for an rsID; several if the site is multi-allelic."""
    res = post(QUERY, {"rsid": rsid})
    if not res.get("errors"):
        return [res["data"]["variant"]]
    if "Multiple variants" not in res["errors"][0].get("message", ""):
        raise RuntimeError(res["errors"][0].get("message"))
    hits = post(SEARCH, {"q": rsid})
    if hits.get("errors"):
        raise RuntimeError(hits["errors"][0].get("message"))
    out = []
    for h in hits["data"]["variant_search"]:
        _, _, ref, alt = h["variant_id"].split("-")
        if len(ref) == 1 and len(alt) == 1:          # keep single-letter (SNV) alleles only
            r = post(QUERY, {"vid": h["variant_id"]})
            if not r.get("errors"):
                out.append(r["data"]["variant"])
            time.sleep(6)
    return out

rows = []
for rsid, gene in VARIANTS:
    try:
        found = variant_ids(rsid)
    except Exception as e:
        print(f"{rsid}: failed ({e})"); continue
    for v in found:
      if not v or not v.get("genome"):
        print(f"{rsid}: no genome data"); continue
      g = v["genome"]
      rows.append([rsid, gene, v["variant_id"], v["ref"], v["alt"], "all", "All genomes",
                   g["ac"], g["an"], round(g["ac"] / g["an"], 4) if g["an"] else ""])
      for p in g["populations"]:
          pid = p["id"]
          if pid not in NAMES:          # skips sex-split groups such as afr_XX, XX, XY
              continue
          af = round(p["ac"] / p["an"], 4) if p["an"] else ""
          rows.append([rsid, gene, v["variant_id"], v["ref"], v["alt"], pid, NAMES[pid],
                       p["ac"], p["an"], af])
      print(f"{rsid} ({gene}) {v['variant_id']}: OK")
      time.sleep(6)                      # be polite to the public API

with open("gnomad_af.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["rsid", "gene", "variant_id_GRCh38", "ref", "alt", "pop", "pop_name",
                "alt_count", "allele_number", "alt_AF"])
    w.writerows(rows)
print(f"\nSaved {len(rows)} rows to gnomad_af.csv")
