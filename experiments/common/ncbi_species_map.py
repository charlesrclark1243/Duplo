#!/usr/bin/env python3
"""Map every accession of the TELSVirus accession-to-virus table to its NCBI species.

The table (resources/strain_db.tsv, TELSVirus resources/test/strain_db.tsv) labels each reference
accession with a virus name taken from GenBank's free-text SOURCE line, with influenza strains
collapsed to subtypes by a step not recorded in the TELSVirus code. Counted by those names, one species
can appear as several "viruses" (influenza A under 24 names, rotavirus A under 9). Detections are to be
counted per unique virus instead (N. Noyes, 2026-10-27), taken here as the NCBI species: for each
accession, the species-rank taxon in the lineage of its sequence's taxid (or the taxid itself when it has
species rank). Names are NCBI scientific names at retrieval time.

Two cases were decided by the user (2026-10-27) and are checked, not imposed: NCBI's species already
give both, and the script stops if a later taxonomy snapshot does not.
  "Porcine circovirus 1" in the table splits into Circovirus porcine1 (PCV1, 68 accessions) and
      Porcine circovirus-like virus P1 (45)
  the PCV1/PCV2 chimeric vaccine strain ("Porcine circovirus type 1/2a", 4 accessions) is its own species

Steps: NCBI E-utilities ESummary (db=nucleotide) on the accessions, in batches, for each record's
accession.version and taxid; EFetch (db=taxonomy) on the distinct taxids for their lineage. A record is
matched to its table accession by accession without version. Every NCBI response is cached under
<out>/cache, so a rerun with the same cache reproduces the mapping without network access.

Outputs in --out:
  species_map.tsv      accession, table_label, ncbi_accession_version, sequence_taxid, ncbi_organism,
                       species_taxid, species_name (input order)
  strain_db.species.tsv  accession<TAB>species name, the input's format, for abundance_profiles.py --strain-db
  species_counts.tsv   species_taxid, species_name, accessions, table_labels (distinct table names merged)
  summary.json         input path and SHA-256, row and species counts, retrieval time, E-utilities base

  ncbi_species_map.py [--strain-db resources/strain_db.tsv] [--out results/experiments/oral/species_map]
"""
import argparse
import collections
import csv
import datetime
import hashlib
import json
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from pathlib import Path

REPO = Path(__file__).resolve().parents[2]
EUTILS = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/"
BATCH_NUC, BATCH_TAX = 200, 200


def fetch(endpoint, params, cache):
    """POST to an E-utilities endpoint, with the response cached by its parameters."""
    key = hashlib.sha256((endpoint + json.dumps(params, sort_keys=True)).encode()).hexdigest()
    path = cache / key
    if path.exists():
        return path.read_bytes()
    data = urllib.parse.urlencode(params).encode()
    for attempt in range(6):
        try:
            with urllib.request.urlopen(EUTILS + endpoint, data=data, timeout=120) as r:
                body = r.read()
            path.write_bytes(body)
            time.sleep(0.4)                       # stay under 3 requests per second without an API key
            return body
        except Exception as e:                    # transient NCBI errors: back off and retry
            if attempt == 5:
                raise
            print(f"  {endpoint} retry {attempt + 1}: {e}", flush=True)
            time.sleep(5 * (attempt + 1))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--strain-db", type=Path, default=REPO / "resources/strain_db.tsv")
    ap.add_argument("--out", type=Path, default=REPO / "results/experiments/oral/species_map")
    a = ap.parse_args()
    cache = a.out / "cache"
    cache.mkdir(parents=True, exist_ok=True)

    raw = a.strain_db.read_bytes()
    table = [line.split("\t") for line in raw.decode().splitlines() if line.strip()]
    table = [(acc.strip(), label.rstrip("\r")) for acc, label in table]   # labels are kept verbatim
    base = lambda acc: acc.split(".")[0]                                   # noqa: E731
    assert len({base(acc) for acc, _ in table}) == len(table), "duplicate accessions in the table"

    # 1. Each accession's record: accession.version and taxid.
    record = {}
    accs = [acc for acc, _ in table]
    for i in range(0, len(accs), BATCH_NUC):
        chunk = accs[i:i + BATCH_NUC]
        res = json.loads(fetch("esummary.fcgi", {"db": "nucleotide", "retmode": "json", "id": ",".join(chunk)}, cache))
        for uid in res["result"].get("uids", []):
            r = res["result"][uid]
            record[base(r["accessionversion"])] = (r["accessionversion"], str(r["taxid"]), r.get("organism", ""))
        if i // BATCH_NUC % 50 == 0:
            print(f"records {min(i + BATCH_NUC, len(accs))}/{len(accs)}", flush=True)
    missing = [acc for acc in accs if base(acc) not in record]
    assert not missing, f"{len(missing)} accessions without an NCBI record, e.g. {missing[:5]}"

    # 2. Each taxid's species: the species-rank node of its lineage, or itself.
    species = {}
    taxids = sorted({t for _, t, _ in record.values()})
    for i in range(0, len(taxids), BATCH_TAX):
        root = ET.fromstring(fetch("efetch.fcgi", {"db": "taxonomy", "id": ",".join(taxids[i:i + BATCH_TAX])}, cache))
        for t in root.findall("Taxon"):
            tid, rank = t.findtext("TaxId"), t.findtext("Rank")
            lineage = t.find("LineageEx")
            sp = (tid, t.findtext("ScientificName")) if rank == "species" else next(
                ((n.findtext("TaxId"), n.findtext("ScientificName")) for n in (lineage if lineage is not None else [])
                 if n.findtext("Rank") == "species"), None)
            species[tid] = sp
            for alias in t.findall("AkaTaxIds/TaxId"):       # merged taxids answer under the current one
                species[alias.text] = sp
    nosp = sorted({t for _, t, _ in record.values() if species.get(t) is None})
    assert not nosp, f"taxids without a species: {nosp[:10]}"

    rows = []
    for acc, label in table:
        av, tid, org = record[base(acc)]
        stid, sname = species[tid]
        rows.append(dict(accession=acc, table_label=label, ncbi_accession_version=av, sequence_taxid=tid,
                         ncbi_organism=org, species_taxid=stid, species_name=sname))

    # 3. The user's two rulings, checked against what NCBI returned.
    pcv1 = collections.Counter(r["species_name"] for r in rows if r["table_label"] == "Porcine circovirus 1")
    assert pcv1 == {"Circovirus porcine1": 68, "Porcine circovirus-like virus P1": 45}, pcv1
    chim = collections.Counter((r["species_taxid"], r["species_name"]) for r in rows
                               if r["table_label"] == "Porcine circovirus type 1/2a")
    assert chim == {("720569", "Porcine circovirus type 1/2a"): 4}, chim
    assert not ({r["table_label"] for r in rows if r["species_taxid"] == "720569"} - {"Porcine circovirus type 1/2a"})

    with open(a.out / "species_map.tsv", "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    # The same two-column format as the input, so abundance_profiles.py --strain-db can group by species.
    with open(a.out / "strain_db.species.tsv", "w", newline="") as f:
        for r in rows:
            f.write(f"{r['accession']}\t{r['species_name']}\n")
    by = collections.defaultdict(list)
    for r in rows:
        by[(r["species_taxid"], r["species_name"])].append(r["table_label"])
    with open(a.out / "species_counts.tsv", "w", newline="") as f:
        w = csv.writer(f, delimiter="\t", lineterminator="\n")
        w.writerow(["species_taxid", "species_name", "accessions", "table_labels"])
        for (stid, sname), labels in sorted(by.items(), key=lambda kv: -len(kv[1])):
            w.writerow([stid, sname, len(labels), " | ".join(sorted({repr(x) for x in labels}))])
    summary = dict(input=str(a.strain_db), input_sha256=hashlib.sha256(raw).hexdigest(), rows=len(rows),
                   table_labels=len({r["table_label"] for r in rows}), species=len(by),
                   retrieved=datetime.datetime.now(datetime.timezone.utc).isoformat(timespec="seconds"),
                   source=EUTILS)
    (a.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
