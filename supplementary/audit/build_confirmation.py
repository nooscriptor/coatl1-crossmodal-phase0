"""Build the frozen human confirmation cohort from local public snapshots."""
import argparse
from collections import defaultdict
import gzip
import json
from pathlib import Path
import re
import subprocess
import sys
import tempfile

from run_audit import RELEASE, ROOT

OLD = ROOT / "runs/ac61764a-448a-4234-901a-251d27effa0c"
sys.path.insert(0, str(OLD))
import census

def new_candidates(legacy):
    census.TARGETS = {"SL-0243": 0, "SL-0091": 1}
    census.CLASS_WORDS = (r"\b(?:secret\w*|extracellular\w*)\b",
                          r"\b(?:cytosol\w*|cytoplasm\w*)\b")
    raw = OLD / "raw"
    with gzip.open(raw / "uniprot-human-v.json.gz", "rt") as handle:
        entries = json.load(handle)["results"]
    vocabulary = json.loads((raw / "uniprot-locations.json").read_text())["results"]
    locations = census.location_classes(vocabulary)
    synonyms = {s for v in vocabulary if v["id"] in census.TARGETS for s in v.get("synonyms", [])}
    symbols = {census.symbol_key(s) for e in entries for s in census.name_values(e.get("genes", []))
               if not s.islower()}
    transcripts, _ = census.mane_records(raw)
    excluded = {r["gene_id"] for r in legacy}
    by_gene = defaultdict(list)
    for entry in entries:
        if entry["organism"]["taxonId"] != 9606 or not entry["entryType"].startswith("UniProtKB reviewed"):
            raise ValueError("Expected reviewed human records")
        comments = entry.get("comments", [])
        label, reason, evidence = census.classify_location(comments, locations)
        if reason:
            continue
        gids = {x["id"] for x in entry.get("uniProtKBCrossReferences", []) if x["database"] == "GeneID"}
        if len(gids) != 1:
            continue
        gene = next(iter(gids))
        if gene in excluded or gene not in transcripts:
            continue
        row, cds, published, _ = transcripts[gene]
        protein = entry["sequence"]["value"]
        if len(cds) < 384 or census.verify_cds(cds, protein, published):
            continue
        accession = entry["primaryAccession"]
        aliases = {accession, entry["uniProtkbId"], row["symbol"], row["name"],
                   *entry.get("secondaryAccessions", []), *census.name_values(entry.get("genes", [])),
                   *census.name_values(entry.get("proteinDescription", {}))}
        functions = [t["value"] for c in comments if c["commentType"] == "FUNCTION" for t in c.get("texts", [])]
        text = census.clean_function(functions, aliases, synonyms, symbols)
        if len(re.findall(r"[A-Za-z]+", text)) < 12:
            continue
        by_gene[gene].append({"id": accession, "gene_id": gene, "label": label, "evidence": evidence,
                             "protein": protein, "dna": cds[:384], "cds": cds, "text": text})
    return [min(items, key=lambda x: x["id"]) for items in by_gene.values()
            if len({item["label"] for item in items}) == 1]

def build(directory):
    legacy = [json.loads(line) for line in (RELEASE / "cohort.jsonl").read_text().splitlines()]
    old = [{**r, "id": "legacy_" + r["id"], "dna": r["cds"][:384]} for r in legacy]
    new = new_candidates(legacy)
    all_rows = old + new
    with tempfile.TemporaryDirectory(prefix="coatl-confirmation-") as tmp:
        tmp = Path(tmp)
        fasta, hits = tmp / "cohort.faa", tmp / "homology.tsv"
        with fasta.open("w") as out:
            for row in all_rows:
                out.write(f'>{row["id"]}\n{row["protein"]}\n')
        subprocess.run([str(OLD / ".bin/mmseqs/bin/mmseqs"), "easy-search", str(fasta), str(fasta),
                        str(hits), str(tmp / "work"), "--min-seq-id", "0.3", "-c", "0.8",
                        "--cov-mode", "0", "--max-seqs", "10000", "-s", "7.5", "--threads", "4",
                        "--format-output", "query,target", "-v", "1"], check=True)
        with hits.open() as handle:
            groups = census.components(all_rows, (line.strip().split("\t") for line in handle if line.strip()))
    by_id = {r["id"]: r for r in new}
    classes = [[], []]
    for group in groups:
        if any(key.startswith("legacy_") for key in group):
            continue
        records = [by_id[key] for key in group]
        labels = {row["label"] for row in records}
        if len(labels) != 1:
            continue
        chosen = min(records, key=lambda row: row["id"])
        classes[chosen["label"]].append({**chosen, "group": group[0]})
    counts = list(map(len, classes))
    print("Eligible independent groups per class:", counts, flush=True)
    if min(counts) < 120:
        raise ValueError("Prespecified minimum confirmation cohort size was not met")
    test_count = min(min(counts) - 60, 120)
    directory.mkdir(parents=True, exist_ok=True)
    inference, support, test = [], [], []
    for group in classes:
        group.sort(key=lambda r: census.digest("coatl-confirm-secreted-v1:" + r["id"]))
        for i, row in enumerate(group[:60 + test_count]):
            record = {key: row[key] for key in ("id", "protein", "text", "cds")}
            inference.append(record)
            target = support if i < 60 else test
            target.append({"id": row["id"], "group": row["group"], "label": row["label"]})
    inference.sort(key=lambda r: census.digest("coatl-confirm-inference-v1:" + r["id"]))
    for name, payload in (("inputs.jsonl", inference), ("support.jsonl", support), ("test-labels.jsonl", test)):
        with (directory / name).open("x") as handle:
            for row in payload:
                handle.write(json.dumps(row) + "\n")

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, required=True)
    build(cli.parse_args().out)
