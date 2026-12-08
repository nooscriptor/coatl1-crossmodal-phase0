"""Export the historical human localization cohort as JSON Lines."""
import json
from hashlib import sha256
from pathlib import Path

from Bio.Seq import Seq


HERE = Path(__file__).resolve().parent
SOURCE = HERE.parent / "runs/fase0-cds-intera/local/cohort.json"
FIELDS = (
    "id", "group", "split", "label", "accession", "gene_id", "transcript",
    "refseq_protein", "ensembl_transcript", "evidence", "cds_sha256",
)
PROTEIN_LIMIT = 1022


def export():
    rows = json.loads(SOURCE.read_text())
    source = [row for row in rows if row["split"] == "source"]
    ordered = sorted(source, key=lambda row: sha256(
        ("procrustes-fit-v1:" + row["id"]).encode()).hexdigest())
    calibration = {row["id"] for row in ordered[:320]}

    records = []
    for row in rows:
        record = {field: row[field] for field in FIELDS}
        protein = str(Seq(row["full"]).translate(cds=True))
        role = None
        if row["split"] == "source":
            role = "calibration" if row["id"] in calibration else "support_pool"
        record.update(source_role=role, cds=row["full"], protein=protein,
                      text=row["text"], protst_eligible=len(protein) <= PROTEIN_LIMIT)
        records.append(json.dumps(record, ensure_ascii=False, sort_keys=True))
    (HERE / "cohort.jsonl").write_text("\n".join(records) + "\n")


if __name__ == "__main__":
    export()
