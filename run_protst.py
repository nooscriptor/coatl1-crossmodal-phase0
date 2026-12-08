"""Evaluate the pretrained ProtST joint projection on the historical cohort."""
import argparse
from hashlib import sha256
from pathlib import Path
import json
import platform
import time


HERE = Path(__file__).resolve().parent
MODEL = "mila-intel/ProtST-esm1b"
REVISION = "e8f6eb2106fd35ed89e3f6a333db9208081a092f"
PROTEIN_TOKENIZER = "biohub/esm1b_t33_650M_UR50S"
PROTEIN_TOKENIZER_REVISION = "7b37824baec4d3658e1df7479222a7c79b465b76"
TEXT_TOKENIZER = "microsoft/BiomedNLP-BiomedBERT-base-uncased-abstract"
TEXT_TOKENIZER_REVISION = "d673b8835373c6fa116d6d8006b33d48734e305d"
PROMPTS = {
    "names": ("Mitochondrion", "Nucleus"),
    "structured": ("SUBCELLULAR LOCATION: Mitochondrion", "SUBCELLULAR LOCATION: Nucleus"),
}


def evaluate(config):
    import torch
    import torch.nn.functional as F
    import transformers
    from transformers import AutoModel, AutoTokenizer

    started = time.monotonic()
    cohort = HERE / "cohort.jsonl"
    rows = [json.loads(line) for line in cohort.read_text().splitlines()]
    device = torch.device(config.device)
    options = {"local_files_only": not config.download}
    protein_tokenizer = AutoTokenizer.from_pretrained(
        PROTEIN_TOKENIZER, revision=config.protein_tokenizer_revision, **options)
    text_tokenizer = AutoTokenizer.from_pretrained(
        TEXT_TOKENIZER, revision=config.text_tokenizer_revision, **options)
    model, loading = AutoModel.from_pretrained(
        MODEL, revision=REVISION, trust_remote_code=True, dtype=torch.float32,
        output_loading_info=True, **options,
    )
    if any(loading.values()):
        raise ValueError(f"Checkpoint loading discrepancies: {loading}")
    model.eval().to(device)

    def reference_unit(vectors):
        if not torch.isfinite(vectors).all() or not (torch.linalg.vector_norm(vectors, dim=-1) > 0).all():
            raise ValueError("Invalid ProtST projection")
        return F.normalize(vectors, dim=-1)

    def text_ids(text):
        return [text_tokenizer.cls_token_id, *text_tokenizer.encode(text, add_special_tokens=False)]

    def text_features(texts):
        vectors = []
        for ids in texts:
            batch = torch.tensor([ids], device=device)
            vector = model.text_model(batch, attention_mask=torch.ones_like(batch))["text_feature"]
            vectors.append(vector.float())
        return torch.cat(vectors)

    def protein_features(chunk):
        options = {"pad_to_multiple_of": 64} if config.rotation_vectors else {}
        batch = protein_tokenizer([row["protein"] for row in chunk], padding=True,
                                  truncation=False, return_tensors="pt", **options).to(device)
        token_counts = batch.attention_mask.sum(dim=1).tolist()
        if token_counts != [len(row["protein"]) + 2 for row in chunk] or max(token_counts) > 1024:
            raise ValueError("An eligible sequence was not tokenized residue by residue")
        out = model.protein_model(batch.input_ids, attention_mask=batch.attention_mask)
        return out["protein_feature"].float()

    if config.rotation_vectors:
        import numpy as np

        anchors = sorted((row for row in rows if row["source_role"] == "calibration"
                          and row["protst_eligible"]),
                         key=lambda row: sha256(("procrustes-fit-v1:" + row["id"]).encode()).hexdigest())
        anchor_ids = {row["id"]: text_ids(row["text"]) for row in anchors}
        anchors = [row for row in anchors if len(anchor_ids[row["id"]]) <= model.config.text_config.max_position_embeddings]
        queries = sorted((row for row in rows if row["split"] == "test" and row["protst_eligible"]),
                         key=lambda row: len(row["protein"]))
        if len(anchors) != 283 or len(queries) != 759:
            raise ValueError("The matched calibration or test cohort changed")
        if config.smoke:
            anchors = sorted(anchors, key=lambda row: len(row["protein"]))
            anchors = anchors[:2] + anchors[-2:]
            queries = queries[:2] + queries[-2:]
        anchor_keys = [row["id"] for row in anchors]
        query_keys = [row["id"] for row in queries]
        digest = sha256(cohort.read_bytes()).hexdigest()

        protein_source_meta = None
        if config.reuse_proteins:
            with np.load(config.reuse_proteins) as existing:
                protein_source_meta = json.loads(str(existing["metadata"]))
                if (existing["anchor_ids"].tolist() != anchor_keys or existing["test_ids"].tolist() != query_keys
                        or protein_source_meta["cohort_sha256"] != digest or protein_source_meta["revision"] != REVISION
                        or protein_source_meta["tokenizers"][0] != config.protein_tokenizer_revision):
                    raise ValueError("Existing protein vectors differ from the frozen cohort or configuration")
                anchor_sequence, test_sequence = existing["anchor_sequence"], existing["test_sequence"]

        def encode_proteins(name, selected):
            output = {}
            ordered = sorted(selected, key=lambda row: len(row["protein"]))
            for offset in range(0, len(ordered), config.batch_size):
                chunk = ordered[offset:offset + config.batch_size]
                vectors = protein_features(chunk)
                reference_unit(vectors)
                output.update(zip((row["id"] for row in chunk), vectors.cpu().numpy(), strict=True))
                completed = offset + len(chunk)
                if offset % (25 * config.batch_size) == 0 or completed == len(ordered):
                    print(f"{name}: {completed}/{len(ordered)}", flush=True)
                    if device.type == "mps":
                        torch.mps.empty_cache()
            return np.stack([output[row["id"]] for row in selected])

        with torch.inference_mode():
            anchor_text = text_features([anchor_ids[row["id"]] for row in anchors])
            reference = text_features([text_ids(text) for text in PROMPTS["names"]])
            reference_unit(anchor_text)
            reference_unit(reference)
            print(f"Calibration descriptions: {len(anchors)}", flush=True)
            if protein_source_meta is None:
                anchor_sequence = encode_proteins("Calibration proteins", anchors)
                test_sequence = encode_proteins("Test proteins", queries)
            return {
                "anchor_ids": np.asarray(anchor_keys),
                "test_ids": np.asarray(query_keys),
                "anchor_text": anchor_text.cpu().numpy(),
                "anchor_sequence": anchor_sequence,
                "reference": reference.cpu().numpy(),
                "test_sequence": test_sequence,
                "metadata": json.dumps({"model": MODEL, "revision": REVISION,
                    "cohort_sha256": digest,
                    "dtype": "float32", "device": str(device), "torch": torch.__version__,
                    "transformers": transformers.__version__, "platform": platform.platform(),
                    "batch_size": config.batch_size, "smoke": config.smoke,
                    "tokenizers": [config.protein_tokenizer_revision, config.text_tokenizer_revision],
                    "elapsed_seconds": time.monotonic() - started, "prompts": PROMPTS["names"],
                    "protein_source": protein_source_meta}),
            }

    results = {}
    with torch.inference_mode():
        labels = {name: reference_unit(text_features([text_ids(text) for text in texts]))
                  for name, texts in PROMPTS.items()}
        for split in ("development", "test"):
            eligible = sorted((row for row in rows if row["split"] == split and row["protst_eligible"]),
                              key=lambda row: len(row["protein"]))
            if config.smoke:
                eligible = [part[index] for index in (0, -1) for label in (0, 1)
                            if (part := [row for row in eligible if row["label"] == label])]
            predictions = {name: {} for name in PROMPTS}
            for offset in range(0, len(eligible), config.batch_size):
                chunk = eligible[offset:offset + config.batch_size]
                proteins = reference_unit(protein_features(chunk))
                for name, references in labels.items():
                    classes = (proteins @ references.T).argmax(dim=-1).tolist()
                    predictions[name].update(zip((row["id"] for row in chunk), classes, strict=True))
                completed = offset + len(chunk)
                if offset == 0 or offset // config.batch_size % 25 == 0 or completed == len(eligible):
                    print(f"{split}: {completed}/{len(eligible)}", flush=True)
                if device.type == "mps" and offset // config.batch_size % 25 == 0:
                    torch.mps.empty_cache()
            results[split] = {}
            for name, predicted in predictions.items():
                recall = {}
                for label in (0, 1):
                    ids = [row["id"] for row in eligible if row["label"] == label]
                    recall[label] = sum(predicted[key] == label for key in ids) / len(ids)
                results[split][name] = {
                    "n": len(eligible), "recall": recall,
                    "balanced_accuracy": sum(recall.values()) / 2, "predictions": predicted,
                }
    return {
        "model": MODEL, "revision": getattr(model.config, "_commit_hash", None) or REVISION,
        "protein_tokenizer": [PROTEIN_TOKENIZER, config.protein_tokenizer_revision],
        "text_tokenizer": [TEXT_TOKENIZER, config.text_tokenizer_revision],
        "cohort_sha256": sha256(cohort.read_bytes()).hexdigest(),
        "device": str(device), "torch": torch.__version__, "dtype": "float32",
        "transformers": transformers.__version__, "python": platform.python_version(),
        "platform": platform.platform(), "batch_size": config.batch_size, "smoke": config.smoke,
        "elapsed_seconds": time.monotonic() - started,
        "prompts": PROMPTS, "results": results,
    }


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--device", choices=("mps", "cuda", "cpu"), required=True)
    cli.add_argument("--download", action="store_true")
    cli.add_argument("--batch-size", type=int, default=2)
    cli.add_argument("--smoke", action="store_true", help="Run the shortest and longest example per class and split")
    cli.add_argument("--rotation-vectors", action="store_true", help="Extract raw projections for matched calibration")
    cli.add_argument("--reuse-proteins", type=Path, help="Reuse complete protein vectors and extract text again")
    cli.add_argument("--protein-tokenizer-revision", default=PROTEIN_TOKENIZER_REVISION)
    cli.add_argument("--text-tokenizer-revision", default=TEXT_TOKENIZER_REVISION)
    cli.add_argument("--out", type=Path, required=True)
    config = cli.parse_args()
    if config.batch_size < 1:
        cli.error("--batch-size must be positive")
    if config.reuse_proteins and (not config.rotation_vectors or config.smoke):
        cli.error("--reuse-proteins requires a full --rotation-vectors run")
    result = evaluate(config)
    if config.rotation_vectors:
        import numpy as np
        with config.out.open("xb") as output:
            np.savez_compressed(output, **result)
    else:
        with config.out.open("x") as output:
            json.dump(result, output, indent=2)
            output.write("\n")
