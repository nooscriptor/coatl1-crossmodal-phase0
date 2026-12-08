"""Generate restartable local caches for Coatl-1 and MiniLM."""
import argparse
import json
from hashlib import sha256
from pathlib import Path
import sys
import time

import numpy as np
import torch

HERE = Path(__file__).resolve().parent
RELEASE = HERE.parents[1]
ROOT = RELEASE.parent
MINILM = "sentence-transformers/all-MiniLM-L6-v2"
MINILM_REVISION = "1110a243fdf4706b3f48f1d95db1a4f5529b4d41"

def pieces(items, cost, cap, length_limit):
    chunk = []
    for item in sorted(items, key=lambda it: len(it[1])):
        width = len(item[1])
        if chunk and (len(chunk) >= cap or (len(chunk) + 1) * width**2 > cost):
            yield chunk
            chunk = []
        if width > length_limit:
            raise ValueError(f"{item[0]} has {width} tokens, above the checkpoint limit")
        chunk.append(item)
    if chunk:
        yield chunk

def run(cohort, views, output, smoke):
    from transformers import AutoModel, AutoTokenizer

    rows = [json.loads(line) for line in cohort.read_text().splitlines()]
    digest = sha256(cohort.read_bytes()).hexdigest()
    device = torch.device("mps")
    for view in views:
        directory = output / view
        directory.mkdir(parents=True, exist_ok=True)
        started = time.monotonic()
        if view == "minilm":
            tokenizer = AutoTokenizer.from_pretrained(MINILM, revision=MINILM_REVISION, local_files_only=True)
            model = AutoModel.from_pretrained(MINILM, revision=MINILM_REVISION, local_files_only=True).eval().to(device)
            encoded = tokenizer([r["text"] for r in rows], truncation=True, max_length=256)["input_ids"]
            cap, cost, limit = 32, 32 * 256**2, 256
            revision = MINILM_REVISION
        else:
            sys.path.insert(0, str(ROOT / "runs/cinque-fonti"))
            from embed_text import restore, OLD, pooled_outputs
            from cuda_extract import chunked_wall
            checkpoint = OLD / "raw/coatl"
            tokenizer = restore.CoatlTokenizer.from_pretrained(checkpoint, local_files_only=True)
            encoded = [restore.encode(r[view], tokenizer) for r in rows]
            cap, cost, limit = 16, 1048576, 32768
            revision = restore.REVISION
            model = restore.load_model(checkpoint, device, torch.bfloat16)
            modeling = sys.modules[restore.CoatlModel.__module__]
            original_attention = modeling._wall_attention_uncached
            def bounded_attention(q, k, v, log_gates, mask, block_size, clamp):
                if q.shape[2] <= 1024:
                    return original_attention(q, k, v, log_gates, mask, block_size, clamp)
                return chunked_wall(q, k, v, log_gates, mask, block_size, clamp)
            modeling._wall_attention_uncached = bounded_attention

        def forward(chunk):
            tokens = [ids for _, ids in chunk]
            with torch.inference_mode():
                if view == "minilm":
                    batch = tokenizer.pad({"input_ids": tokens}, return_tensors="pt").to(device)
                    hidden = model(**batch).last_hidden_state
                    mask = batch.attention_mask.unsqueeze(-1)
                    result = (hidden * mask).sum(1) / mask.sum(1)
                    return torch.nn.functional.normalize(result).cpu().numpy()
                ids, mask = restore.batch_inputs(tokens, tokenizer.pad_token_id, device)
                return pooled_outputs(model, ids, mask)[40].cpu().numpy()

        all_items = sorted(zip((r["id"] for r in rows), encoded, strict=True), key=lambda it: len(it[1]))
        all_items = all_items[:3] + all_items[-3:] if smoke else all_items
        identity = {"cohort": digest, "view": view, "revision": revision, "device": str(device),
                    "smoke": smoke, "maximum_tokens": max(len(ids) for _, ids in all_items)}
        print(identity, flush=True)
        metadata = directory / "identity.json"
        if metadata.exists():
            if json.loads(metadata.read_text()) != identity:
                raise ValueError("Cache identity disagrees")
        else:
            metadata.write_text(json.dumps(identity, indent=2) + "\n")

        pending = []
        done = set()
        for file in sorted(directory.glob("chunk-*.npz")):
            with np.load(file) as archive:
                ids = archive["ids"].tolist()
                if len(ids) != len(archive["vectors"]) or done.intersection(ids):
                    raise ValueError("Malformed or overlapping cache")
                done.update(ids)
        if not done <= {key for key, _ in all_items}:
            raise ValueError("Cache contains unknown IDs")
        part = len(list(directory.glob("chunk-*.npz")))
        for batch in pieces((item for item in all_items if item[0] not in done), cost, cap, limit):
            values = forward(batch)
            if not np.isfinite(values).all():
                raise ValueError("Non-finite representation")
            pending.extend(zip((key for key, _ in batch), values, strict=True))
            if len(pending) >= 32 or len(done) + len(pending) == len(all_items):
                ids, array = zip(*pending, strict=True)
                scratch = directory / "payload.partial"
                with scratch.open("wb") as stream:
                    np.savez_compressed(stream, ids=np.asarray(ids), vectors=np.stack(array))
                scratch.replace(directory / f"chunk-{part:04d}.npz")
                part += 1
                done.update(ids)
                pending = []
                torch.mps.empty_cache()
                print(f"{view}: {len(done)}/{len(all_items)} | {time.monotonic() - started:.1f}s"
                      f" | GPU {torch.mps.driver_allocated_memory() / 1e9:.2f} GB", flush=True)
        if view != "minilm":
            modeling._wall_attention_uncached = original_attention
        del model
        torch.mps.empty_cache()

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--cohort", type=Path, default=RELEASE / "cohort.jsonl")
    cli.add_argument("--views", nargs="+", required=True, choices=("minilm", "protein", "text", "cds"))
    cli.add_argument("--out", type=Path, required=True)
    cli.add_argument("--smoke", action="store_true")
    args = cli.parse_args()
    run(args.cohort, args.views, args.out, args.smoke)
