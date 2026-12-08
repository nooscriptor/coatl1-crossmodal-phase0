"""Recompute the original ProtST test scores with both published prompts."""
import json
import sys
import numpy as np
import torch
from huggingface_hub import hf_hub_download
from transformers import AutoConfig, AutoTokenizer
from transformers.dynamic_module_utils import get_class_from_dynamic_module

from run_audit import HERE, RELEASE, evaluate_margins
from score import normalize

sys.path.insert(0, str(RELEASE))
from run_protst import MODEL, PROMPTS, REVISION, TEXT_TOKENIZER, TEXT_TOKENIZER_REVISION

def load_encoder():
    torch.set_num_threads(2)
    config = AutoConfig.from_pretrained(MODEL, revision=REVISION, local_files_only=True, trust_remote_code=True)
    model_type = get_class_from_dynamic_module("modeling_protst.BertForPubMed", MODEL,
        revision=REVISION, local_files_only=True)
    checkpoint = hf_hub_download(MODEL, "pytorch_model.bin", revision=REVISION, local_files_only=True)
    weights = torch.load(checkpoint, weights_only=True, mmap=True, map_location="cpu")
    text_encoder = model_type(config.text_config)
    text_encoder.load_state_dict({key.removeprefix("text_model."): weight.float()
                                 for key, weight in weights.items() if key.startswith("text_model.")},
                                strict=True, assign=True)
    text_encoder.eval()
    tokenizer = AutoTokenizer.from_pretrained(TEXT_TOKENIZER, revision=TEXT_TOKENIZER_REVISION, local_files_only=True)
    return text_encoder, tokenizer

def prompt_scores():
    text_encoder, tokenizer = load_encoder()
    records = [json.loads(line) for line in (RELEASE / "cohort.jsonl").read_text().splitlines()]
    targets = {r["id"]: r["label"] for r in records if r["split"] == "test" and r["protst_eligible"]}
    archived = json.loads((RELEASE / "protst-results.json").read_text())["results"]["test"]
    results, margins = {}, {}
    with np.load(RELEASE / "protst-rotation-vectors.npz") as file, torch.inference_mode():
        ids = file["test_ids"].tolist()
        assert set(ids) == set(targets)
        labels = np.array([targets[key] for key in ids])
        sequences = normalize(file["test_sequence"].astype(float))
        references = normalize(file["reference"].astype(float))
        for variant, device, padded in (("cpu", "cpu", False), ("cpu_padded", "cpu", True),
                                         ("mps_unpadded", "mps", False), ("mps_padded", "mps", True)):
            text_encoder.to(device)
            results[variant] = {}
            for prompt, names in PROMPTS.items():
                text = []
                for name in names:
                    ids_with_cls = [tokenizer.cls_token_id, *tokenizer.encode(name, add_special_tokens=False)]
                    tokens = torch.tensor([ids_with_cls], device=device)
                    mask = torch.ones_like(tokens)
                    if padded:
                        pad = (-len(ids_with_cls)) % 32
                        tokens = torch.nn.functional.pad(tokens, (0, pad), value=tokenizer.pad_token_id)
                        mask = torch.nn.functional.pad(mask, (0, pad))
                    text.append(text_encoder(tokens, attention_mask=mask)["text_feature"].cpu().numpy()[0])
                enc = normalize(np.asarray(text, dtype=float))
                margin = (enc[0] - enc[1]) @ sequences.T
                metrics = {k: v for k, v in evaluate_margins(margin[None], labels).items() if not k.startswith("per_")}
                metrics["native_disagreements"] = sum(archived[prompt]["predictions"][key] != int(score < 0)
                                                       for key, score in zip(ids, margin, strict=True))
                if prompt == "names":
                    metrics["cosine_to_previous_mps_references"] = (enc * references).sum(1).tolist()
                if variant == "mps_unpadded" and metrics["native_disagreements"]:
                    raise ValueError(f"{prompt}: {metrics['native_disagreements']} archived predictions differ")
                results[variant][prompt] = metrics
                margins[f"{variant}_{prompt}"] = margin
    return results, {"ids": np.array(ids), "labels": labels, **margins}

if __name__ == "__main__":
    stats, raw = prompt_scores()
    with (HERE / "protst-prompt-margins.json").open("x") as handle:
        json.dump(stats, handle, indent=2)
        handle.write("\n")
    np.savez_compressed(HERE / "protst-prompt-margins.npz", **raw)
