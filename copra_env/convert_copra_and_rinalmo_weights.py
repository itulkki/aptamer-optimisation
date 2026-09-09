#!/usr/bin/env python3
"""Convert RiNALMo and CoPRA checkpoints from fused FlashAttention QKV weights.

The input directory must contain:
  rinalmo_giga_pretrained.pt
  CoPRA_fold0.ckpt ... CoPRA_fold4.ckpt

The output directory receives files with the same names. This makes it possible
for existing CoPRA configuration and checkpoint-glob settings to keep working.
"""

# Author: GPT 5.6

from __future__ import annotations

import argparse
import re
from collections.abc import Mapping
from pathlib import Path
from typing import Any

import torch

RINALMO_FILENAME = "rinalmo_giga_pretrained.pt"
COPRA_FILENAMES = tuple(f"CoPRA_fold{index}.ckpt" for index in range(5))
CHECKPOINT_WRAPPER_KEYS = ("state_dict", "model_state_dict", "model")
FUSED_QKV_SUFFIX = ".mh_attn.Wqkv.weight"
FUSED_OUTPUT_SUFFIX = ".mh_attn.out_proj.weight"
BLOCK_KEY_PATTERN = re.compile(r"^(.*transformer\.blocks\.(\d+))\.mh_attn\.Wqkv\.weight$")


def parse_arguments() -> argparse.Namespace:
    parser = argparse.ArgumentParser(
        description=(
            "Convert the standalone RiNALMo weights and all five CoPRA "
            "checkpoints for use with use_flash_attn=False."
        )
    )
    parser.add_argument(
        "input_directory",
        type=Path,
        help="Directory containing the original RiNALMo and CoPRA files",
    )
    parser.add_argument(
        "output_directory",
        type=Path,
        help="Directory in which all converted files will be written",
    )
    parser.add_argument(
        "--overwrite",
        action="store_true",
        help="Replace files that already exist in the output directory",
    )
    return parser.parse_args()


def load_checkpoint(path: Path) -> Any:
    if not path.is_file():
        raise FileNotFoundError(f"Required input file is missing: {path}")
    print(f"Loading {path.name}", flush=True)
    return torch.load(path, map_location="cpu")


def locate_state_dict(checkpoint: Any) -> tuple[dict[str, torch.Tensor], str | None]:
    """Return the tensor state_dict and its wrapper key, if it has one."""
    if not isinstance(checkpoint, Mapping):
        raise TypeError(f"Checkpoint is not a mapping: {type(checkpoint).__name__}")

    for wrapper_key in CHECKPOINT_WRAPPER_KEYS:
        candidate = checkpoint.get(wrapper_key)
        if isinstance(candidate, Mapping) and candidate:
            if all(isinstance(value, torch.Tensor) for value in candidate.values()):
                return dict(candidate), wrapper_key

    if checkpoint and all(isinstance(value, torch.Tensor) for value in checkpoint.values()):
        return dict(checkpoint), None

    raise ValueError(
        "Could not find a tensor state_dict. Expected a plain state_dict or "
        "one under state_dict, model_state_dict, or model."
    )


def build_rotary_inv_freq(head_dimension: int, dtype: torch.dtype) -> torch.Tensor:
    """Create RiNALMo's deterministic standard-attention RoPE buffer."""
    if head_dimension <= 0 or head_dimension % 2 != 0:
        raise ValueError(f"Invalid attention head dimension: {head_dimension}")
    exponent = torch.arange(0, head_dimension, 2, dtype=torch.float32) / head_dimension
    inverse_frequency = 1.0 / (10000.0**exponent)
    return inverse_frequency.to(dtype=dtype)


def convert_state_dict(
    source_state_dict: dict[str, torch.Tensor],
    expected_block_count: int = 33,
) -> dict[str, torch.Tensor]:
    """Convert every RiNALMo fused-attention block found in a state_dict."""
    converted = dict(source_state_dict)
    fused_qkv_keys = sorted(
        key for key in source_state_dict if key.endswith(FUSED_QKV_SUFFIX)
    )

    if not fused_qkv_keys:
        raise RuntimeError("No fused RiNALMo Wqkv weights were found")
    if len(fused_qkv_keys) != expected_block_count:
        raise RuntimeError(
            f"Expected {expected_block_count} RiNALMo blocks, found "
            f"{len(fused_qkv_keys)}"
        )

    seen_block_indices: set[int] = set()
    for fused_qkv_key in fused_qkv_keys:
        match = BLOCK_KEY_PATTERN.match(fused_qkv_key)
        if match is None:
            raise RuntimeError(f"Unexpected fused attention key: {fused_qkv_key}")

        block_prefix = match.group(1)
        seen_block_indices.add(int(match.group(2)))
        fused_qkv_weight = source_state_dict[fused_qkv_key]

        if fused_qkv_weight.ndim != 2 or fused_qkv_weight.shape[0] % 3 != 0:
            raise ValueError(
                f"Unexpected Wqkv shape for {fused_qkv_key}: "
                f"{tuple(fused_qkv_weight.shape)}"
            )

        query_weight, key_weight, value_weight = torch.chunk(
            fused_qkv_weight, chunks=3, dim=0
        )
        embedding_dimension = fused_qkv_weight.shape[1]
        output_dimension = query_weight.shape[0]
        if output_dimension != embedding_dimension:
            raise ValueError(
                f"Expected square Q/K/V projections in {fused_qkv_key}, got "
                f"input={embedding_dimension}, output={output_dimension}"
            )

        output_source_key = f"{block_prefix}{FUSED_OUTPUT_SUFFIX}"
        if output_source_key not in source_state_dict:
            raise KeyError(f"Missing output projection: {output_source_key}")

        standard_prefix = f"{block_prefix}.mh_attn.mh_attn"
        converted[f"{standard_prefix}.to_q.weight"] = query_weight.contiguous()
        converted[f"{standard_prefix}.to_k.weight"] = key_weight.contiguous()
        converted[f"{standard_prefix}.to_v.weight"] = value_weight.contiguous()
        converted[f"{standard_prefix}.out_proj.weight"] = source_state_dict[
            output_source_key
        ].contiguous()

        # RiNALMo giga uses 20 heads. Derive the head dimension from the weight
        # shape so the conversion still checks itself rather than hard-coding 64.
        number_of_heads = 20
        if embedding_dimension % number_of_heads != 0:
            raise ValueError(
                f"Embedding dimension {embedding_dimension} is not divisible by "
                f"{number_of_heads} heads"
            )
        head_dimension = embedding_dimension // number_of_heads
        converted[f"{standard_prefix}.rotary_emb.inv_freq"] = build_rotary_inv_freq(
            head_dimension, fused_qkv_weight.dtype
        )

        del converted[fused_qkv_key]
        del converted[output_source_key]

    expected_indices = set(range(expected_block_count))
    if seen_block_indices != expected_indices:
        raise RuntimeError(
            "RiNALMo block indices do not match 0..32. Found: "
            f"{sorted(seen_block_indices)}"
        )

    validate_converted_state_dict(
        converted,
        converted_block_prefixes={
            key[: -len(FUSED_QKV_SUFFIX)] for key in fused_qkv_keys
        },
    )
    return converted


def validate_converted_state_dict(
    state_dict: dict[str, torch.Tensor],
    converted_block_prefixes: set[str],
) -> None:
    """Validate only the RiNALMo blocks converted during this invocation.

    Full CoPRA checkpoints also contain ordinary-attention layers belonging to
    CoPRA itself. Their keys can end in ``to_q.weight`` as well, so counting
    suffixes across the entire checkpoint gives a false failure.
    """
    remaining_fused_keys = [
        f"{block_prefix}{FUSED_QKV_SUFFIX}"
        for block_prefix in converted_block_prefixes
        if f"{block_prefix}{FUSED_QKV_SUFFIX}" in state_dict
    ]
    if remaining_fused_keys:
        raise RuntimeError(
            "Converted blocks still contain fused Wqkv keys: "
            f"{remaining_fused_keys[:3]}"
        )

    target_suffixes = (
        ".mh_attn.mh_attn.to_q.weight",
        ".mh_attn.mh_attn.to_k.weight",
        ".mh_attn.mh_attn.to_v.weight",
        ".mh_attn.mh_attn.out_proj.weight",
        ".mh_attn.mh_attn.rotary_emb.inv_freq",
    )
    missing_target_keys = []
    for block_prefix in sorted(converted_block_prefixes):
        for target_suffix in target_suffixes:
            target_key = f"{block_prefix}{target_suffix}"
            if target_key not in state_dict:
                missing_target_keys.append(target_key)

    if missing_target_keys:
        preview = "\n  ".join(missing_target_keys[:10])
        raise RuntimeError(
            "Converted blocks are missing expected keys:\n  " + preview
        )


def replace_state_dict(
    original_checkpoint: Any,
    wrapper_key: str | None,
    converted_state_dict: dict[str, torch.Tensor],
) -> Any:
    """Preserve Lightning metadata for CoPRA checkpoints."""
    if wrapper_key is None:
        return converted_state_dict
    converted_checkpoint = dict(original_checkpoint)
    converted_checkpoint[wrapper_key] = converted_state_dict
    return converted_checkpoint


def save_checkpoint(checkpoint: Any, output_path: Path, overwrite: bool) -> None:
    if output_path.exists() and not overwrite:
        raise FileExistsError(
            f"Output exists: {output_path}. Use --overwrite to replace it."
        )
    output_path.parent.mkdir(parents=True, exist_ok=True)
    temporary_path = output_path.with_suffix(output_path.suffix + ".temporary")
    torch.save(checkpoint, temporary_path)
    temporary_path.replace(output_path)
    print(
        f"Wrote {output_path.name} "
        f"({output_path.stat().st_size / (1024**3):.2f} GiB)",
        flush=True,
    )


def convert_file(input_path: Path, output_path: Path, overwrite: bool) -> None:
    checkpoint = load_checkpoint(input_path)
    source_state_dict, wrapper_key = locate_state_dict(checkpoint)
    converted_state_dict = convert_state_dict(source_state_dict)
    converted_checkpoint = replace_state_dict(
        checkpoint, wrapper_key, converted_state_dict
    )
    save_checkpoint(converted_checkpoint, output_path, overwrite)
    del checkpoint, source_state_dict, converted_state_dict, converted_checkpoint


def main() -> None:
    arguments = parse_arguments()
    input_directory = arguments.input_directory.resolve()
    output_directory = arguments.output_directory.resolve()

    if input_directory == output_directory:
        raise ValueError(
            "Input and output directories must differ. This prevents accidental "
            "destruction of the original checkpoints."
        )

    filenames = (RINALMO_FILENAME,) + COPRA_FILENAMES
    missing_files = [
        input_directory / filename
        for filename in filenames
        if not (input_directory / filename).is_file()
    ]
    if missing_files:
        raise FileNotFoundError(
            "Required files are missing:\n  "
            + "\n  ".join(str(path) for path in missing_files)
        )

    output_directory.mkdir(parents=True, exist_ok=True)
    for filename in filenames:
        convert_file(
            input_directory / filename,
            output_directory / filename,
            arguments.overwrite,
        )

    print("\nConverted all RiNALMo and CoPRA files successfully.")
    print(f"Use this weights directory: {output_directory}")


if __name__ == "__main__":
    main()