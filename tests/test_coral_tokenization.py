"""CORAL tokenization: the original functions on a small example, and our RNA offsets.

All tests need the CORAL environment and the tokenizer files (no model weights): run them with
``pytest -m coral``.
"""

import pytest

from src.config import load_config

pytestmark = pytest.mark.coral

RNAS = ["ACGTACGGTTAGCNA", "ACGTACGGTTAGCTAGGCTAACGTTAGC"]
PROTEINS = ["MKV", "MKVLAA"]
CLS, SEP, PAD, UNK = "[CLS]", "[SEP]", "[PAD]", "[UNK]"


@pytest.fixture(scope="module")
def tokenizers():
    transformers = pytest.importorskip("transformers")
    from src.coral_pipeline.loading import add_coral_repo

    model_cfg = load_config("coral").model
    add_coral_repo(model_cfg.repo)
    rna = transformers.AutoTokenizer.from_pretrained(model_cfg.rna_encoder, trust_remote_code=True)
    protein = transformers.AutoTokenizer.from_pretrained(model_cfg.protein_encoder)
    return rna, protein


@pytest.fixture(scope="module")
def tokenized(tokenizers):
    """Output of the original ``tokenize_for_inference`` for the two example pairs."""
    from coral.inference import tokenize_for_inference

    rna, protein = tokenizers
    return tokenize_for_inference({"RNA_seqs": RNAS, "Prot_seqs": PROTEINS}, rna, protein)


def test_original_tokenization_of_the_example(tokenizers, tokenized) -> None:
    rna, protein = tokenizers
    rna_tokens = [rna.convert_ids_to_tokens(ids) for ids in tokenized["rna_input_ids"]]
    assert rna_tokens == [
        [CLS, "A", "CGTA", "CGGTTA", "GC", UNK, "A", SEP],
        [CLS, "A", "CGTA", "CGGTTA", "GCTAGG", "CTAA", "CGTTA", "GC", SEP],
    ]
    protein_tokens = [protein.convert_ids_to_tokens(ids) for ids in tokenized["protein_input_ids"]]
    assert protein_tokens == [
        ["<cls>", "M", "K", "V", "<eos>"],
        ["<cls>", "M", "K", "V", "L", "A", "A", "<eos>"],
    ]
    assert tokenized["rna_special_tokens_mask"][0] == [1, 0, 0, 0, 0, 0, 0, 1]


def test_original_collator_pads_each_side_to_its_longest(tokenizers, tokenized) -> None:
    from coral.data import CoralDataCollator

    rna, protein = tokenizers
    features = [{key: values[row] for key, values in tokenized.items()} for row in range(2)]
    batch = CoralDataCollator(rna_tokenizer=rna, protein_tokenizer=protein)(features)

    assert tuple(batch["rna_input_ids"].shape) == (2, 9)
    assert tuple(batch["protein_input_ids"].shape) == (2, 8)
    assert batch["rna_attention_mask"].tolist() == [[1] * 8 + [0], [1] * 9]
    assert batch["protein_attention_mask"].tolist() == [[1] * 5 + [0] * 3, [1] * 8]
    assert batch["rna_input_ids"][0, -1].item() == rna.pad_token_id
    assert batch["protein_input_ids"][0, -3:].tolist() == [protein.pad_token_id] * 3


def test_offsets_line_up_with_the_original_token_ids(tokenizers, tokenized) -> None:
    from src.coral_pipeline.tokenization import rna_offset_mapping

    rna, _ = tokenizers
    offsets = rna_offset_mapping(rna, RNAS)
    assert [len(spans) for spans in offsets] == [len(ids) for ids in tokenized["rna_input_ids"]]
    assert offsets[0] == [(0, 0), (0, 1), (1, 5), (5, 11), (11, 13), (13, 14), (14, 15), (0, 0)]


def test_offsets_give_the_token_text_and_cover_the_sequence(tokenizers, tokenized) -> None:
    from src.coral_pipeline.tokenization import rna_offset_mapping

    rna, _ = tokenizers
    for sequence, ids, spans in zip(
        RNAS, tokenized["rna_input_ids"], rna_offset_mapping(rna, RNAS), strict=True
    ):
        tokens = rna.convert_ids_to_tokens(ids)
        assert spans[0] == spans[-1] == (0, 0)
        assert (tokens[0], tokens[-1]) == (CLS, SEP)
        position = 0
        for token, (start, end) in zip(tokens[1:-1], spans[1:-1], strict=True):
            assert start == position
            assert end > start
            if token == UNK:
                assert end - start == 1
                assert sequence[start:end] == "N"
            else:
                assert sequence[start:end] == token
            position = end
        assert position == len(sequence)


def test_offsets_are_truncated_like_the_token_ids(tokenizers) -> None:
    from coral.inference import tokenize_for_inference

    from src.coral_pipeline.tokenization import rna_offset_mapping

    rna, protein = tokenizers
    limit = 5
    ids = tokenize_for_inference(
        {"RNA_seqs": RNAS, "Prot_seqs": PROTEINS}, rna, protein, max_rna_length=limit
    )["rna_input_ids"]
    offsets = rna_offset_mapping(rna, RNAS, max_length=limit)
    assert [len(spans) for spans in offsets] == [len(row) for row in ids] == [limit, limit]
    assert offsets[1] == [(0, 0), (0, 1), (1, 5), (5, 11), (0, 0)]


def test_offsets_need_a_fast_tokenizer(tokenizers) -> None:
    from src.coral_pipeline.tokenization import rna_offset_mapping

    _, protein = tokenizers
    with pytest.raises(ValueError, match="fast tokenizer"):
        rna_offset_mapping(protein, PROTEINS)
