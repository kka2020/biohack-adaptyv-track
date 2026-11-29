from dataclasses import dataclass

from Bio.Align import PairwiseAligner


@dataclass(frozen=True)
class SequenceAlignment:
    score: float
    mapping: dict
    matches: int
    identity: float
    reference_coverage: float
    query_coverage: float
    ambiguous: bool
    aligned_query_blocks: tuple
    aligned_reference_blocks: tuple


def project_alignment(alignment):
    mapping = {}
    query_blocks = []
    reference_blocks = []
    for query_block, reference_block in zip(*alignment.aligned):
        query_start, query_end = (int(value) for value in query_block)
        reference_start, reference_end = (int(value) for value in reference_block)
        if query_end - query_start != reference_end - reference_start:
            raise ValueError("Aligned blocks have different lengths")
        query_blocks.append((query_start, query_end))
        reference_blocks.append((reference_start, reference_end))
        for offset in range(query_end - query_start):
            mapping[query_start + offset] = reference_start + offset
    return mapping, tuple(query_blocks), tuple(reference_blocks)


def summarize_alignment(query, reference, alignment):
    mapping, query_blocks, reference_blocks = project_alignment(alignment)
    matches = sum(query[query_index] == reference[reference_index] for query_index, reference_index in mapping.items())
    return {
        "mapping": mapping,
        "matches": matches,
        "identity": matches / len(mapping) if mapping else 0.0,
        "reference_coverage": len(set(mapping.values())) / len(reference) if reference else 0.0,
        "query_coverage": len(mapping) / len(query) if query else 0.0,
        "aligned_query_blocks": query_blocks,
        "aligned_reference_blocks": reference_blocks,
    }


def align_sequences(query, reference):
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -1
    aligner.internal_open_gap_score = -3
    aligner.internal_extend_gap_score = -0.5
    aligner.end_gap_score = 0
    alignments = aligner.align(query, reference)
    best = alignments[0]
    summary = summarize_alignment(query, reference, best)
    ambiguous = False
    try:
        alternative = alignments[1]
    except IndexError:
        alternative = None
    if alternative is not None and alternative.score == best.score:
        alternative_mapping, _, _ = project_alignment(alternative)
        ambiguous = alternative_mapping != summary["mapping"]
    return SequenceAlignment(
        score=float(best.score),
        ambiguous=ambiguous,
        **summary,
    )


def unaligned_query_indices(query_length, alignment):
    return [index for index in range(query_length) if index not in alignment.mapping]


def is_probable_gc(alignment):
    return alignment.reference_coverage >= 0.5 and alignment.identity >= 0.7 and not alignment.ambiguous
