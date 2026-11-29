import csv
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

import Bio
from Bio.Data import PDBData
from Bio.PDB.MMCIF2Dict import MMCIF2Dict

from stage1 import __version__
from stage1.alignment import align_sequences, is_probable_gc, unaligned_query_indices
from stage1.manifest import source_references, verify_sources
from stage1.util import Stage1Error, canonical_digest, read_json, utc_now, write_json


RESIDUE_FIELDS = [
    "pdb_id",
    "entity_id",
    "label_asym_id",
    "auth_asym_id",
    "model_id",
    "label_seq_id",
    "auth_seq_id",
    "insertion_code",
    "gc_position",
    "uniprot_position",
    "expected_residue",
    "deposited_residue",
    "coordinate_status",
    "discrepancy",
]

STRUCTURE_INTERPRETATIONS = {
    "5LJY": "A5-stabilised extended intermediate; not genuine pre-fusion Gc or a proven assay conformation.",
    "5LJZ": "W115H mutant acidic-pH post-fusion trimer used for local comparison; not the assay monomer.",
}

SUGAR_COMPONENTS = {"NAG", "BMA", "MAN", "GAL", "FUC", "FUL", "SIA", "GLC", "NDG", "NGZ"}


@dataclass(frozen=True)
class Reference:
    accession: str
    start: int
    end: int
    sequence: str
    full_sequence: str
    header: str

    def uniprot_position(self, reference_index):
        return self.start + reference_index

    def gc_position(self, reference_index):
        return reference_index + 1


def as_list(value):
    return value if isinstance(value, list) else [value]


def cif_rows(data, category):
    keys = [key for key in data if key.startswith(category + ".")]
    if not keys:
        return []
    columns = [(key.split(".", 1)[1], as_list(data[key])) for key in keys]
    row_count = max(len(values) for _, values in columns)
    return [
        {name: values[index] if index < len(values) else "?" for name, values in columns}
        for index in range(row_count)
    ]


def clean(value):
    return "" if value in (None, ".", "?") else str(value)


def one_letter(mon_id):
    return PDBData.protein_letters_3to1_extended.get(str(mon_id).upper(), "X")


def load_reference(path, source_config):
    lines = Path(path).read_text(encoding="utf-8").splitlines()
    header = next((line for line in lines if line.startswith(">")), "")
    accession = source_config["reference"]["accession"]
    if accession not in header:
        raise Stage1Error(f"FASTA header does not contain {accession}")
    full_sequence = "".join(line.strip() for line in lines if line and not line.startswith(">"))
    start = int(source_config["reference"]["start"])
    end = int(source_config["reference"]["end"])
    sequence = full_sequence[start - 1 : end]
    expected_length = int(source_config["reference"]["expected_length"])
    if len(sequence) != expected_length or end - start + 1 != expected_length:
        raise Stage1Error(f"Reference interval is {len(sequence)} residues, expected {expected_length}")
    return Reference(accession, start, end, sequence, full_sequence, header)


def polymer_sequences(data):
    grouped = defaultdict(list)
    for row in cif_rows(data, "_entity_poly_seq"):
        grouped[row["entity_id"]].append(row)
    sequences = {}
    for entity_id, rows in grouped.items():
        rows.sort(key=lambda row: int(row["num"]))
        sequences[entity_id] = {
            "sequence": "".join(one_letter(row["mon_id"]) for row in rows),
            "rows": rows,
        }
    return sequences


def coordinate_index(data):
    coordinates = defaultdict(list)
    for row in cif_rows(data, "_atom_site"):
        seq_id = clean(row.get("label_seq_id"))
        if not seq_id:
            continue
        key = (row["label_asym_id"], seq_id)
        coordinates[key].append(
            {
                "model_id": clean(row.get("pdbx_PDB_model_num")) or "1",
                "auth_asym_id": clean(row.get("auth_asym_id")),
                "auth_seq_id": clean(row.get("auth_seq_id")),
                "insertion_code": clean(row.get("pdbx_PDB_ins_code")),
                "entity_id": clean(row.get("label_entity_id")),
            }
        )
    return coordinates


def alignment_summary(alignment):
    return {
        "score": alignment.score,
        "identity": round(alignment.identity, 6),
        "reference_coverage": round(alignment.reference_coverage, 6),
        "query_coverage": round(alignment.query_coverage, 6),
        "ambiguous": alignment.ambiguous,
        "aligned_query_blocks": [list(block) for block in alignment.aligned_query_blocks],
        "aligned_reference_blocks": [list(block) for block in alignment.aligned_reference_blocks],
    }


def glycan_annotations(data, entities):
    carbohydrate_entities = {
        row["id"]
        for row in entities
        if row.get("type") == "branched"
        or clean(row.get("pdbx_description")).lower().find("glucopyranose") >= 0
        or clean(row.get("pdbx_description")).lower().find("fucopyranose") >= 0
    }
    nonpoly = [row for row in cif_rows(data, "_pdbx_entity_nonpoly") if clean(row.get("comp_id")).upper() in SUGAR_COMPONENTS]
    carbohydrate_entities.update(row["entity_id"] for row in nonpoly)
    asym_rows = [row for row in cif_rows(data, "_struct_asym") if row.get("entity_id") in carbohydrate_entities]
    carbohydrate_asym = {row["id"] for row in asym_rows}
    connections = []
    for row in cif_rows(data, "_struct_conn"):
        carbohydrate_connection = (
            row.get("ptnr1_label_asym_id") in carbohydrate_asym
            or row.get("ptnr2_label_asym_id") in carbohydrate_asym
            or clean(row.get("ptnr1_label_comp_id")).upper() in SUGAR_COMPONENTS
            or clean(row.get("ptnr2_label_comp_id")).upper() in SUGAR_COMPONENTS
        )
        if carbohydrate_connection:
            connections.append(row)
    return {
        "entity_ids": sorted(carbohydrate_entities),
        "chain_instances": asym_rows,
        "nonpoly_scheme": [
            row for row in cif_rows(data, "_pdbx_nonpoly_scheme") if row.get("entity_id") in carbohydrate_entities
        ],
        "branch_scheme": [
            row for row in cif_rows(data, "_pdbx_branch_scheme") if row.get("entity_id") in carbohydrate_entities
        ],
        "branch_links": [
            row for row in cif_rows(data, "_pdbx_entity_branch_link") if row.get("entity_id") in carbohydrate_entities
        ],
        "connections": connections,
        "assay_occupancy_inference": "not_supported",
    }


def scheme_identifier(row):
    return {
        "auth_asym_id": clean(row.get("pdb_strand_id")),
        "auth_seq_id": clean(row.get("auth_seq_num")),
        "insertion_code": clean(row.get("pdb_ins_code")),
    }


def map_gc_chain(pdb_id, entity_id, chain, entity, alignment, scheme_rows, coordinates, reference):
    rows = []
    discrepancies = []
    coordinate_gaps = []
    sequence_rows = entity["rows"]
    scheme_by_seq = {row["seq_id"]: row for row in scheme_rows}
    for reference_index, expected in enumerate(reference.sequence):
        query_indices = [query for query, ref in alignment.mapping.items() if ref == reference_index]
        if len(query_indices) > 1:
            raise Stage1Error(f"Multiple deposited residues map to {reference.accession}:{reference.uniprot_position(reference_index)}")
        base = {
            "pdb_id": pdb_id,
            "entity_id": entity_id,
            "label_asym_id": chain["id"],
            "auth_asym_id": clean(scheme_rows[0].get("pdb_strand_id")),
            "model_id": "",
            "label_seq_id": "",
            "auth_seq_id": "",
            "insertion_code": "",
            "gc_position": reference.gc_position(reference_index),
            "uniprot_position": reference.uniprot_position(reference_index),
            "expected_residue": expected,
            "deposited_residue": "",
            "coordinate_status": "absent_from_construct",
            "discrepancy": "absent_from_construct",
        }
        if not query_indices:
            rows.append(base)
            discrepancies.append(
                {
                    "type": "absent_from_construct",
                    "uniprot_position": base["uniprot_position"],
                    "gc_position": base["gc_position"],
                    "expected_residue": expected,
                }
            )
            continue
        query_index = query_indices[0]
        sequence_row = sequence_rows[query_index]
        seq_id = sequence_row["num"]
        scheme = scheme_by_seq.get(seq_id)
        if scheme is None:
            raise Stage1Error(f"No poly-seq scheme for {pdb_id} {chain['id']} seq_id {seq_id}")
        deposited = entity["sequence"][query_index]
        coordinate_key = (chain["id"], seq_id)
        observations = coordinates.get(coordinate_key, [])
        status = "observed" if observations else "deposited_without_coordinates"
        discrepancy = "" if deposited == expected else "substitution"
        base.update(scheme_identifier(scheme))
        base.update(
            {
                "model_id": ";".join(sorted({observation["model_id"] for observation in observations})),
                "label_seq_id": seq_id,
                "deposited_residue": deposited,
                "coordinate_status": status,
                "discrepancy": discrepancy,
            }
        )
        rows.append(base)
        if discrepancy:
            discrepancies.append(
                {
                    "type": "substitution",
                    "uniprot_position": base["uniprot_position"],
                    "gc_position": base["gc_position"],
                    "expected_residue": expected,
                    "deposited_residue": deposited,
                    "label_seq_id": seq_id,
                    "auth_seq_id": base["auth_seq_id"],
                    "insertion_code": base["insertion_code"],
                }
            )
        if not observations:
            coordinate_gaps.append(
                {
                    "uniprot_position": base["uniprot_position"],
                    "gc_position": base["gc_position"],
                    "label_seq_id": seq_id,
                    "deposited_residue": deposited,
                }
            )

    mapped_query = set(alignment.mapping)
    first_mapped = min(mapped_query)
    last_mapped = max(mapped_query)
    insertions = []
    terminal_flanking = []
    for query_index in unaligned_query_indices(len(entity["sequence"]), alignment):
        sequence_row = sequence_rows[query_index]
        seq_id = sequence_row["num"]
        scheme = scheme_by_seq.get(seq_id, {})
        region = "internal_insertion" if first_mapped < query_index < last_mapped else (
            "N_terminal_flank" if query_index < first_mapped else "C_terminal_flank"
        )
        record = {
            "region": region,
            "label_seq_id": seq_id,
            "deposited_residue": entity["sequence"][query_index],
            "deposited_mon_id": sequence_row["mon_id"],
            **scheme_identifier(scheme),
        }
        if region == "internal_insertion":
            insertions.append(record)
        else:
            terminal_flanking.append(record)

    expected_positions = set(range(1, len(reference.sequence) + 1))
    actual_positions = {row["gc_position"] for row in rows}
    if len(rows) != len(reference.sequence) or actual_positions != expected_positions:
        raise Stage1Error(f"Incomplete reference accounting for {pdb_id} chain {chain['id']}")
    summary = {
        "pdb_id": pdb_id,
        "entity_id": entity_id,
        "label_asym_id": chain["id"],
        "auth_asym_id": rows[0]["auth_asym_id"],
        "deposited_sequence_length": len(entity["sequence"]),
        "reference_position_count": len(rows),
        "mapped_reference_positions": sum(row["label_seq_id"] != "" for row in rows),
        "observed_reference_positions": sum(row["coordinate_status"] == "observed" for row in rows),
        "deposited_without_coordinate_positions": sum(
            row["coordinate_status"] == "deposited_without_coordinates" for row in rows
        ),
        "absent_reference_positions": sum(row["coordinate_status"] == "absent_from_construct" for row in rows),
        "observed_deposited_residues_including_flanks": sum(
            key[0] == chain["id"] for key in coordinates
        ),
        "sequence_discrepancies": discrepancies,
        "coordinate_gaps": coordinate_gaps,
        "construct_only_insertions": insertions,
        "terminal_flanking_residues": terminal_flanking,
    }
    return rows, summary


def validate_coordinate_identifiers(rows, coordinates_by_pdb):
    checked = 0
    for row in rows:
        if not row["label_seq_id"]:
            continue
        key = (row["label_asym_id"], row["label_seq_id"])
        observations = coordinates_by_pdb[row["pdb_id"]].get(key, [])
        if row["coordinate_status"] == "observed":
            if not observations:
                raise Stage1Error(f"Reported coordinate does not resolve: {row}")
            expected = (row["auth_asym_id"], row["auth_seq_id"], row["insertion_code"])
            observed = {
                (observation["auth_asym_id"], observation["auth_seq_id"], observation["insertion_code"])
                for observation in observations
            }
            if expected not in observed:
                raise Stage1Error(f"Author identifier mismatch for {row['pdb_id']} {key}: {expected} not in {observed}")
            checked += 1
        elif observations:
            raise Stage1Error(f"Residue marked missing has coordinates: {row['pdb_id']} {key}")
    return {"status": "pass", "observed_coordinate_identifiers_checked": checked}


def audit_structure(path, pdb_id, reference):
    data = MMCIF2Dict(str(path))
    entities = cif_rows(data, "_entity")
    sequences = polymer_sequences(data)
    scheme = cif_rows(data, "_pdbx_poly_seq_scheme")
    asym = cif_rows(data, "_struct_asym")
    coordinates = coordinate_index(data)
    entity_descriptions = {row["id"]: clean(row.get("pdbx_description")) for row in entities}
    entity_types = {row["id"]: clean(row.get("type")) for row in entities}
    alignments = {}
    polymer_entities = []
    errors = []
    for entity_id, entity in sequences.items():
        alignment = align_sequences(entity["sequence"], reference.sequence)
        alignments[entity_id] = alignment
        probable_metrics = alignment.reference_coverage >= 0.5 and alignment.identity >= 0.7
        if alignment.ambiguous and probable_metrics:
            errors.append(f"Ambiguous Gc alignment for {pdb_id} entity {entity_id}")
        polymer_entities.append(
            {
                "entity_id": entity_id,
                "description": entity_descriptions.get(entity_id, ""),
                "type": entity_types.get(entity_id, ""),
                "deposited_sequence_length": len(entity["sequence"]),
                "reference_alignment": alignment_summary(alignment),
                "selected_as_gc": is_probable_gc(alignment),
            }
        )

    chain_instances = []
    residue_rows = []
    gc_chain_summaries = []
    for chain in asym:
        entity_id = chain.get("entity_id")
        if entity_id not in sequences:
            continue
        entity_scheme = [row for row in scheme if row["asym_id"] == chain["id"]]
        auth_chains = sorted({clean(row.get("pdb_strand_id")) for row in entity_scheme})
        chain_record = {
            "entity_id": entity_id,
            "label_asym_id": chain["id"],
            "auth_asym_ids": auth_chains,
            "deposited_sequence_length": len(sequences[entity_id]["sequence"]),
            "observed_deposited_residues": sum(key[0] == chain["id"] for key in coordinates),
            "selected_as_gc": is_probable_gc(alignments[entity_id]),
        }
        chain_instances.append(chain_record)
        if chain_record["selected_as_gc"]:
            mapped_rows, summary = map_gc_chain(
                pdb_id,
                entity_id,
                chain,
                sequences[entity_id],
                alignments[entity_id],
                entity_scheme,
                coordinates,
                reference,
            )
            residue_rows.extend(mapped_rows)
            gc_chain_summaries.append(summary)

    if not gc_chain_summaries:
        errors.append(f"No unambiguous Gc chain identified in {pdb_id}")
    revision_dates = as_list(data.get("_pdbx_audit_revision_history.revision_date", []))
    audit = {
        "pdb_id": pdb_id,
        "structural_interpretation": STRUCTURE_INTERPRETATIONS.get(pdb_id, "Not declared"),
        "assay_conformation_inference": "not_supported",
        "archive_revision_dates": [value for value in revision_dates if clean(value)],
        "entities": entities,
        "polymer_entities": polymer_entities,
        "polymer_chain_instances": chain_instances,
        "gc_chains": gc_chain_summaries,
        "deposited_glycan_annotations": glycan_annotations(data, entities),
        "errors": errors,
    }
    return audit, residue_rows, coordinates


def write_residue_map(path, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=RESIDUE_FIELDS, delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def run_audit(root):
    root = Path(root)
    source_config = read_json(root / "config" / "sources.json")
    required = list(source_config["sources"])
    verified = verify_sources(root, required)
    accession = source_config["reference"]["accession"]
    reference = load_reference(verified[accession].path, source_config)
    references = source_references(verified)
    run_id = "audit-" + canonical_digest(
        {"sources": {key: value["sha256"] for key, value in references.items()}, "reference": source_config["reference"]}
    )[:16]
    output_dir = root / "artifacts" / "stage1" / run_id
    all_rows = []
    structures = []
    coordinates_by_pdb = {}
    for pdb_id, source in source_config["sources"].items():
        if source["kind"] != "mmcif":
            continue
        audit, rows, coordinates = audit_structure(verified[pdb_id].path, pdb_id, reference)
        structures.append(audit)
        all_rows.extend(rows)
        coordinates_by_pdb[pdb_id] = coordinates
    validation = validate_coordinate_identifiers(all_rows, coordinates_by_pdb)
    errors = [error for structure in structures for error in structure["errors"]]
    validation["errors"] = errors
    if errors:
        validation["status"] = "fail"
    validation["reference_positions_per_gc_chain"] = len(reference.sequence)
    target_audit = {
        "schema_version": 1,
        "run_id": run_id,
        "generated_at": utc_now(),
        "status": "fail" if errors else "pass",
        "software": {"stage1": __version__, "biopython": Bio.__version__},
        "alignment_method": {
            "library": "Bio.Align.PairwiseAligner",
            "mode": "global",
            "match_score": 2,
            "mismatch_score": -1,
            "internal_open_gap_score": -3,
            "internal_extend_gap_score": -0.5,
            "end_gap_score": 0,
            "ambiguity_policy": "flag_equal_score_mappings_with_different_reference_projection",
        },
        "reference": {
            "accession": accession,
            "start": reference.start,
            "end": reference.end,
            "length": len(reference.sequence),
            "full_precursor_length": len(reference.full_sequence),
            "fasta_header": reference.header,
        },
        "source_references": references,
        "structures": structures,
        "validation": validation,
        "assay_claims_source": "config/assay_claims.json",
    }
    write_json(output_dir / "target_audit.json", target_audit)
    write_residue_map(output_dir / "residue_map.tsv", all_rows)
    write_json(
        root / "artifacts" / "stage1" / "latest.json",
        {"run_id": run_id, "path": output_dir.relative_to(root).as_posix(), "updated_at": utc_now()},
    )
    return target_audit, all_rows, output_dir
