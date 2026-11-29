import csv
import io
from pathlib import Path

from stage1.evidence import load_residue_map
from stage1.manifest import verify_sources
from stage1.structure.policy_evidence import PolicyEvidenceBuilder, load_source_variants
from stage1.structure.coordinates import (
    BACKBONE_ATOMS,
    CUTOFFS,
    MODEL_ALTLOC_POLICY,
    POLICY_ID,
    compute_a5_contacts,
    external_polymer_contacts,
    load_structure,
    local_backbone_comparison,
    nearest_residue,
    residue_contact_graph,
    rounded,
    sasa_contexts,
    validate_contact_round_trip,
    validate_nested_contacts,
)
from stage1.util import Stage1Error, atomic_write, read_json, sha256_file, write_json


PDB_IDS = ("5LJY", "5LJZ")
CONTACT_FIELDS = [
    "pdb_id",
    "cutoff_angstrom",
    "model_id",
    "gc_entity_id",
    "gc_label_asym_id",
    "gc_auth_asym_id",
    "gc_label_seq_id",
    "gc_auth_seq_id",
    "gc_insertion_code",
    "gc_position",
    "uniprot_position",
    "gc_mapping_status",
    "gc_comp_id",
    "gc_atom_id",
    "gc_auth_atom_id",
    "gc_altloc_id",
    "a5_entity_id",
    "a5_label_asym_id",
    "a5_auth_asym_id",
    "a5_label_seq_id",
    "a5_auth_seq_id",
    "a5_insertion_code",
    "a5_comp_id",
    "a5_atom_id",
    "a5_auth_atom_id",
    "a5_altloc_id",
    "distance_angstrom",
    "model_altloc_policy",
    "source_sha256",
]
PATCH_COMPARISON_FIELDS = [
    "pdb_id",
    "patch_id",
    "site",
    "definition_type",
    "contact_cutoff_angstrom",
    "evidence_basis_for_this_structure",
    "definition_residue_count",
    "ordered_residue_count",
    "missing_coordinate_residue_count",
    "ordered_gc_positions",
    "missing_gc_positions",
    "sasa_deposited_model_sum_A2",
    "sasa_without_glycans_sum_A2",
    "glycan_sasa_delta_sum_A2",
    "sasa_without_a5_sum_A2",
    "a5_masking_delta_sum_A2",
    "nearest_deposited_glycan_distance_A",
    "surface_graph_nodes_4.0",
    "surface_graph_edges_4.0",
    "surface_graph_components_4.0",
    "surface_graph_largest_fraction_4.0",
    "surface_graph_nodes_4.5",
    "surface_graph_edges_4.5",
    "surface_graph_components_4.5",
    "surface_graph_largest_fraction_4.5",
    "surface_graph_nodes_5.0",
    "surface_graph_edges_5.0",
    "surface_graph_components_5.0",
    "surface_graph_largest_fraction_5.0",
    "same_gc_chain_non_patch_contacts_5.0",
    "other_polymer_chain_contacts_4.0",
    "other_polymer_chain_contacts_4.5",
    "other_polymer_chain_contacts_5.0",
    "other_domain_dependence",
    "cleaned_target_dependent_fields_status",
    "policy_raw_sidechain_edge_count",
    "local_backbone_comparison_status",
    "local_backbone_rmsd_A",
    "local_backbone_paired_atoms",
    "conformation_dependent_risk_codes",
]


def cutoff_label(cutoff):
    return f"{float(cutoff):.1f}"


def mappings_by_position(rows, pdb_id):
    result = {}
    for row in rows:
        if row["pdb_id"] != pdb_id:
            continue
        position = int(row["gc_position"])
        if position in result:
            raise Stage1Error(f"Duplicate Gc mapping for {pdb_id} position {position}")
        result[position] = row
    return result


def audit_by_pdb(target_audit):
    structures = {structure["pdb_id"]: structure for structure in target_audit["structures"]}
    missing = set(PDB_IDS) - set(structures)
    if missing:
        raise Stage1Error(f"Reference audit is missing structures: {sorted(missing)}")
    return structures


def validate_source_audit(target_audit, verified):
    if target_audit.get("status") != "pass" or target_audit.get("validation", {}).get("status") != "pass":
        raise Stage1Error("The reference audit must pass before structure analysis")
    for pdb_id, source in verified.items():
        reference = target_audit.get("source_references", {}).get(pdb_id, {})
        if reference.get("sha256") != source.sha256:
            raise Stage1Error(f"Current {pdb_id} snapshot differs from the reference audit")


def chain_evidence(audit, entity_id):
    if entity_id is None:
        return []
    return [
        {
            "entity_id": chain["entity_id"],
            "label_asym_id": chain["label_asym_id"],
            "auth_asym_ids": chain.get("auth_asym_ids", []),
        }
        for chain in audit.get("polymer_chain_instances", [])
        if chain["entity_id"] == entity_id
    ]


def contact_document(structures, residue_rows, audits):
    structure_records = []
    total_round_trip = 0
    for pdb_id in PDB_IDS:
        structure = structures[pdb_id]
        contacts = compute_a5_contacts(structure, residue_rows)
        nested = validate_nested_contacts(contacts)
        if nested["status"] != "pass":
            raise Stage1Error(f"Nested A5 contact validation failed for {pdb_id}")
        checked = 0
        for cutoff_contacts in contacts.values():
            for row in cutoff_contacts:
                validate_contact_round_trip(row, structure)
                checked += 1
        total_round_trip += checked
        structure_records.append(
            {
                "pdb_id": pdb_id,
                "source_sha256": structure.source_sha256,
                "selected_model_id": structure.model_id,
                "gc_identification": {
                    "method": "existing deposited-entity sequence alignment to UniProt Gc 649-1105 in target_audit.json",
                    "entity_id": structure.gc_entity_id,
                    "label_asym_id": structure.gc_label_asym_id,
                    "chains": chain_evidence(audits[pdb_id], structure.gc_entity_id),
                },
                "a5_identification": {
                    "method": "normalized deposited _entity.pdbx_description exactly matching scFvA5 or A5",
                    "entity_id": structure.a5_entity_id,
                    "status": "identified" if structure.a5_entity_id is not None else "absent",
                    "chains": chain_evidence(audits[pdb_id], structure.a5_entity_id),
                },
                "cutoffs": {
                    cutoff_label(cutoff): {
                        "contact_count": len(contacts[cutoff]),
                        "contacts": contacts[cutoff],
                    }
                    for cutoff in CUTOFFS
                },
                "nested_contact_validation": nested,
                "round_trip_validation": {"status": "pass", "reported_rows_checked": checked},
            }
        )
    return {
        "schema_version": 1,
        "analysis": "Gc-A5 heavy-atom minimum-distance residue-pair contacts before A5 removal",
        "status": "recorded",
        "deterministic": True,
        "cutoffs_angstrom": list(CUTOFFS),
        "coordinate_policy": {
            "id": POLICY_ID,
            "description": MODEL_ALTLOC_POLICY,
            "distance": "minimum over all selected heavy-atom pairs for each deposited Gc/A5 residue pair",
            "inclusion": "distance <= cutoff before output rounding",
            "biological_assembly_expansion": False,
        },
        "structures": structure_records,
        "validation": {
            "status": "pass",
            "reported_rows_round_trip_checked": total_round_trip,
            "identifier_scope": "archive and author chain/residue IDs, insertion codes, atom IDs and altlocs in the selected source model",
        },
        "selection_performed": False,
        "limitations": [
            "Contacts describe deposited coordinates only and do not establish assay conformation or binding energetics.",
            "Unmapped Gc construct residues have null Gc and UniProt positions and cannot define a reference-projected patch.",
            "5LJZ has no deposited A5 entity in the source audit; empty 5LJZ contacts are absence of that complex, not absence of the Gc site.",
            "The representative contact summary uses the declared representative model/altloc policy; complete deposited model/altloc contact maps are reported separately. No biological-assembly expansion is performed.",
        ],
    }, {record["pdb_id"]: record["cutoffs"] for record in structure_records}


def range_positions(claim):
    if len(claim.get("ranges", [])) != 1:
        raise Stage1Error(f"Expected one mapped range for {claim['id']}")
    mapped_range = claim["ranges"][0]
    return list(range(int(mapped_range["gc_start"]), int(mapped_range["gc_end"]) + 1))


def make_patch_definitions(site_evidence, contact_cutoffs, variant_contacts=None):
    claims = {claim["id"]: claim for claim in site_evidence["claims"]}
    required = {"3D8_mapped_peptide", "3D8_i_strand", "3D8_key_residues"}
    if not required <= set(claims):
        raise Stage1Error(f"Site evidence is missing definitions: {sorted(required - set(claims))}")
    definitions = []
    for claim_id, definition_type in (
        ("3D8_mapped_peptide", "full_mapped_peptide"),
        ("3D8_i_strand", "shorter_i_strand"),
        ("3D8_key_residues", "key_residues"),
    ):
        claim = claims[claim_id]
        positions = (
            range_positions(claim)
            if claim.get("ranges")
            else sorted(int(position["gc_position"]) for position in claim["positions"])
        )
        definitions.append(
            {
                "patch_id": claim_id,
                "site": "3D8",
                "definition_type": definition_type,
                "gc_positions": positions,
                "source_claim_id": claim_id,
                "evidence_type": claim["evidence_type"],
                "observed_atomic_contact_map": False,
                "contact_cutoff_angstrom": None,
            }
        )
    origin = contact_cutoffs["5LJY"]
    for cutoff in CUTOFFS:
        contacts = origin[cutoff_label(cutoff)]["contacts"]
        representative_positions = sorted({row["gc_position"] for row in contacts if row["gc_position"] is not None})
        variant_positions = (
            variant_contacts["5LJY"]["union_gc_positions_by_cutoff"][str(cutoff)]
            if variant_contacts is not None
            else representative_positions
        )
        positions = sorted(set(representative_positions) | set(variant_positions))
        unmapped = [
            {
                "gc_entity_id": row["gc_entity_id"],
                "gc_label_asym_id": row["gc_label_asym_id"],
                "gc_auth_asym_id": row["gc_auth_asym_id"],
                "gc_label_seq_id": row["gc_label_seq_id"],
                "gc_auth_seq_id": row["gc_auth_seq_id"],
                "gc_insertion_code": row["gc_insertion_code"],
            }
            for row in contacts
            if row["gc_position"] is None
        ]
        definitions.append(
            {
                "patch_id": f"A5_contacts_{cutoff_label(cutoff)}",
                "site": "A5/3G1",
                "definition_type": "A5_observed_contact_set",
                "gc_positions": positions,
                "source_claim_id": "A5_complex",
                "evidence_type": "experimentally_observed_antibody_complex",
                "observed_atomic_contact_map": True,
                "origin_pdb_id": "5LJY",
                "contact_cutoff_angstrom": cutoff,
                "origin_contact_count": len(contacts),
                "representative_model_gc_positions": representative_positions,
                "all_model_altloc_union_gc_positions": variant_positions,
                "model_altloc_classification": variant_contacts["5LJY"]["model_altloc_classification_consistency"][str(cutoff)] if variant_contacts is not None else "not_evaluated",
                "unmapped_contact_residues": unmapped,
                "cross_structure_policy": "reference-mapped comparison in 5LJZ; not an observed 5LJZ A5 contact footprint",
            }
        )
    return definitions


def mapping_identity(row):
    fields = (
        "pdb_id",
        "entity_id",
        "label_asym_id",
        "auth_asym_id",
        "label_seq_id",
        "auth_seq_id",
        "insertion_code",
        "gc_position",
        "uniprot_position",
        "expected_residue",
        "deposited_residue",
        "coordinate_status",
        "discrepancy",
    )
    result = {field: row.get(field, "") for field in fields}
    for field in ("gc_position", "uniprot_position"):
        if result[field] != "":
            result[field] = int(result[field])
    return result


def validate_mapping_residue(row, residue):
    if residue is None:
        return
    expected = {
        "entity_id": row["entity_id"],
        "label_asym_id": row["label_asym_id"],
        "auth_asym_id": row["auth_asym_id"],
        "label_seq_id": row["label_seq_id"],
        "auth_seq_id": row["auth_seq_id"],
        "insertion_code": row["insertion_code"],
    }
    observed = residue.identity()
    mismatches = [field for field in expected if expected[field] != observed[field]]
    if mismatches:
        raise Stage1Error(f"Patch mapping does not round-trip to source coordinates at {mismatches}: {row}")


def subtract(second, first):
    if second is None or first is None:
        return None
    return rounded(second - first)


def exposure_summary(residue_metrics, key):
    values = [row[key] for row in residue_metrics if row[key] is not None]
    if not values:
        return {"ordered_residue_value_count": 0, "sum_A2": None, "mean_A2": None}
    return {
        "ordered_residue_value_count": len(values),
        "sum_A2": rounded(sum(values)),
        "mean_A2": rounded(sum(values) / len(values)),
    }


def risk_facts(pdb_id):
    common = [
        {
            "code": "assay_conformation_unknown",
            "fact": "Deposited coordinates do not establish the assay conformation.",
            "automatic_site_rejection": False,
        }
    ]
    if pdb_id == "5LJY":
        return common + [
            {
                "code": "A5_stabilised_extended_intermediate",
                "fact": "5LJY is A5-stabilised and is not genuine pre-fusion Gc or a proven assay conformation.",
                "automatic_site_rejection": False,
            }
        ]
    return common + [
        {
            "code": "W115H_post_fusion_trimer_local_comparison_only",
            "fact": "5LJZ is a W115H post-fusion trimer used for local comparison, not the assay monomer.",
            "automatic_site_rejection": False,
        },
        {
            "code": "trimer_specific_occlusion_conformation_dependent",
            "fact": "Trimer-specific occlusion may be conformation-dependent and is not an automatic site rejection; assembly-expanded occlusion was not computed.",
            "automatic_site_rejection": False,
        },
    ]


def compute_patch_metrics(structure, definition, mappings, contexts):
    positions = definition["gc_positions"]
    residue_metrics = []
    ordered_inventory = []
    missing_inventory = []
    ordered_residues = {}
    for position in positions:
        row = mappings.get(position)
        if row is None:
            raise Stage1Error(f"No residue-map row for {structure.pdb_id} Gc position {position}")
        residue = structure.mapping_residue(row)
        validate_mapping_residue(row, residue)
        if residue is not None:
            ordered_residues[position] = residue
            ordered_inventory.append(
                {
                    **mapping_identity(row),
                    "selected_model_id": structure.model_id,
                    "selected_model_heavy_atom_count": len(residue.atoms),
                    "backbone_atoms_present": [atom for atom in BACKBONE_ATOMS if residue.atom(atom) is not None],
                }
            )
        else:
            missing_inventory.append(
                {
                    **mapping_identity(row),
                    "selected_model_id": structure.model_id,
                    "missing_reason": "no selected-model heavy-atom coordinates",
                }
            )
        full_sasa = contexts["deposited_model"].get(residue.key) if residue is not None else None
        no_glycan_sasa = contexts["without_deposited_glycans"].get(residue.key) if residue is not None else None
        no_a5_sasa = contexts["without_a5"].get(residue.key) if residue is not None else None
        if residue is None:
            glycan = {"status": "missing_coordinates", "distance_angstrom": None}
        elif not structure.glycan_residues:
            glycan = {"status": "no_deposited_glycan_atoms_in_selected_model", "distance_angstrom": None}
        else:
            nearest = nearest_residue(residue, structure.glycan_residues)
            glycan = {"status": "computed", **nearest} if nearest else {
                "status": "no_deposited_glycan_atoms_in_selected_model",
                "distance_angstrom": None,
            }
        residue_metrics.append(
            {
                **mapping_identity(row),
                "ordered_in_selected_model": residue is not None,
                "heavy_atom_count": len(residue.atoms) if residue is not None else 0,
                "sasa_deposited_model_A2": rounded(full_sasa),
                "sasa_without_deposited_glycans_A2": rounded(no_glycan_sasa),
                "deposited_glycan_sasa_delta_A2": subtract(no_glycan_sasa, full_sasa),
                "sasa_without_a5_A2": rounded(no_a5_sasa),
                "a5_masking_sasa_delta_A2": subtract(no_a5_sasa, full_sasa),
                "nearest_deposited_glycan": glycan,
            }
        )
    graph = residue_contact_graph(ordered_residues)
    external = external_polymer_contacts(structure, list(ordered_residues.values()))
    full = exposure_summary(residue_metrics, "sasa_deposited_model_A2")
    no_glycan = exposure_summary(residue_metrics, "sasa_without_deposited_glycans_A2")
    no_a5 = exposure_summary(residue_metrics, "sasa_without_a5_A2")
    glycan_deltas = [row["deposited_glycan_sasa_delta_A2"] for row in residue_metrics if row["deposited_glycan_sasa_delta_A2"] is not None]
    a5_deltas = [row["a5_masking_sasa_delta_A2"] for row in residue_metrics if row["a5_masking_sasa_delta_A2"] is not None]
    if definition["site"] == "A5/3G1" and structure.pdb_id != definition["origin_pdb_id"]:
        evidence_basis = "reference_mapped_projection_not_observed_A5_contacts"
    elif definition["site"] == "A5/3G1":
        evidence_basis = "observed_deposited_A5_contacts_at_declared_cutoff"
    else:
        evidence_basis = definition["evidence_type"]
    status = "empty_patch_definition" if not positions else ("computed" if ordered_residues else "no_ordered_coordinates")
    return {
        "pdb_id": structure.pdb_id,
        "source_sha256": structure.source_sha256,
        "selected_model_id": structure.model_id,
        "patch_id": definition["patch_id"],
        "site": definition["site"],
        "definition_type": definition["definition_type"],
        "contact_cutoff_angstrom": definition["contact_cutoff_angstrom"],
        "evidence_basis_for_this_structure": evidence_basis,
        "status": status,
        "raw_coordinate_inventory": {
            "definition_residue_count": len(positions),
            "ordered_residue_count": len(ordered_inventory),
            "missing_coordinate_residue_count": len(missing_inventory),
            "ordered_residues": ordered_inventory,
            "missing_coordinate_residues": missing_inventory,
            "ordered_definition": "one or more selected-model heavy atoms; backbone completeness is reported separately",
            "missing_coordinate_policy": "all exposure, distance, geometry and graph metrics are null or exclude the missing node; zero is never imputed",
        },
        "solvent_exposure": {
            "deposited_model": full,
            "without_deposited_glycans": no_glycan,
            "without_a5": no_a5,
            "deposited_glycan_sasa_delta_sum_A2": rounded(sum(glycan_deltas)) if glycan_deltas else None,
            "a5_masking_sasa_delta_sum_A2": rounded(sum(a5_deltas)) if a5_deltas else None,
            "delta_definition": "context-removal SASA minus deposited-model SASA; positive values indicate deposited-atom masking in this model",
            "relative_exposure_or_burial_classification": "not_computed",
        },
        "surface_coherence": {
            "method": "undirected residue graph; ordered patch residues are nodes and an edge requires minimum heavy-atom distance <= cutoff",
            "cutoff_provenance": "the roadmap A5 contact cutoffs are reused; no additional suitability threshold is introduced",
            "missing_nodes": "excluded and retained in raw_coordinate_inventory, not treated as buried or connected",
            "graphs": {cutoff_label(cutoff): graph[cutoff] for cutoff in CUTOFFS},
        },
        "deposited_glycan_effects": {
            "glycan_entity_ids": sorted(structure.glycan_entity_ids),
            "nearest_distance_and_per_residue_sasa_delta": "reported in residue_metrics",
            "assay_occupancy_inference": "not_supported",
        },
        "domain_and_chain_dependence": {
            "method": "minimum-heavy-atom contacts from patch residues to non-patch deposited polymer residues at each roadmap cutoff",
            "graphs": {cutoff_label(cutoff): external[cutoff] for cutoff in CUTOFFS},
            "other_domain_dependence": {
                "status": "unknown",
                "reason": "No sourceable residue-level domain-boundary assignment is present in the reference audit; same-chain non-patch contacts are not assigned to invented domains.",
            },
            "biological_assembly_expansion": "not_performed",
        },
        "residue_metrics": residue_metrics,
        "conformation_dependent_risk_facts": risk_facts(structure.pdb_id),
        "site_rejected": False,
        "hotspots_selected": False,
    }


def local_comparisons(definitions, ordered_by_pdb_patch):
    comparisons = {}
    for definition in definitions:
        patch_id = definition["patch_id"]
        reference = ordered_by_pdb_patch[("5LJY", patch_id)]
        mobile = ordered_by_pdb_patch[("5LJZ", patch_id)]
        comparisons[patch_id] = {
            "patch_id": patch_id,
            "reference_pdb_id": "5LJY",
            "mobile_pdb_id": "5LJZ",
            **local_backbone_comparison(reference, mobile, definition["gc_positions"]),
        }
    return comparisons


def nearest_glycan_distance(patch):
    distances = [
        row["nearest_deposited_glycan"].get("distance_angstrom")
        for row in patch["residue_metrics"]
        if row["nearest_deposited_glycan"].get("distance_angstrom") is not None
    ]
    return min(distances) if distances else None


def comparison_row(patch, local):
    inventory = patch["raw_coordinate_inventory"]
    exposure = patch["solvent_exposure"]
    row = {
        "pdb_id": patch["pdb_id"],
        "patch_id": patch["patch_id"],
        "site": patch["site"],
        "definition_type": patch["definition_type"],
        "contact_cutoff_angstrom": patch["contact_cutoff_angstrom"],
        "evidence_basis_for_this_structure": patch["evidence_basis_for_this_structure"],
        "definition_residue_count": inventory["definition_residue_count"],
        "ordered_residue_count": inventory["ordered_residue_count"],
        "missing_coordinate_residue_count": inventory["missing_coordinate_residue_count"],
        "ordered_gc_positions": ";".join(str(row["gc_position"]) for row in inventory["ordered_residues"]),
        "missing_gc_positions": ";".join(str(row["gc_position"]) for row in inventory["missing_coordinate_residues"]),
        "sasa_deposited_model_sum_A2": exposure["deposited_model"]["sum_A2"],
        "sasa_without_glycans_sum_A2": exposure["without_deposited_glycans"]["sum_A2"],
        "glycan_sasa_delta_sum_A2": exposure["deposited_glycan_sasa_delta_sum_A2"],
        "sasa_without_a5_sum_A2": exposure["without_a5"]["sum_A2"],
        "a5_masking_delta_sum_A2": exposure["a5_masking_sasa_delta_sum_A2"],
        "nearest_deposited_glycan_distance_A": nearest_glycan_distance(patch),
        "other_domain_dependence": patch["domain_and_chain_dependence"]["other_domain_dependence"]["status"],
        "cleaned_target_dependent_fields_status": patch["policy_raw_evidence"]["cleaned_target_dependent_fields_status"],
        "policy_raw_sidechain_edge_count": len(patch["policy_raw_evidence"]["surface_graph"]["edges"]),
        "local_backbone_comparison_status": local["status"],
        "local_backbone_rmsd_A": local["rmsd_angstrom"],
        "local_backbone_paired_atoms": local["reference_atom_count"],
        "conformation_dependent_risk_codes": ";".join(row["code"] for row in patch["conformation_dependent_risk_facts"]),
    }
    for cutoff in CUTOFFS:
        label = cutoff_label(cutoff)
        graph = patch["surface_coherence"]["graphs"][label]
        row[f"surface_graph_nodes_{label}"] = graph["node_count"]
        row[f"surface_graph_edges_{label}"] = graph["edge_count"]
        row[f"surface_graph_components_{label}"] = graph["component_count"]
        row[f"surface_graph_largest_fraction_{label}"] = graph["largest_component_fraction"]
        row[f"other_polymer_chain_contacts_{label}"] = patch["domain_and_chain_dependence"]["graphs"][label]["other_polymer_chain"]["contact_count"]
    row["same_gc_chain_non_patch_contacts_5.0"] = patch["domain_and_chain_dependence"]["graphs"]["5.0"]["same_gc_chain_non_patch"]["contact_count"]
    return row


def write_tsv(path, fields, rows):
    handle = io.StringIO(newline="")
    writer = csv.DictWriter(handle, fieldnames=fields, delimiter="\t", lineterminator="\n", extrasaction="raise")
    writer.writeheader()
    writer.writerows(rows)
    atomic_write(path, handle.getvalue())


def run_structure_analysis(root, audit_dir, output_dir, evaluation_target=None):
    root = Path(root)
    audit_dir = Path(audit_dir)
    output_dir = Path(output_dir)
    target_audit_path = audit_dir / "target_audit.json"
    residue_map_path = audit_dir / "residue_map.tsv"
    site_evidence_path = audit_dir / "site_evidence.json"
    policy_path = root / "config" / "site_decision_policy.json"
    target_audit = read_json(target_audit_path)
    site_evidence = read_json(site_evidence_path)
    policy = read_json(policy_path)
    if policy.get("status") != "frozen":
        raise Stage1Error("Raw policy evidence requires the frozen site decision policy")
    residue_rows = load_residue_map(residue_map_path)
    verified = verify_sources(root, PDB_IDS)
    validate_source_audit(target_audit, verified)
    audits = audit_by_pdb(target_audit)
    structures = {
        pdb_id: load_structure(verified[pdb_id].path, pdb_id, verified[pdb_id].sha256, audits[pdb_id])
        for pdb_id in PDB_IDS
    }
    mappings = {pdb_id: mappings_by_position(residue_rows, pdb_id) for pdb_id in PDB_IDS}
    variant_structures = {
        pdb_id: load_source_variants(verified[pdb_id].path, structure)
        for pdb_id, structure in structures.items()
    }
    evidence_builder = PolicyEvidenceBuilder(
        variant_structures,
        mappings,
        policy,
        evaluation_target=evaluation_target,
        root=root,
    )
    variant_contacts = {pdb_id: evidence_builder.a5_contact_maps(pdb_id) for pdb_id in PDB_IDS}
    contacts, contact_cutoffs = contact_document(structures, residue_rows, audits)
    for record in contacts["structures"]:
        record["model_altloc_evidence"] = variant_contacts[record["pdb_id"]]
    contacts["coordinate_policy"]["scope"] = "representative contact summary; complete model/altloc maps are in each structure's model_altloc_evidence"
    contacts["audit_run_id"] = target_audit["run_id"]
    contacts["policy_provenance"] = {
        "policy_id": policy["policy_id"],
        "status": policy["status"],
        "sha256": sha256_file(policy_path),
        "application_status": "not_run_no_suitability_decision",
    }
    contacts["input_provenance"] = {
        "target_audit_sha256": sha256_file(target_audit_path),
        "residue_map_sha256": sha256_file(residue_map_path),
        "site_evidence_sha256": sha256_file(site_evidence_path),
    }
    if structures["5LJY"].a5_entity_id is None:
        raise Stage1Error("5LJY has no deposited scFvA5 entity; A5 patch definitions cannot be derived")
    definitions = make_patch_definitions(site_evidence, contact_cutoffs, variant_contacts)
    contexts = {pdb_id: sasa_contexts(structure) for pdb_id, structure in structures.items()}
    patches = []
    ordered_by_pdb_patch = {}
    for pdb_id in PDB_IDS:
        for definition in definitions:
            patch = compute_patch_metrics(structures[pdb_id], definition, mappings[pdb_id], contexts[pdb_id])
            evidence_builder.add_patch_evidence(patch, definition, mappings[pdb_id])
            patches.append(patch)
            ordered_by_pdb_patch[(pdb_id, definition["patch_id"])] = {
                row["gc_position"]: structures[pdb_id].mapping_residue(mappings[pdb_id][row["gc_position"]])
                for row in patch["raw_coordinate_inventory"]["ordered_residues"]
            }
    comparisons = local_comparisons(definitions, ordered_by_pdb_patch)
    comparison_rows = [comparison_row(patch, comparisons[patch["patch_id"]]) for patch in patches]
    patch_metrics = {
        "schema_version": 1,
        "analysis": "Reference-mapped candidate patch structural metrics",
        "status": "recorded",
        "deterministic": True,
        "audit_run_id": target_audit["run_id"],
        "input_provenance": {
            "target_audit_sha256": sha256_file(target_audit_path),
            "residue_map_sha256": sha256_file(residue_map_path),
            "site_evidence_sha256": sha256_file(site_evidence_path),
            "source_sha256": {pdb_id: verified[pdb_id].sha256 for pdb_id in PDB_IDS},
        },
        "policy_provenance": contacts["policy_provenance"],
        "evaluation_target": evidence_builder.target_provenance(),
        "policy_application": {
            "status": "not_run",
            "suitability_decisions_applied": False,
            "site_outcomes": None,
            "hotspot_outcomes": None,
        },
        "coordinate_policy": contacts["coordinate_policy"],
        "methods": {
            "solvent_exposure": {
                "algorithm": "Biopython Bio.PDB.SASA.ShrakeRupley",
                "probe_radius_angstrom": 1.4,
                "representative_context_sphere_points_per_atom": 100,
                "CAR_sphere_points_convergence_series": [100, 400, 960],
                "CAR_formula": "cleaned-target residue SASA / exactly the same target residue atoms in isolation",
                "CAR_requires_digest_recorded_evaluation_target": True,
                "radii": "Biopython SASA.ATOMIC_RADII defaults; missing radius is unresolved",
                "residue_value": "sum of selected-model atomic SASA in A^2",
                "atoms": "all deposited non-water heavy atoms after model/altloc selection for representative contexts; every model/altloc variant for policy evidence",
                "contexts": ["deposited_model", "without_deposited_glycans", "without_a5", "digest_recorded_cleaned_target"],
                "missing_coordinates": None,
                "relative_SASA_or_exposure_threshold": "not_applied_by_this_worker",
            },
            "local_backbone_geometry": {
                "algorithm": "Kabsch/SVD through numpy",
                "atoms": list(BACKBONE_ATOMS),
                "fit_scope": "shared atoms from the separately defined patch only",
                "reference": "5LJY",
                "mobile": "5LJZ",
                "minimum_paired_atoms": 3,
                "degenerate_collinear_fit": None,
                "whole_protein_superposition": False,
            },
            "surface_coherence": {
                "algorithm": "connected components of an undirected minimum-heavy-atom residue-contact graph",
                "cutoffs_angstrom": list(CUTOFFS),
                "cutoff_source": "roadmap A5 contact cutoffs",
                "suitability_threshold": "not_declared",
            },
            "policy_raw_evidence": {
                "models_and_altlocs": "every deposited residue model/altloc variant is measured separately; empty contact sets are retained",
                "ordered_atoms": "N,CA,C,O plus CB except glycine; full order uses standard polymeric heavy-atom templates and unknown templates are unresolved",
                "local_geometry": "C(i)-N(i+1) continuity and non-adjacent heavy-atom clashes with deposited covalent exclusions where parsed",
                "surface_graph": "raw nodes and side-chain-heavy-atom edges at 5.0 A, with CA for glycine; policy-node eligibility is not applied",
                "evaluation_target": "when supplied and digest-verified, target atom order, CAR, geometry, and graph are also measured; otherwise these fields are unresolved",
                "suitability_decisions": "not_applied",
            },
            "domain_assignment": {
                "status": "unknown",
                "reason": "No sourceable residue-level domain boundaries are present in the reference audit; chain dependence is computed without inferring domains.",
            },
        },
        "patch_definitions": definitions,
        "patches": patches,
        "local_backbone_comparisons": [comparisons[definition["patch_id"]] for definition in definitions],
        "selection_performed": False,
        "hotspots_selected": False,
        "limitations": [
            "Full 3D8 peptide, shorter i-strand, key residues, and each A5 contact set remain separate definitions; peptide/alanine-scanning evidence is not an atomic contact footprint.",
            "A5 patches in 5LJZ are reference-mapped projections of 5LJY contacts, not observed 5LJZ antibody contacts.",
            "Absolute SASA and contact-graph connectivity are reported without exposed/buried, coherent/incoherent, or site-suitability thresholds.",
            "Missing coordinates produce null residue metrics and excluded graph nodes; they are never zero exposure or evidence of burial.",
            "Deposited glycan effects do not establish assay glycan occupancy; assay conformation remains unknown.",
            "No biological assembly expansion was performed. In particular, 5LJZ trimer-specific occlusion is a conformation-dependent risk fact, not an automatic rejection.",
            "Other-domain dependence within a chain is unknown because domain boundaries are not sourceable; other-polymer-chain contacts are reported directly.",
            "The legacy other_polymer_chain aggregate includes A5 as deposited complex context; frozen-policy non-A5 interchain contacts are separately filtered under each residue's policy_evidence and must be used for occlusion review.",
            "Representative local backbone RMSD describes only shared patch atoms in the representative models; complete model/altloc raw classifications are reported separately without aggregation.",
            "Without --evaluation-target, cleaned-target presence, atom order, and CAR fields are unresolved. With a target, CAR is descriptive and no exposure or suitability threshold is applied here.",
            "CAR context uses highest-occupancy representatives for non-current residues; nearby alternative target context conformers are explicitly flagged unresolved rather than combinatorially resolved.",
            "No primary/secondary site decision, hotspot selection, generation target, or provider action was made.",
        ],
    }
    contact_rows = [
        {"cutoff_angstrom": cutoff, **row}
        for pdb_id in PDB_IDS
        for cutoff in CUTOFFS
        for row in contact_cutoffs[pdb_id][cutoff_label(cutoff)]["contacts"]
    ]
    output_dir.mkdir(parents=True, exist_ok=True)
    write_json(output_dir / "a5_contacts.json", contacts)
    write_tsv(output_dir / "a5_contacts.tsv", CONTACT_FIELDS, contact_rows)
    write_json(output_dir / "patch_metrics.json", patch_metrics)
    write_tsv(output_dir / "patch_comparison.tsv", PATCH_COMPARISON_FIELDS, comparison_rows)
    return {
        "status": "recorded",
        "output_dir": str(output_dir),
        "files": ["a5_contacts.json", "a5_contacts.tsv", "patch_comparison.tsv", "patch_metrics.json"],
        "contact_rows": len(contact_rows),
        "patch_rows": len(comparison_rows),
        "evaluation_target": evidence_builder.target_provenance()["status"],
        "policy_application": "not_run_no_suitability_decision",
    }
