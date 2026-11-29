import csv
import hashlib
import io
import json
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from stage1.structure.analysis import run_structure_analysis
from stage1.structure.cli import main
from stage1.structure.policy_evidence import ResidueVariant, atom_order_evidence
from stage1.structure.coordinates import (
    AtomRecord,
    ResidueRecord,
    compute_a5_contacts,
    external_polymer_contacts,
    load_structure,
    local_backbone_comparison,
    residue_contact_graph,
    validate_contact_round_trip,
    validate_nested_contacts,
)
from stage1.util import Stage1Error, read_json


ATOM_HEADER = """loop_
_atom_site.group_PDB
_atom_site.id
_atom_site.type_symbol
_atom_site.label_atom_id
_atom_site.label_alt_id
_atom_site.label_comp_id
_atom_site.label_asym_id
_atom_site.label_entity_id
_atom_site.label_seq_id
_atom_site.pdbx_PDB_ins_code
_atom_site.Cartn_x
_atom_site.Cartn_y
_atom_site.Cartn_z
_atom_site.occupancy
_atom_site.B_iso_or_equiv
_atom_site.auth_seq_id
_atom_site.auth_comp_id
_atom_site.auth_asym_id
_atom_site.auth_atom_id
_atom_site.pdbx_PDB_model_num
"""


def atom_line(serial, element, atom_id, altloc, comp, chain, entity, seq, xyz, occupancy, auth_seq, auth_chain, model=1):
    x, y, z = xyz
    group = "HETATM" if comp == "NAG" else "ATOM"
    label_seq = "." if comp == "NAG" else seq
    return (
        f"{group} {serial} {element} {atom_id} {altloc or '.'} {comp} {chain} {entity} {label_seq} . "
        f"{x:.3f} {y:.3f} {z:.3f} {occupancy:.2f} 20.0 {auth_seq} {comp} {auth_chain} {atom_id} {model}"
    )


def fixture_cif(include_a5=True, include_glycan=True, include_context=False):
    entities = ["1 polymer 'Nonviral target fixture'"]
    asym = ["A 1"]
    polymers = ["1 'polypeptide(L)' ACDEF ACDEF A"]
    poly_seq = [f"1 {index} {mon} n" for index, mon in enumerate(("ALA", "CYS", "ASP", "GLU", "PHE"), start=1)]
    if include_a5:
        entities.append("2 polymer 'scFvA5'")
        asym.append("B 2")
        polymers.append("2 'polypeptide(L)' GGG GGG B")
        poly_seq.extend(f"2 {index} GLY n" for index in range(1, 4))
    if include_glycan:
        entities.append("3 non-polymer '2-acetamido-2-deoxy-beta-D-glucopyranose'")
        asym.append("G 3")
    if include_context:
        entities.append("4 polymer 'Nonviral context protein'")
        asym.append("C 4")
        polymers.append("4 'polypeptide(L)' G G C")
        poly_seq.append("4 1 GLY n")
    atoms = []
    serial = 1

    def add(*args, **kwargs):
        nonlocal serial
        atoms.append(atom_line(serial, *args, **kwargs))
        serial += 1

    coordinates = {1: (10, 0, 0), 2: (24, 0, 0), 3: (44, 0, 0), 4: (34, 0, 0)}
    components = {1: "ALA", 2: "CYS", 3: "ASP", 4: "GLU"}
    for position, (x, _, _) in coordinates.items():
        for atom_index, atom_id in enumerate(("N", "CA", "C", "O", "CB")):
            element = "O" if atom_id == "O" else ("N" if atom_id == "N" else "C")
            atom_x = {1: 12, 2: 16}.get(position, x) if atom_id == "CB" else x
            y = 0 if atom_id == "CA" else (0 if atom_id == "CB" and position in {1, 2} else -(atom_index + 1))
            if position == 1 and atom_id == "CA":
                add(element, atom_id, "", components[position], "A", 1, position, (0, 0, 0), 0.40, 100 + position, "X")
                add(element, atom_id, "A", components[position], "A", 1, position, (atom_x, y, 0), 0.60, 100 + position, "X")
                add(element, atom_id, "A", components[position], "A", 1, position, (0, 0, 100), 0.60, 100 + position, "X", model=2)
            else:
                add(element, atom_id, "", components[position], "A", 1, position, (atom_x, y, 0), 1.00, 100 + position, "X")
    if include_a5:
        for position, (x, y) in enumerate(((10, 3.9), (24, 4.2), (34, 4.7)), start=1):
            add("C", "CA", "", "GLY", "B", 2, position, (x, y, 0), 1.00, 200 + position, "H")
        add("H", "H", "", "GLY", "B", 2, 1, (10, 0.5, 0), 1.00, 201, "H")
    if include_glycan:
        add("C", "C1", "", "NAG", "G", 3, 1, (10, 0, 3), 1.00, 301, "G")
    if include_context:
        add("C", "CA", "", "GLY", "C", 4, 1, (24, 4.4, 0), 1.00, 401, "P")
    return "\n".join(
        [
            "data_NONVIRAL",
            "loop_",
            "_entity.id",
            "_entity.type",
            "_entity.pdbx_description",
            *entities,
            "#",
            "loop_",
            "_entity_poly.entity_id",
            "_entity_poly.type",
            "_entity_poly.pdbx_seq_one_letter_code",
            "_entity_poly.pdbx_seq_one_letter_code_can",
            "_entity_poly.pdbx_strand_id",
            *polymers,
            "#",
            "loop_",
            "_entity_poly_seq.entity_id",
            "_entity_poly_seq.num",
            "_entity_poly_seq.mon_id",
            "_entity_poly_seq.hetero",
            *poly_seq,
            "#",
            "loop_",
            "_struct_asym.id",
            "_struct_asym.entity_id",
            *asym,
            "#",
            ATOM_HEADER,
            *atoms,
            "#",
            "",
        ]
    )


def residue_rows(pdb_id):
    rows = []
    for position, (expected, deposited) in enumerate(zip("ACDEF", ("A", "C", "D", "E", "F")), start=1):
        observed = position <= 4
        rows.append(
            {
                "pdb_id": pdb_id,
                "entity_id": "1",
                "label_asym_id": "A",
                "auth_asym_id": "X",
                "model_id": "1" if observed else "",
                "label_seq_id": str(position) if observed or position == 5 else "",
                "auth_seq_id": str(100 + position),
                "insertion_code": "",
                "gc_position": str(position),
                "uniprot_position": str(648 + position),
                "expected_residue": expected,
                "deposited_residue": deposited,
                "coordinate_status": "observed" if observed else "deposited_without_coordinates",
                "discrepancy": "",
            }
        )
    return rows


def write_tsv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def fixture_policy():
    return {
        "policy_id": "nonviral-fixture-frozen-policy",
        "status": "frozen",
        "software_and_measurement_parameters": {
            "implementation": {
                "sasa_parameters": {
                    "probe_radius_angstrom": 1.4,
                    "n_points_convergence_series": [100, 400, 960],
                }
            }
        },
        "candidate_sites": {
            "A5_3G1": {
                "decision_region": {"required_sensitivity_cutoffs_angstrom": [4.0, 4.5, 5.0]}
            }
        },
        "metrics_and_checks": {
            "local_geometry": {"measurements": {"peptide_continuity": "1.0-1.8 A", "nonbonded_clash_screen": ">= 2.5 A"}},
            "surface_coherence": {"graph_definition": {"edges": "<= 5.0 A"}},
            "glycan_occlusion": {"residue_occluded_threshold": {"minimum_distance_angstrom_inclusive": 4.5}},
            "domain_and_chain_dependence": {"contact_measurements": {"non_A5_interchain_contact": "<= 4.5 A"}},
        },
    }


def make_inputs(root):
    config_dir = root / "config"
    config_dir.mkdir()
    (config_dir / "site_decision_policy.json").write_text(json.dumps(fixture_policy()), encoding="utf-8")
    snapshots = []
    current = {}
    source_references = {}
    audit_structures = []
    all_rows = []
    for pdb_id, include_a5, include_glycan in (("5LJY", True, True), ("5LJZ", False, False)):
        payload = fixture_cif(include_a5, include_glycan, include_a5).encode("utf-8")
        digest = hashlib.sha256(payload).hexdigest()
        path = root / "data" / "snapshots" / pdb_id / f"{digest}-{pdb_id}.cif"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_bytes(payload)
        snapshots.append(
            {
                "source_id": pdb_id,
                "kind": "mmcif",
                "sha256": digest,
                "bytes": len(payload),
                "path": path.relative_to(root).as_posix(),
            }
        )
        current[pdb_id] = digest
        source_references[pdb_id] = {"sha256": digest}
        chains = [{"entity_id": "1", "label_asym_id": "A", "auth_asym_ids": ["X"]}]
        if include_a5:
            chains.append({"entity_id": "2", "label_asym_id": "B", "auth_asym_ids": ["H"]})
            chains.append({"entity_id": "4", "label_asym_id": "C", "auth_asym_ids": ["P"]})
        audit_structures.append(
            {
                "pdb_id": pdb_id,
                "gc_chains": [{"entity_id": "1", "label_asym_id": "A"}],
                "polymer_chain_instances": chains,
                "deposited_glycan_annotations": {"entity_ids": ["3"] if include_glycan else []},
            }
        )
        all_rows.extend(residue_rows(pdb_id))
    manifest = {"schema_version": 1, "current": current, "snapshots": snapshots}
    (root / "data" / "manifest.json").write_text(json.dumps(manifest), encoding="utf-8")
    audit_dir = root / "fixture-audit"
    audit_dir.mkdir()
    target_audit = {
        "run_id": "fixture-audit",
        "status": "pass",
        "validation": {"status": "pass"},
        "source_references": source_references,
        "structures": audit_structures,
    }
    (audit_dir / "target_audit.json").write_text(json.dumps(target_audit), encoding="utf-8")
    write_tsv(audit_dir / "residue_map.tsv", all_rows)
    site_evidence = {
        "claims": [
            {
                "id": "3D8_mapped_peptide",
                "evidence_type": "peptide_mapping",
                "ranges": [{"gc_start": 1, "gc_end": 5, "expected_sequence": "ACDEF"}],
            },
            {
                "id": "3D8_i_strand",
                "evidence_type": "published_structural_review",
                "ranges": [{"gc_start": 2, "gc_end": 3, "expected_sequence": "CD"}],
            },
            {
                "id": "3D8_key_residues",
                "evidence_type": "alanine_scanning",
                "positions": [{"gc_position": 1}, {"gc_position": 3}],
            },
            {"id": "A5_complex", "evidence_type": "experimentally_observed_antibody_complex"},
        ]
    }
    (audit_dir / "site_evidence.json").write_text(json.dumps(site_evidence), encoding="utf-8")
    return audit_dir


def synthetic_residue(position, coordinates, chain="A"):
    atoms = tuple(
        AtomRecord(atom_id, atom_id, "C" if atom_id != "N" else "N", "", 1.0, tuple(float(value) for value in xyz))
        for atom_id, xyz in sorted(coordinates.items())
    )
    return ResidueRecord("1", "1", chain, "X", str(position), str(100 + position), "", "ALA", atoms)


class StructureWorkstreamTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "root"
        self.root.mkdir()
        self.audit_dir = make_inputs(self.root)
        self.target_audit = read_json(self.audit_dir / "target_audit.json")
        with (self.audit_dir / "residue_map.tsv").open(encoding="utf-8", newline="") as handle:
            self.residue_rows = list(csv.DictReader(handle, delimiter="\t"))
        self.structures = {}
        for structure_audit in self.target_audit["structures"]:
            pdb_id = structure_audit["pdb_id"]
            digest = self.target_audit["source_references"][pdb_id]["sha256"]
            path = self.root / "data" / "snapshots" / pdb_id / f"{digest}-{pdb_id}.cif"
            self.structures[pdb_id] = load_structure(path, pdb_id, digest, structure_audit)

    def tearDown(self):
        self.temporary.cleanup()

    def test_deposited_entity_evidence_identifies_gc_and_a5(self):
        self.assertEqual(self.structures["5LJY"].gc_entity_id, "1")
        self.assertEqual(self.structures["5LJY"].a5_entity_id, "2")
        self.assertIsNone(self.structures["5LJZ"].a5_entity_id)
        self.assertEqual(compute_a5_contacts(self.structures["5LJZ"], self.residue_rows)[5.0], [])

    def test_minimum_distances_and_nested_contact_sets(self):
        contacts = compute_a5_contacts(self.structures["5LJY"], self.residue_rows)
        self.assertEqual([len(contacts[cutoff]) for cutoff in (4.0, 4.5, 5.0)], [1, 2, 3])
        self.assertEqual([row["distance_angstrom"] for row in contacts[5.0]], [3.9, 4.2, 4.7])
        self.assertEqual([row["gc_position"] for row in contacts[5.0]], [1, 2, 4])
        self.assertEqual(validate_nested_contacts(contacts)["status"], "pass")
        for rows in contacts.values():
            for row in rows:
                self.assertTrue(validate_contact_round_trip(row, self.structures["5LJY"]))

    def test_model_altloc_and_heavy_atom_policy(self):
        structure = self.structures["5LJY"]
        gc1 = next(row for row in structure.residues if row.entity_id == "1" and row.label_seq_id == "1")
        selected = gc1.atom("CA")
        self.assertEqual(structure.model_id, "1")
        self.assertEqual(selected.altloc_id, "A")
        self.assertEqual(selected.coord, (10.0, 0.0, 0.0))
        contacts = compute_a5_contacts(structure, self.residue_rows)
        self.assertEqual(contacts[4.0][0]["distance_angstrom"], 3.9)
        self.assertNotEqual(contacts[4.0][0]["gc_atom_id"], "H")

    def test_round_trip_rejects_changed_author_identifier(self):
        row = compute_a5_contacts(self.structures["5LJY"], self.residue_rows)[4.0][0]
        changed = dict(row)
        changed["gc_auth_seq_id"] = "999"
        with self.assertRaisesRegex(Stage1Error, "round-trip"):
            validate_contact_round_trip(changed, self.structures["5LJY"])

    def test_nesting_validation_detects_missing_intermediate_contact(self):
        contacts = compute_a5_contacts(self.structures["5LJY"], self.residue_rows)
        contacts[4.5] = [row for row in contacts[4.5] if row["gc_position"] != 1]
        validation = validate_nested_contacts(contacts)
        self.assertEqual(validation["status"], "fail")
        self.assertFalse(validation["checks"][0]["is_subset"])

    def test_local_backbone_fit_is_patch_local_and_handles_degeneracy(self):
        reference = {
            1: synthetic_residue(1, {"N": (0, 0, 0), "CA": (1, 0, 0), "C": (0, 1, 0)}),
            2: synthetic_residue(2, {"N": (0, 0, 1)}),
        }
        mobile = {
            position: synthetic_residue(position, {atom: (-xyz[1] + 5, xyz[0] + 2, xyz[2] - 1) for atom, xyz in residue_atoms(residue).items()})
            for position, residue in reference.items()
        }
        result = local_backbone_comparison(reference, mobile, [1, 2])
        self.assertEqual(result["status"], "computed")
        self.assertAlmostEqual(result["rmsd_angstrom"], 0.0)
        self.assertFalse(result["whole_protein_superposition"])
        collinear = {1: synthetic_residue(1, {"N": (0, 0, 0), "CA": (1, 0, 0), "C": (2, 0, 0)})}
        degenerate = local_backbone_comparison(collinear, collinear, [1])
        self.assertEqual(degenerate["status"], "degenerate_collinear_coordinates")
        self.assertIsNone(degenerate["rmsd_angstrom"])
        insufficient = local_backbone_comparison({}, {}, [1])
        self.assertEqual(insufficient["status"], "insufficient_coordinates")
        self.assertIsNone(insufficient["rmsd_angstrom"])

    def test_contact_graph_empty_single_and_disconnected_cases(self):
        empty = residue_contact_graph({})[5.0]
        self.assertEqual(empty["status"], "no_ordered_coordinates")
        self.assertIsNone(empty["edge_count"])
        single = residue_contact_graph({1: synthetic_residue(1, {"CA": (0, 0, 0)})})[5.0]
        self.assertEqual((single["node_count"], single["edge_count"], single["component_count"]), (1, 0, 1))
        disconnected = residue_contact_graph(
            {1: synthetic_residue(1, {"CA": (0, 0, 0)}), 2: synthetic_residue(2, {"CA": (100, 0, 0)})}
        )[5.0]
        self.assertEqual(disconnected["component_count"], 2)
        self.assertEqual(disconnected["largest_component_fraction"], 0.5)

    def test_atom_order_templates_handle_glycine_and_modified_residues(self):
        base = synthetic_residue(1, {"N": (0, 0, 0), "CA": (1, 0, 0), "C": (0, 1, 0), "O": (0, 0, 1)})
        glycine = ResidueRecord(*base.key[:-1], "GLY", base.atoms)
        gly_evidence = atom_order_evidence(ResidueVariant(glycine, "", ("",), False))
        self.assertTrue(gly_evidence["backbone_ordered"])
        self.assertTrue(gly_evidence["fully_modeled"])
        modified = ResidueRecord(*base.key[:-1], "MSE", base.atoms)
        modified_evidence = atom_order_evidence(ResidueVariant(modified, "", ("",), False))
        self.assertIsNone(modified_evidence["fully_modeled"])
        self.assertEqual(modified_evidence["template_status"], "unresolved")

    def test_external_chain_contacts_are_null_without_ordered_patch(self):
        contacts = external_polymer_contacts(self.structures["5LJY"], [])[5.0]
        self.assertEqual(contacts["other_polymer_chain"]["status"], "no_ordered_coordinates")
        self.assertIsNone(contacts["other_polymer_chain"]["contact_count"])
        self.assertIsNone(contacts["same_gc_chain_non_patch"]["contact_count"])

    def test_metrics_preserve_missing_nulls_and_measure_glycan_effects(self):
        output = self.root / "metrics"
        run_structure_analysis(self.root, self.audit_dir, output)
        document = read_json(output / "patch_metrics.json")
        patch = next(row for row in document["patches"] if row["pdb_id"] == "5LJY" and row["patch_id"] == "3D8_mapped_peptide")
        self.assertEqual(patch["raw_coordinate_inventory"]["missing_coordinate_residue_count"], 1)
        missing = next(row for row in patch["residue_metrics"] if row["gc_position"] == 5)
        self.assertFalse(missing["ordered_in_selected_model"])
        self.assertIsNone(missing["sasa_deposited_model_A2"])
        self.assertIsNone(missing["deposited_glycan_sasa_delta_A2"])
        self.assertEqual(missing["nearest_deposited_glycan"]["status"], "missing_coordinates")
        ordered = next(row for row in patch["residue_metrics"] if row["gc_position"] == 1)
        self.assertGreater(ordered["sasa_deposited_model_A2"], 0)
        self.assertGreaterEqual(ordered["deposited_glycan_sasa_delta_A2"], 0)
        self.assertEqual(ordered["nearest_deposited_glycan"]["distance_angstrom"], 3.0)

    def test_patch_definitions_risks_and_chain_dependence_remain_distinct(self):
        output = self.root / "definitions"
        run_structure_analysis(self.root, self.audit_dir, output)
        document = read_json(output / "patch_metrics.json")
        definitions = {row["patch_id"]: row for row in document["patch_definitions"]}
        self.assertEqual(definitions["3D8_mapped_peptide"]["gc_positions"], [1, 2, 3, 4, 5])
        self.assertEqual(definitions["3D8_i_strand"]["gc_positions"], [2, 3])
        self.assertEqual(definitions["3D8_key_residues"]["gc_positions"], [1, 3])
        self.assertEqual(definitions["A5_contacts_4.0"]["gc_positions"], [1])
        self.assertEqual(definitions["A5_contacts_4.5"]["gc_positions"], [1, 2])
        self.assertEqual(definitions["A5_contacts_5.0"]["gc_positions"], [1, 2, 4])
        projected = next(row for row in document["patches"] if row["pdb_id"] == "5LJZ" and row["patch_id"] == "A5_contacts_4.0")
        self.assertEqual(projected["evidence_basis_for_this_structure"], "reference_mapped_projection_not_observed_A5_contacts")
        self.assertEqual(projected["domain_and_chain_dependence"]["other_domain_dependence"]["status"], "unknown")
        self.assertIn("trimer_specific_occlusion_conformation_dependent", {row["code"] for row in projected["conformation_dependent_risk_facts"]})
        self.assertFalse(projected["site_rejected"])
        observed = next(row for row in document["patches"] if row["pdb_id"] == "5LJY" and row["patch_id"] == "A5_contacts_4.0")
        self.assertGreater(observed["domain_and_chain_dependence"]["graphs"]["4.0"]["other_polymer_chain"]["contact_count"], 0)

    def make_evaluation_target(self, digest_override=None):
        payload = fixture_cif(False, False, False).encode("utf-8")
        path = self.root / "evaluation-target.cif"
        path.write_bytes(payload)
        digest = hashlib.sha256(payload).hexdigest()
        sidecar = Path(str(path) + ".json")
        sidecar.write_text(json.dumps({"sha256": digest_override or digest}), encoding="utf-8")
        return path, digest

    def test_policy_raw_evidence_without_target_is_explicitly_unresolved(self):
        output = self.root / "raw-policy-evidence"
        run_structure_analysis(self.root, self.audit_dir, output)
        document = read_json(output / "patch_metrics.json")
        self.assertEqual(document["policy_application"]["status"], "not_run")
        self.assertFalse(document["policy_application"]["suitability_decisions_applied"])
        self.assertEqual(document["evaluation_target"]["status"], "unresolved")
        patch = next(row for row in document["patches"] if row["pdb_id"] == "5LJY" and row["patch_id"] == "3D8_mapped_peptide")
        self.assertEqual(patch["policy_raw_evidence"]["cleaned_target"]["status"], "unresolved")
        self.assertIsNone(patch["policy_raw_evidence"]["cleaned_target"]["local_geometry"])
        self.assertIsNone(patch["policy_raw_evidence"]["cleaned_target"]["surface_graph"])
        first = next(row for row in patch["residue_metrics"] if row["gc_position"] == 1)
        evidence = first["policy_evidence"]
        self.assertEqual(evidence["cleaned_target"]["status"], "unresolved")
        self.assertEqual(set(evidence["cleaned_target"]["car"]), {"100", "400", "960"})
        for measurement in evidence["cleaned_target"]["car"].values():
            self.assertIsNone(measurement["car"])
            self.assertEqual(measurement["status"], "unresolved")
        self.assertGreaterEqual(len(evidence["model_altloc_variants"]), 3)
        self.assertEqual(evidence["model_altloc_classification_consistency"]["backbone_ordered"]["status"], "different")
        complete = next(
            row for row in evidence["model_altloc_variants"]
            if row["model_id"] == "1" and row["altloc"]["selected_altloc_id"] == "A"
        )
        self.assertTrue(complete["backbone_ordered"])
        self.assertTrue(complete["fully_modeled"])
        self.assertEqual(len(evidence["model_altloc_variants"][0]["glycan_contacts"]), 1)
        self.assertEqual(evidence["domain_assignment"]["status"], "unknown")

    def test_policy_geometry_graph_and_non_a5_contacts_are_raw_and_separate(self):
        output = self.root / "raw-geometry-evidence"
        run_structure_analysis(self.root, self.audit_dir, output)
        document = read_json(output / "patch_metrics.json")
        patch = next(row for row in document["patches"] if row["pdb_id"] == "5LJY" and row["patch_id"] == "3D8_mapped_peptide")
        geometry = patch["policy_raw_evidence"]["local_geometry"]
        missing_continuity = next(row for row in geometry["continuity_measurements"] if row["gc_positions"] == [4, 5])
        self.assertEqual(missing_continuity["measurement_status"], "unresolved_no_shared_model_residue_variants")
        self.assertIsNone(missing_continuity["distance_angstrom"])
        self.assertTrue(any(row["measurement_status"] == "computed" for row in geometry["clash_measurements"]))
        graph = patch["policy_raw_evidence"]["surface_graph"]
        self.assertEqual(len(graph["nodes"]), 5)
        edge = next(row for row in graph["edges"] if row["gc_positions"] == [1, 2])
        self.assertEqual(edge["minimum_sidechain_distance_angstrom"], 4.0)
        self.assertTrue(all(row["policy_node_eligibility"] == "not_evaluated_no_suitability_decision" for row in graph["nodes"]))
        second = next(row for row in patch["residue_metrics"] if row["gc_position"] == 2)
        non_a5 = second["policy_evidence"]["model_altloc_variants"][0]["non_a5_interchain"]
        self.assertTrue(non_a5["contact_at_4_5"])
        self.assertTrue(non_a5["A5_excluded"])
        self.assertEqual(non_a5["contacts_at_4_5"][0]["partner"]["entity_id"], "4")
        self.assertTrue(second["policy_evidence"]["model_altloc_variants"][0]["a5_contacts_at_or_below_5_0"])
        contacts_document = read_json(output / "a5_contacts.json")
        variant_evidence = next(row for row in contacts_document["structures"] if row["pdb_id"] == "5LJY")["model_altloc_evidence"]
        self.assertEqual(variant_evidence["model_altloc_classification_consistency"]["4.0"]["status"], "different")
        self.assertIn("2", variant_evidence["models_without_deposited_A5"])

    def test_digest_recorded_evaluation_target_enables_car_series(self):
        target, digest = self.make_evaluation_target()
        descriptor = self.root / "target-descriptor.json"
        descriptor.write_text(json.dumps({"path": target.name, "sha256": digest}), encoding="utf-8")
        output = self.root / "target-car-evidence"
        argv = [
            "run", "--root", str(self.root), "--audit-dir", str(self.audit_dir),
            "--output-dir", str(output), "--evaluation-target", str(descriptor),
        ]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(argv), 0)
        document = read_json(output / "patch_metrics.json")
        self.assertEqual(document["evaluation_target"]["status"], "available")
        self.assertEqual(document["evaluation_target"]["sha256"], digest)
        self.assertTrue(document["evaluation_target"]["digest_verified"])
        patch = next(row for row in document["patches"] if row["pdb_id"] == "5LJY" and row["patch_id"] == "3D8_mapped_peptide")
        first = next(row for row in patch["residue_metrics"] if row["gc_position"] == 1)["policy_evidence"]["cleaned_target"]
        self.assertEqual(first["status"], "computed")
        complete = next(
            row for row in first["model_altloc_variants"]
            if row["model_id"] == "1" and row["altloc"]["selected_altloc_id"] == "A"
        )
        self.assertTrue(complete["backbone_ordered"])
        self.assertTrue(complete["fully_modeled"])
        self.assertTrue(complete["complete_coordinate_and_radius_inputs"])
        self.assertEqual(set(complete["car"]), {"100", "400", "960"})
        for measurement in complete["car"].values():
            self.assertEqual(measurement["status"], "computed")
            self.assertIsNotNone(measurement["asa_context_A2"])
            self.assertIsNotNone(measurement["asa_isolated_A2"])
            self.assertIsNotNone(measurement["car"])
        self.assertFalse(complete["threshold_classification_applied"])
        target_patch = patch["policy_raw_evidence"]["cleaned_target"]
        self.assertEqual(target_patch["status"], "computed")
        self.assertTrue(target_patch["local_geometry"]["continuity_measurements"])
        self.assertTrue(any(row["gc_positions"] == [1, 2] for row in target_patch["surface_graph"]["edges"]))

    def test_evaluation_target_digest_mismatch_is_rejected(self):
        target, _ = self.make_evaluation_target("0" * 64)
        with self.assertRaisesRegex(Stage1Error, "digest mismatch"):
            run_structure_analysis(self.root, self.audit_dir, self.root / "bad-target", target)

    def test_cli_is_deterministic_and_writes_only_four_owned_outputs(self):
        first = self.root / "cli-first"
        second = self.root / "cli-second"
        argv = ["run", "--root", str(self.root), "--audit-dir", str(self.audit_dir), "--output-dir", str(first)]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(argv), 0)
            argv[argv.index(str(first))] = str(second)
            self.assertEqual(main(argv), 0)
        expected = {"a5_contacts.tsv", "a5_contacts.json", "patch_metrics.json", "patch_comparison.tsv"}
        self.assertEqual({path.name for path in first.iterdir()}, expected)
        self.assertEqual({path.name for path in second.iterdir()}, expected)
        for name in expected:
            self.assertEqual((first / name).read_bytes(), (second / name).read_bytes())
        with (first / "a5_contacts.tsv").open(encoding="utf-8", newline="") as handle:
            self.assertEqual(len(list(csv.DictReader(handle, delimiter="\t"))), 6)
        with (first / "patch_comparison.tsv").open(encoding="utf-8", newline="") as handle:
            self.assertEqual(len(list(csv.DictReader(handle, delimiter="\t"))), 12)


def residue_atoms(residue):
    return {atom.label_atom_id: atom.coord for atom in residue.atoms}


if __name__ == "__main__":
    unittest.main()
