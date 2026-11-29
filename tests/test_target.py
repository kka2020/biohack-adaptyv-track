import hashlib
import io
import json
import shutil
import tempfile
import unittest
from contextlib import redirect_stdout
from pathlib import Path

from stage1.target import main, run_evaluation, run_final
from stage1.util import Stage1Error, read_json, sha256_file, write_json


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


def atom_line(serial, element, atom_id, comp, chain, entity, seq, xyz, auth_seq, auth_chain, altloc="", icode="", occupancy=1.0):
    entity = str(entity)
    group = "ATOM" if entity in {"1", "2"} else "HETATM"
    label_seq = seq if entity in {"1", "2"} else "."
    x, y, z = xyz
    return (
        f"{group} {serial} {element} {atom_id} {altloc or '.'} {comp} {chain} {entity} {label_seq} {icode or '.'} "
        f"{x:.3f} {y:.3f} {z:.3f} {occupancy:.2f} 20.00 {auth_seq} {comp} {auth_chain} {atom_id} 1"
    )


def fixture_cif():
    atoms = []
    serial = 1

    def add(*args, **kwargs):
        nonlocal serial
        atoms.append(atom_line(serial, *args, **kwargs))
        serial += 1

    components = {1: "ALA", 2: "CYS", 3: "ASP", 4: "GLU"}
    for position, comp in components.items():
        x = 10.0 + position * 5.0
        auth_seq = 100 + position
        icode = "A" if position == 2 else ""
        for atom_index, atom_id in enumerate(("N", "CA", "CB", "C", "O")):
            element = "O" if atom_id == "O" else ("N" if atom_id == "N" else "C")
            xyz = (x, -float(atom_index), 0.0)
            if position == 1 and atom_id == "CA":
                add(element, atom_id, comp, "A", 1, position, (0.0, 0.0, 0.0), auth_seq, "X", altloc="B", occupancy=0.4)
                add(element, atom_id, comp, "A", 1, position, xyz, auth_seq, "X", altloc="A", icode=icode, occupancy=0.6)
            else:
                add(element, atom_id, comp, "A", 1, position, xyz, auth_seq, "X", icode=icode)
        if position == 4:
            add("H", "H", comp, "A", 1, position, (x, 1.0, 0.0), auth_seq, "X")
    add("C", "CA", "GLY", "B", 2, 1, (15.0, 3.9, 0.0), 201, "H")
    add("C", "C1", "NAG", "G", 3, 1, (15.0, 0.0, 3.0), 301, "X")
    add("O", "O", "HOH", "W", 4, 1, (30.0, 0.0, 3.0), 401, "X")
    add("ZN", "ZN", "ZN", "L", 5, 1, (40.0, 0.0, 3.0), 501, "X")
    return "\n".join(
        [
            "data_NONVIRAL_TARGET",
            "loop_",
            "_entity.id",
            "_entity.type",
            "_entity.pdbx_description",
            "1 polymer 'Nonviral target fixture'",
            "2 polymer 'scFvA5'",
            "3 non-polymer '2-acetamido-2-deoxy-beta-D-glucopyranose'",
            "4 non-polymer 'water'",
            "5 non-polymer 'fixture zinc'",
            "#",
            "loop_",
            "_entity_poly.entity_id",
            "_entity_poly.type",
            "_entity_poly.pdbx_seq_one_letter_code",
            "_entity_poly.pdbx_seq_one_letter_code_can",
            "_entity_poly.pdbx_strand_id",
            "1 'polypeptide(L)' ACDE ACDE A",
            "2 'polypeptide(L)' G G B",
            "#",
            "loop_",
            "_entity_poly_seq.entity_id",
            "_entity_poly_seq.num",
            "_entity_poly_seq.mon_id",
            "_entity_poly_seq.hetero",
            "1 1 ALA n",
            "1 2 CYS n",
            "1 3 ASP n",
            "1 4 GLU n",
            "2 1 GLY n",
            "#",
            "loop_",
            "_struct_asym.id",
            "_struct_asym.entity_id",
            "A 1",
            "B 2",
            "G 3",
            "W 4",
            "L 5",
            "#",
            ATOM_HEADER,
            *atoms,
            "#",
            "",
        ]
    )


def fixture_policy():
    return {
        "schema_version": 1,
        "policy_id": "nonviral-fixture-policy",
        "status": "frozen",
        "reference_and_structural_context": {
            "required_risk_register": {
                "expected_soluble_monomer": "Expected soluble monomer; atomic assay conformation unknown.",
                "N280_glycan": {"assay_occupancy": "unknown"},
                "A5_stabilisation": "A5-associated geometry may not persist after A5 removal.",
            }
        },
        "candidate_sites": {
            "A5_3G1": {"mandatory_disorder_risk_statement": "A5/3G1 disorder and conformational risk remain unresolved."}
        },
        "primary_secondary_and_run_decision": {
            "decision_matrix": [
                {
                    "3D8": "suitable",
                    "A5_3G1": "unresolved",
                    "primary": "3D8",
                    "secondary": "A5_3G1",
                    "run_scope": "non_canary_candidate_for_primary_only",
                    "required_action": "Independent review and Stage 1 gates remain mandatory.",
                },
                {
                    "3D8": "unresolved",
                    "A5_3G1": "unresolved",
                    "primary": None,
                    "secondary": "A5_3G1",
                    "run_scope": "canary_only",
                    "required_action": "Do not invent hotspots; no canary is authorized without an eligible set.",
                },
                {
                    "3D8": "unsuitable",
                    "A5_3G1": "unsuitable",
                    "primary": None,
                    "secondary": "A5_3G1",
                    "run_scope": "no_generation",
                    "required_action": "Record structural failures without claiming universal unsuitability.",
                },
            ]
        },
    }


def residue_map_rows():
    expected = {1: "A", 2: "C", 3: "D", 4: "E"}
    rows = []
    for position in range(1, 5):
        rows.append(
            {
                "pdb_id": "5LJY",
                "entity_id": "1",
                "label_asym_id": "A",
                "model_id": "1",
                "label_seq_id": str(position),
                "auth_asym_id": "X",
                "auth_seq_id": str(100 + position),
                "insertion_code": "A" if position == 2 else "",
                "gc_position": str(position),
                "uniprot_position": str(648 + position),
                "expected_residue": expected[position],
                "deposited_residue": expected[position],
                "coordinate_status": "observed",
                "discrepancy": "",
            }
        )
    return rows


def write_residue_map(path, rows):
    import csv

    with path.open("w", encoding="utf-8", newline="") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def hotspot(position, site="3D8"):
    expected = {1: "A", 2: "C", 3: "D"}[position]
    residue_name = {1: "ALA", 2: "CYS", 3: "ASP"}[position]
    return {
        "pdb_id": "5LJY",
        "model_id": "1",
        "entity_id": "1",
        "label_asym_id": "A",
        "label_seq_id": str(position),
        "auth_asym_id": "X",
        "auth_seq_id": str(100 + position),
        "insertion_code": "A" if position == 2 else "",
        "residue_name": residue_name,
        "gc_position": position,
        "uniprot_position": 648 + position,
        "expected_residue": expected,
        "deposited_residue": expected,
        "site_id": site,
        "evidence_claim_ids": ["nonviral_fixture_site"],
        "coordinate_status": "observed",
        "backbone_ordered": True,
        "fully_modeled": True,
        "exposure_evidence": {"outcome": "pass", "contextual_accessibility_ratio": 0.5},
        "occlusion_evidence": {"non_occluded": True, "assay_occupancy": "unknown"},
    }


class TargetBuilderTests(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory()
        self.root = Path(self.temporary.name) / "root"
        self.root.mkdir()
        payload = fixture_cif().encode("utf-8")
        self.source_sha256 = hashlib.sha256(payload).hexdigest()
        snapshot = self.root / "data" / "snapshots" / "5LJY" / f"{self.source_sha256}-5LJY.cif"
        snapshot.parent.mkdir(parents=True)
        snapshot.write_bytes(payload)
        manifest = {
            "schema_version": 1,
            "current": {"5LJY": self.source_sha256},
            "snapshots": [
                {
                    "source_id": "5LJY",
                    "kind": "mmcif",
                    "sha256": self.source_sha256,
                    "bytes": len(payload),
                    "path": snapshot.relative_to(self.root).as_posix(),
                    "retrieved_at": "2026-01-01T00:00:00Z",
                    "revision_or_release": "fixture-revision",
                    "retrievals": [{"source_url": "https://example.invalid/nonviral-fixture.cif"}],
                }
            ],
        }
        write_json(self.root / "data" / "manifest.json", manifest)
        self.audit_dir = self.root / "artifacts" / "stage1" / "audit-fixture"
        self.audit_dir.mkdir(parents=True)
        self.audit = {
            "schema_version": 1,
            "run_id": "audit-nonviral-fixture",
            "status": "pass",
            "validation": {"status": "pass"},
            "source_references": {"5LJY": {"sha256": self.source_sha256}},
            "structures": [
                {
                    "pdb_id": "5LJY",
                    "gc_chains": [{"entity_id": "1", "label_asym_id": "A", "auth_asym_id": "X"}],
                    "deposited_glycan_annotations": {"entity_ids": ["3"]},
                }
            ],
        }
        write_json(self.audit_dir / "target_audit.json", self.audit)
        write_residue_map(self.audit_dir / "residue_map.tsv", residue_map_rows())
        self.policy_path = self.root / "config" / "site_decision_policy.json"
        write_json(self.policy_path, fixture_policy())
        self.structure_dir = self.root / "artifacts" / "stage1" / "structure"
        self.structure_dir.mkdir()
        contact = {
            "pdb_id": "5LJY",
            "model_id": "1",
            "gc_entity_id": "1",
            "gc_label_asym_id": "A",
            "gc_auth_asym_id": "X",
            "gc_label_seq_id": "1",
            "gc_auth_seq_id": "101",
            "gc_insertion_code": "",
            "a5_entity_id": "2",
            "a5_label_asym_id": "B",
            "a5_auth_asym_id": "H",
            "a5_label_seq_id": "1",
            "a5_auth_seq_id": "201",
            "a5_insertion_code": "",
            "distance_angstrom": 3.9,
            "source_sha256": self.source_sha256,
        }
        contacts = {
            "schema_version": 1,
            "status": "recorded",
            "deterministic": True,
            "audit_run_id": self.audit["run_id"],
            "input_provenance": {"target_audit_sha256": sha256_file(self.audit_dir / "target_audit.json")},
            "structures": [
                {
                    "pdb_id": "5LJY",
                    "source_sha256": self.source_sha256,
                    "selected_model_id": "1",
                    "cutoffs": {
                        label: {"contact_count": 1, "contacts": [contact]}
                        for label in ("4.0", "4.5", "5.0")
                    },
                    "nested_contact_validation": {"status": "pass"},
                    "round_trip_validation": {"status": "pass"},
                }
            ],
            "validation": {"status": "pass"},
        }
        self.contacts_path = self.structure_dir / "a5_contacts.json"
        write_json(self.contacts_path, contacts)
        self.evaluation_dir = self.root / "evaluation"
        self.evaluation_target = self.evaluation_dir / "target_5LJY_gc.pdb"
        self.decision_path = self.root / "artifacts" / "stage1" / "orchestration" / "site_decision_review.json"
        self.decision_path.parent.mkdir()

    def tearDown(self):
        self.temporary.cleanup()

    def evaluate(self, contacts=None):
        return run_evaluation(self.root, self.audit_dir, self.evaluation_dir, contacts)

    def write_metrics(self):
        evaluation = read_json(self.evaluation_dir / "evaluation_target.json")
        metrics = {
            "schema_version": 1,
            "status": "recorded",
            "deterministic": True,
            "audit_run_id": self.audit["run_id"],
            "input_provenance": {
                "target_audit_sha256": sha256_file(self.audit_dir / "target_audit.json"),
                "source_sha256": {"5LJY": self.source_sha256},
            },
            "cleaned_target": {
                "path": "evaluation/target_5LJY_gc.pdb",
                "sha256": evaluation["target_sha256"],
            },
        }
        path = self.structure_dir / "patch_metrics.json"
        write_json(path, metrics)
        return path

    def write_decision(self, branch="primary", hotspots=None):
        metrics_path = self.write_metrics()
        evaluation = read_json(self.evaluation_dir / "evaluation_target.json")
        if branch == "primary":
            outcomes = {"3D8": "suitable", "A5/3G1": "unresolved"}
            decision = {
                "primary": "3D8",
                "secondary": "A5_3G1",
                "run_scope": "non_canary_candidate_for_primary_only",
                "canary_only": False,
                "hotspots": [hotspot(position) for position in (1, 2, 3)] if hotspots is None else hotspots,
            }
        elif branch == "canary":
            outcomes = {"3D8": "unresolved", "A5/3G1": "unresolved"}
            decision = {
                "primary": None,
                "secondary": "A5_3G1",
                "run_scope": "canary_only",
                "canary_only": True,
                "hotspots": [] if hotspots is None else hotspots,
            }
        elif branch == "none":
            outcomes = {"3D8": "unsuitable", "A5/3G1": "unsuitable"}
            decision = {"primary": None, "secondary": "A5_3G1", "run_scope": "no_generation", "canary_only": False, "hotspots": []}
        else:
            raise ValueError(branch)
        document = {
            "schema_version": 1,
            "reviewed_at": "2026-01-02T00:00:00Z",
            "reviewer": {"name": "Independent nonviral fixture reviewer", "independent": True},
            "provenance": {
                "policy": {
                    "policy_id": "nonviral-fixture-policy",
                    "path": "config/site_decision_policy.json",
                    "sha256": sha256_file(self.policy_path),
                },
                "patch_metrics": {
                    "path": metrics_path.relative_to(self.root).as_posix(),
                    "sha256": sha256_file(metrics_path),
                },
                "source_digests": {"5LJY": self.source_sha256},
                "cleaned_target": {
                    "path": "evaluation/target_5LJY_gc.pdb",
                    "sha256": evaluation["target_sha256"],
                },
                "a5_contacts": {"sha256": sha256_file(self.contacts_path)},
            },
            "sites": {site: {"outcome": outcome} for site, outcome in outcomes.items()},
            "decision": decision,
        }
        write_json(self.decision_path, document)
        return document

    def finalize(self, output_name="final"):
        return run_final(
            self.root,
            self.audit_dir,
            self.evaluation_target,
            self.decision_path,
            self.root / output_name,
        )

    def test_evaluation_cleans_records_preserves_ids_and_is_deterministic(self):
        first = self.evaluate()
        second_dir = self.root / "evaluation-second"
        second = run_evaluation(self.root, self.audit_dir, second_dir)
        self.assertEqual(first, second)
        self.assertEqual({path.name for path in self.evaluation_dir.iterdir()}, {"target_5LJY_gc.pdb", "evaluation_target.json"})
        for name in ("target_5LJY_gc.pdb", "evaluation_target.json"):
            self.assertEqual((self.evaluation_dir / name).read_bytes(), (second_dir / name).read_bytes())
        document = read_json(self.evaluation_dir / "evaluation_target.json")
        pdb = self.evaluation_target.read_text(encoding="ascii")
        self.assertTrue(all(len(line) <= 80 for line in pdb.splitlines()))
        self.assertEqual(document["source_sha256"], self.source_sha256)
        self.assertEqual(document["target_sha256"], hashlib.sha256(self.evaluation_target.read_bytes()).hexdigest())
        self.assertEqual(document["selected_entity"]["entity_id"], "1")
        self.assertEqual(document["selected_chain"]["auth_asym_id"], "X")
        self.assertIn("LS=2 AA=X AS=102 IC=A", pdb)
        self.assertIn(" 102A", pdb)
        self.assertNotIn("NAG", pdb)
        self.assertNotIn("HOH", pdb)
        self.assertNotIn("scFvA5", pdb)
        self.assertEqual(document["round_trip_validation"]["status"], "pass")
        self.assertEqual(document["glycan_treatment"]["N280_assay_occupancy"], "unknown")
        reasons = document["removed_record_inventory"]["counts_by_reason"]
        self.assertEqual(reasons["A5_antibody_removed"], 1)
        self.assertEqual(reasons["deposited_glycan_removed_from_cleaned_exposure_context"], 1)
        self.assertEqual(reasons["water_removed"], 1)
        self.assertEqual(reasons["target_hydrogen_or_deuterium_excluded"], 1)
        self.assertFalse(document["site_decision_performed"])

    def test_evaluation_requires_completed_real_contacts_before_writing(self):
        self.contacts_path.unlink()
        with self.assertRaisesRegex(Stage1Error, "exactly one completed real a5_contacts"):
            self.evaluate()
        self.assertFalse(self.evaluation_dir.exists())

    def test_explicit_contacts_disambiguate_historical_artifacts(self):
        historical = self.structure_dir.parent / "historical" / "a5_contacts.json"
        historical.parent.mkdir()
        shutil.copy(self.contacts_path, historical)

        result = self.evaluate(self.contacts_path)

        self.assertEqual(result["status"], "cleaned_target_recorded")
        document = read_json(self.evaluation_dir / "evaluation_target.json")
        self.assertEqual(document["a5_contacts"]["sha256"], sha256_file(self.contacts_path))

    def test_final_reuses_bytes_and_validates_full_hotspot_identifiers(self):
        self.evaluate()
        self.write_decision()
        result = self.finalize()
        self.assertEqual(result["hotspot_count"], 3)
        output = self.root / "final"
        self.assertEqual({path.name for path in output.iterdir()}, {"target_5LJY_gc.pdb", "target_config.json"})
        self.assertEqual((output / "target_5LJY_gc.pdb").read_bytes(), self.evaluation_target.read_bytes())
        config = read_json(output / "target_config.json")
        self.assertEqual(config["primary"], "3D8")
        self.assertEqual(config["secondary"], "A5_3G1")
        self.assertFalse(config["decision"]["generation_authorized"])
        self.assertTrue(config["decision"]["large_generation_blocked"])
        self.assertEqual(config["hotspot_validation"]["counts_by_site"], {"3D8": 3, "A5_3G1": 0})
        insertion = next(row for row in config["hotspots"] if row["gc_position"] == 2)
        self.assertEqual(insertion["insertion_code"], "A")
        self.assertEqual(insertion["archive_seq_id"], "2")
        self.assertEqual(insertion["author_seq_id"], "102")
        self.assertEqual(insertion["cleaned_target_lookup"]["status"], "pass")
        self.assertEqual(config["policy_provenance"]["sha256"], sha256_file(self.policy_path))
        self.assertEqual(config["decision_provenance"]["sha256"], sha256_file(self.decision_path))
        self.assertEqual(config["uncertainties"]["assay_conformation"], "unknown")
        self.assertEqual(config["uncertainties"]["his_tag_placement"], "unconfirmed")

    def test_final_is_deterministic(self):
        self.evaluate()
        self.write_decision()
        self.finalize("final-first")
        self.finalize("final-second")
        for name in ("target_5LJY_gc.pdb", "target_config.json"):
            self.assertEqual((self.root / "final-first" / name).read_bytes(), (self.root / "final-second" / name).read_bytes())

    def test_canary_and_no_generation_do_not_fabricate_hotspots(self):
        self.evaluate()
        self.write_decision("canary")
        result = self.finalize("canary-final")
        self.assertEqual(result["hotspot_count"], 0)
        canary = read_json(self.root / "canary-final" / "target_config.json")
        self.assertTrue(canary["canary_only"])
        self.assertFalse(canary["canary_authorized"])
        self.assertFalse(canary["generation_ready"])
        self.assertEqual(canary["hotspots"], [])
        self.assertEqual(canary["hotspot_validation"]["status"], "blocked_no_eligible_hotspots")
        self.assertIsNone(canary["hotspot_validation"]["all_decision_required_hotspots_present_with_observed_coordinates"])
        self.assertEqual(canary["decision"]["generation_status"], "canary_only_unresolved")
        self.write_decision("none")
        self.finalize("none-final")
        none = read_json(self.root / "none-final" / "target_config.json")
        self.assertTrue(none["no_generation"])
        self.assertEqual(none["hotspots"], [])
        self.assertEqual(none["decision"]["generation_status"], "no_generation")

    def test_final_rejects_absent_or_ambiguous_required_hotspot(self):
        self.evaluate()
        invalid = hotspot(1)
        invalid["auth_seq_id"] = "999"
        self.write_decision(hotspots=[invalid, hotspot(2), hotspot(3)])
        with self.assertRaisesRegex(Stage1Error, "absent from the cleaned target"):
            self.finalize()
        self.write_decision(hotspots=[hotspot(1), hotspot(1), hotspot(3)])
        with self.assertRaisesRegex(Stage1Error, "duplicate hotspot"):
            self.finalize()

    def test_final_rejects_tampered_evaluation_target(self):
        self.evaluate()
        self.write_decision()
        with self.evaluation_target.open("a", encoding="ascii") as handle:
            handle.write("ATOM      1  CA  ALA X 101      99.000  99.000  99.000  1.00 20.00           C\n")
        with self.assertRaisesRegex(Stage1Error, "digest does not match"):
            self.finalize()

    def test_final_rejects_source_policy_metrics_and_decision_provenance_mismatches(self):
        self.evaluate()
        for key in ("source_digests", "policy", "patch_metrics", "cleaned_target"):
            document = self.write_decision()
            if key == "source_digests":
                document["provenance"][key]["5LJY"] = "0" * 64
            else:
                document["provenance"][key]["sha256"] = "0" * 64
            write_json(self.decision_path, document)
            with self.assertRaises(Stage1Error):
                self.finalize()

    def test_final_rejects_decision_that_contradicts_frozen_matrix(self):
        self.evaluate()
        document = self.write_decision("canary")
        document["decision"]["primary"] = "A5_3G1"
        write_json(self.decision_path, document)
        with self.assertRaisesRegex(Stage1Error, "contradicts the frozen policy"):
            self.finalize()

    def test_provisional_canary_uses_successor_policy_and_preserves_caveats(self):
        self.evaluate()
        original_policy_digest = sha256_file(self.policy_path)
        successor = fixture_policy()
        successor["policy_id"] = "nonviral-hackathon-provisional-policy"
        successor["policy_mode"] = "hackathon_provisional"
        successor["supersedes"] = {
            "policy_id": "nonviral-fixture-policy",
            "path": "config/site_decision_policy.json",
            "sha256": original_policy_digest,
        }
        successor_path = self.root / "config" / "site_decision_policy_hackathon.json"
        write_json(successor_path, successor)
        self.decision_path = self.decision_path.with_name("site_decision_review_hackathon.json")
        document = self.write_decision("canary", hotspots=[hotspot(position) for position in (1, 2, 3)])
        document["decision"].update(
            {
                "canary_authorized": True,
                "evidence_status": "computed_provisional",
                "caveat_ledger": ["Domain assignments are incomplete.", "Large generation remains blocked."],
            }
        )
        document["provenance"]["policy"] = {
            "policy_id": successor["policy_id"],
            "path": "config/site_decision_policy_hackathon.json",
            "sha256": sha256_file(successor_path),
        }
        write_json(self.decision_path, document)

        result = run_final(
            self.root,
            self.audit_dir,
            self.evaluation_target,
            self.decision_path,
            self.root / "provisional-final",
            policy_path=successor_path,
        )

        self.assertEqual(result["generation_status"], "provisional_canary_ready")
        config = read_json(self.root / "provisional-final" / "target_config.json")
        self.assertTrue(config["generation_ready"])
        self.assertTrue(config["decision"]["generation_authorized"])
        self.assertFalse(config["decision"]["live_provider_authorized"])
        self.assertTrue(config["decision"]["large_generation_blocked"])
        self.assertEqual(config["evidence_status"], "computed_provisional")
        self.assertEqual(config["caveat_ledger"], document["decision"]["caveat_ledger"])
        self.assertEqual(config["hotspot_validation"]["status"], "provisional_verified")
        self.assertEqual(config["decision_provenance"]["path"], "artifacts/stage1/orchestration/site_decision_review_hackathon.json")
        self.assertEqual(config["policy_provenance"]["supersedes"]["sha256"], original_policy_digest)
        self.assertEqual(sha256_file(self.policy_path), original_policy_digest)

    def test_cli_runs_both_modes(self):
        argv = [
            "evaluation",
            "--root",
            str(self.root),
            "--audit-dir",
            str(self.audit_dir),
            "--output-dir",
            str(self.evaluation_dir),
        ]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(argv), 0)
        self.write_decision()
        argv = [
            "final",
            "--root",
            str(self.root),
            "--audit-dir",
            str(self.audit_dir),
            "--evaluation-target",
            str(self.evaluation_target),
            "--site-decision",
            str(self.decision_path),
            "--output-dir",
            str(self.root / "cli-final"),
        ]
        with redirect_stdout(io.StringIO()):
            self.assertEqual(main(argv), 0)
        self.assertTrue((self.root / "cli-final" / "target_config.json").is_file())


if __name__ == "__main__":
    unittest.main()
