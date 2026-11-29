import argparse
import io
import json
import math
import shlex
import sys
import warnings
from collections import defaultdict
from dataclasses import dataclass
from pathlib import Path

from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.PDBParser import PDBParser

from stage1.evidence import load_residue_map
from stage1.manifest import source_references, verify_sources
from stage1.mmcif_audit import cif_rows, clean, one_letter
from stage1.structure.coordinates import identify_entities, numeric_text
from stage1.util import Stage1Error, atomic_write, read_json, sha256_bytes, sha256_file, write_json


PDB_ID = "5LJY"
TARGET_FILENAME = "target_5LJY_gc.pdb"
EVALUATION_FILENAME = "evaluation_target.json"
CONFIG_FILENAME = "target_config.json"
CUTOFF_LABELS = ("4.0", "4.5", "5.0")
WATER_COMPONENTS = {"HOH", "DOD"}
MISSING = object()


@dataclass(frozen=True)
class SourceAtom:
    source_index: int
    source_atom_id: str
    record_type: str
    model_id: str
    entity_id: str
    label_asym_id: str
    label_seq_id: str
    auth_asym_id: str
    auth_seq_id: str
    insertion_code: str
    label_comp_id: str
    auth_comp_id: str
    label_atom_id: str
    auth_atom_id: str
    altloc_id: str
    element: str
    coord: tuple
    occupancy: object
    b_factor: object

    @property
    def residue_key(self):
        return (
            self.model_id,
            self.entity_id,
            self.label_asym_id,
            self.label_seq_id,
            self.auth_asym_id,
            self.auth_seq_id,
            self.insertion_code,
            self.label_comp_id,
            self.auth_comp_id,
        )

    def residue_identity(self):
        keys = (
            "model_id",
            "entity_id",
            "label_asym_id",
            "label_seq_id",
            "auth_asym_id",
            "auth_seq_id",
            "insertion_code",
            "label_comp_id",
            "auth_comp_id",
        )
        return dict(zip(keys, self.residue_key))


def _finite_number(value, field):
    try:
        result = float(value)
    except (TypeError, ValueError) as error:
        raise Stage1Error(f"Invalid {field}: {value}") from error
    if not math.isfinite(result):
        raise Stage1Error(f"Non-finite {field}: {value}")
    return result


def _optional_number(value, field):
    value = clean(value)
    return _finite_number(value, field) if value else None


def _source_atoms(path):
    rows = cif_rows(MMCIF2Dict(str(path)), "_atom_site")
    if not rows:
        raise Stage1Error(f"No atom records in verified source {path}")
    atoms = []
    for index, row in enumerate(rows):
        record_type = clean(row.get("group_PDB")).upper()
        if record_type not in {"ATOM", "HETATM"}:
            raise Stage1Error(f"Unsupported atom record type {record_type!r} in {path}")
        label_atom_id = clean(row.get("label_atom_id"))
        auth_atom_id = clean(row.get("auth_atom_id")) or label_atom_id
        label_comp_id = clean(row.get("label_comp_id")).upper()
        auth_comp_id = (clean(row.get("auth_comp_id")) or label_comp_id).upper()
        entity_id = clean(row.get("label_entity_id"))
        label_asym_id = clean(row.get("label_asym_id"))
        auth_asym_id = clean(row.get("auth_asym_id"))
        auth_seq_id = clean(row.get("auth_seq_id"))
        element = clean(row.get("type_symbol")).upper()
        required = {
            "label_atom_id": label_atom_id,
            "label_comp_id": label_comp_id,
            "label_entity_id": entity_id,
            "label_asym_id": label_asym_id,
            "auth_asym_id": auth_asym_id,
            "auth_seq_id": auth_seq_id,
            "type_symbol": element,
        }
        absent = [name for name, value in required.items() if not value]
        if absent:
            raise Stage1Error(f"Atom record lacks required identifiers {absent}: {row}")
        coord = tuple(_finite_number(row.get(name), name) for name in ("Cartn_x", "Cartn_y", "Cartn_z"))
        atoms.append(
            SourceAtom(
                source_index=index,
                source_atom_id=clean(row.get("id")),
                record_type=record_type,
                model_id=clean(row.get("pdbx_PDB_model_num")) or "1",
                entity_id=entity_id,
                label_asym_id=label_asym_id,
                label_seq_id=clean(row.get("label_seq_id")),
                auth_asym_id=auth_asym_id,
                auth_seq_id=auth_seq_id,
                insertion_code=clean(row.get("pdbx_PDB_ins_code")),
                label_comp_id=label_comp_id,
                auth_comp_id=auth_comp_id,
                label_atom_id=label_atom_id,
                auth_atom_id=auth_atom_id,
                altloc_id=clean(row.get("label_alt_id")),
                element=element,
                coord=coord,
                occupancy=_optional_number(row.get("occupancy"), "occupancy"),
                b_factor=_optional_number(row.get("B_iso_or_equiv"), "B_iso_or_equiv"),
            )
        )
    return atoms


def _audit_context(root, audit_dir):
    root = Path(root)
    audit_dir = Path(audit_dir)
    audit_path = audit_dir / "target_audit.json"
    residue_map_path = audit_dir / "residue_map.tsv"
    if not residue_map_path.is_file():
        raise Stage1Error(f"Missing residue map: {residue_map_path}")
    target_audit = read_json(audit_path)
    if target_audit.get("status") != "pass" or target_audit.get("validation", {}).get("status") != "pass":
        raise Stage1Error("The target audit and its validation must pass")
    verified = verify_sources(root, [PDB_ID])
    source = verified[PDB_ID]
    reference = target_audit.get("source_references", {}).get(PDB_ID, {})
    if reference.get("sha256") != source.sha256:
        raise Stage1Error("The current 5LJY snapshot differs from the target audit")
    structures = [row for row in target_audit.get("structures", []) if row.get("pdb_id") == PDB_ID]
    if len(structures) != 1:
        raise Stage1Error("The target audit must contain exactly one 5LJY structure")
    return {
        "root": root,
        "audit_dir": audit_dir,
        "audit_path": audit_path,
        "residue_map_path": residue_map_path,
        "target_audit": target_audit,
        "source": source,
        "structure_audit": structures[0],
    }


def _contact_path(root, audit_run_id, explicit_path=None):
    if explicit_path is not None:
        path = Path(explicit_path)
        if not path.is_absolute():
            path = Path(root) / path
        if not path.is_file():
            raise Stage1Error(f"Declared A5 contacts do not exist: {path}")
        return path
    artifact_root = Path(root) / "artifacts" / "stage1"
    candidates = sorted(artifact_root.rglob("a5_contacts.json")) if artifact_root.is_dir() else []
    matching = []
    for path in candidates:
        try:
            document = read_json(path)
        except (OSError, ValueError):
            continue
        if document.get("audit_run_id") == audit_run_id:
            matching.append(path)
    if len(matching) != 1:
        raise Stage1Error(
            "Evaluation requires exactly one completed real a5_contacts.json under artifacts/stage1 "
            f"for audit {audit_run_id}; found {len(matching)}"
        )
    return matching[0]


def _validate_contacts(document, path, context):
    audit = context["target_audit"]
    if document.get("schema_version") != 1 or document.get("status") != "recorded":
        raise Stage1Error(f"A5 contacts are not a completed schema-1 record: {path}")
    if document.get("deterministic") is not True or document.get("audit_run_id") != audit.get("run_id"):
        raise Stage1Error("A5 contacts are not deterministic outputs of the current audit")
    if document.get("validation", {}).get("status") != "pass":
        raise Stage1Error("A5 contact round-trip validation has not passed")
    provenance = document.get("input_provenance", {})
    if provenance.get("target_audit_sha256") != sha256_file(context["audit_path"]):
        raise Stage1Error("A5 contact target-audit digest mismatch")
    structures = [row for row in document.get("structures", []) if row.get("pdb_id") == PDB_ID]
    if len(structures) != 1:
        raise Stage1Error("A5 contacts must contain exactly one 5LJY record")
    structure = structures[0]
    if structure.get("source_sha256") != context["source"].sha256:
        raise Stage1Error("A5 contact source SHA-256 differs from the verified 5LJY snapshot")
    if structure.get("nested_contact_validation", {}).get("status") != "pass":
        raise Stage1Error("A5 contact nesting validation has not passed")
    if structure.get("round_trip_validation", {}).get("status") != "pass":
        raise Stage1Error("A5 contact source round-trip validation has not passed")
    cutoffs = structure.get("cutoffs", {})
    if set(cutoffs) != set(CUTOFF_LABELS):
        raise Stage1Error("A5 contacts must contain completed 4.0, 4.5 and 5.0 A maps")
    for label in CUTOFF_LABELS:
        contacts = cutoffs[label].get("contacts")
        if not isinstance(contacts, list) or cutoffs[label].get("contact_count") != len(contacts):
            raise Stage1Error(f"A5 contact inventory is incomplete at {label} A")
        for contact in contacts:
            if contact.get("source_sha256") != context["source"].sha256:
                raise Stage1Error("An A5 contact row has a source digest mismatch")
            if contact.get("model_id") != structure.get("selected_model_id"):
                raise Stage1Error("An A5 contact row has an ambiguous model identifier")
    return structure


def _load_and_validate_contacts(path, context):
    document = read_json(path)
    _validate_contacts(document, path, context)
    return document


def _relative_path(root, path):
    try:
        return Path(path).resolve().relative_to(Path(root).resolve()).as_posix()
    except ValueError as error:
        raise Stage1Error(f"Provenance path is outside the project root: {path}") from error


def _removal_reason(atom, selected, glycan_entity_ids, polymer_entity_ids):
    if atom.entity_id == selected["a5_entity_id"]:
        return "A5_antibody_removed"
    if atom.entity_id == selected["gc_entity_id"] and atom.label_asym_id == selected["gc_label_asym_id"]:
        if not atom.label_seq_id:
            return "non_polymer_record_on_selected_chain_removed"
        if atom.element in {"H", "D"}:
            return "target_hydrogen_or_deuterium_excluded"
        return None
    if atom.entity_id in glycan_entity_ids:
        return "deposited_glycan_removed_from_cleaned_exposure_context"
    if atom.label_comp_id in WATER_COMPONENTS or atom.auth_comp_id in WATER_COMPONENTS:
        return "water_removed"
    if atom.entity_id in polymer_entity_ids:
        return "non_target_polymer_or_non_selected_chain_removed"
    if atom.entity_id == selected["gc_entity_id"]:
        return "non_selected_gc_chain_or_non_polymer_record_removed"
    return "explicit_non_target_non_polymer_record_removed"


def _atom_summary(atom):
    return {
        "source_atom_id": atom.source_atom_id,
        "label_atom_id": atom.label_atom_id,
        "auth_atom_id": atom.auth_atom_id,
        "altloc_id": atom.altloc_id,
        "element": atom.element,
    }


def _removed_inventory(groups):
    records = []
    for (reason, residue_key), atoms in groups.items():
        identity = dict(
            zip(
                (
                    "model_id",
                    "entity_id",
                    "label_asym_id",
                    "label_seq_id",
                    "auth_asym_id",
                    "auth_seq_id",
                    "insertion_code",
                    "label_comp_id",
                    "auth_comp_id",
                ),
                residue_key,
            )
        )
        records.append(
            {
                "reason": reason,
                **identity,
                "record_types": sorted({atom.record_type for atom in atoms}),
                "atom_count": len(atoms),
                "atoms": [_atom_summary(atom) for atom in atoms],
            }
        )
    records.sort(
        key=lambda row: (
            row["reason"],
            numeric_text(row["model_id"]),
            row["entity_id"],
            row["label_asym_id"],
            numeric_text(row["label_seq_id"]),
            numeric_text(row["auth_seq_id"]),
            row["insertion_code"],
            row["auth_comp_id"],
        )
    )
    return {
        "removed_atom_record_count": sum(row["atom_count"] for row in records),
        "removed_residue_model_record_count": len(records),
        "counts_by_reason": {
            reason: sum(row["atom_count"] for row in records if row["reason"] == reason)
            for reason in sorted({row["reason"] for row in records})
        },
        "records": records,
    }


def _atom_sort_key(atom):
    return (
        numeric_text(atom.model_id),
        atom.label_asym_id,
        numeric_text(atom.label_seq_id),
        numeric_text(atom.auth_seq_id),
        atom.insertion_code,
        atom.auth_comp_id,
        atom.source_index,
    )


def _residue_groups(atoms):
    groups = defaultdict(list)
    for atom in atoms:
        groups[atom.residue_key].append(atom)
    return groups


def _pdb_token(value):
    value = str(value) if str(value) else "."
    if any(character.isspace() for character in value):
        raise Stage1Error(f"PDB archive identifier cannot contain whitespace: {value!r}")
    return value


def _fixed_decimal(value, digits, field):
    text = f"{value:.{digits}f}"
    if float(text) != value:
        raise Stage1Error(f"PDB precision would change {field}: {value}")
    return text


def _atom_line(atom, serial):
    if len(atom.auth_asym_id) != 1:
        raise Stage1Error(f"PDB author chain ID must be one character: {atom.auth_asym_id!r}")
    if len(atom.insertion_code) > 1 or len(atom.auth_comp_id) > 3 or len(atom.auth_atom_id) > 4:
        raise Stage1Error("An author residue/atom identifier cannot be represented in PDB format")
    if len(atom.element) > 2:
        raise Stage1Error(f"Invalid PDB element: {atom.element}")
    try:
        author_seq = int(atom.auth_seq_id)
    except ValueError as error:
        raise Stage1Error(f"PDB author sequence ID is not an integer: {atom.auth_seq_id}") from error
    if not -999 <= author_seq <= 9999:
        raise Stage1Error(f"PDB author sequence ID is outside the four-column range: {author_seq}")
    atom_name = atom.auth_atom_id
    atom_field = f" {atom_name:<3}" if len(atom_name) < 4 and len(atom.element) == 1 else f"{atom_name:<4}"
    occupancy = _fixed_decimal(atom.occupancy, 2, "occupancy") if atom.occupancy is not None else " " * 6
    b_factor = _fixed_decimal(atom.b_factor, 2, "B-factor") if atom.b_factor is not None else " " * 6
    coordinates = [_fixed_decimal(value, 3, "coordinate") for value in atom.coord]
    line = (
        f"{atom.record_type:<6}{serial:5d} {atom_field}{atom.altloc_id or ' ':1}{atom.auth_comp_id:>3} "
        f"{atom.auth_asym_id}{author_seq:4d}{atom.insertion_code or ' ':1}   "
        f"{coordinates[0]:>8}{coordinates[1]:>8}{coordinates[2]:>8}{occupancy:>6}{b_factor:>6}          "
        f"{atom.element:>2}"
    )
    if len(line) > 80:
        raise Stage1Error("PDB atom line exceeds 80 columns")
    return f"{line:<80}"


def _build_pdb(retained, selected):
    ordered = sorted(retained, key=_atom_sort_key)
    models = sorted({atom.model_id for atom in ordered}, key=numeric_text)
    lines = [
        "TITLE     CLEANED 5LJY GC TARGET; A5 AND NON-TARGET RECORDS REMOVED",
        f"REMARK 900 SOURCE_PDB_ID {PDB_ID}",
        f"REMARK 900 SELECTED_ENTITY_ID {_pdb_token(selected['gc_entity_id'])}",
        f"REMARK 900 SELECTED_LABEL_ASYM_ID {_pdb_token(selected['gc_label_asym_id'])}",
        "REMARK 900 ID_FORMAT M E LA LS AA AS IC LC AC; dot means blank",
    ]
    groups = _residue_groups(ordered)
    id_fields = ("M", "E", "LA", "LS", "AA", "AS", "IC", "LC", "AC")
    for residue_key in sorted(groups, key=lambda key: _atom_sort_key(groups[key][0])):
        line = "REMARK 900 IDMAP " + " ".join(
            f"{key}={_pdb_token(value)}" for key, value in zip(id_fields, residue_key)
        )
        if len(line) > 80:
            raise Stage1Error("PDB archive ID mapping exceeds 80 columns")
        lines.append(line)
    for model_id in models:
        try:
            model_number = int(model_id)
        except ValueError as error:
            raise Stage1Error(f"PDB model ID must be an integer: {model_id}") from error
        if not 1 <= model_number <= 9999:
            raise Stage1Error(f"PDB model ID is outside the supported range: {model_id}")
        lines.append(f"MODEL     {model_number:4d}")
        serial = 1
        for atom in (row for row in ordered if row.model_id == model_id):
            if serial > 99999:
                raise Stage1Error("PDB atom serial overflow; split is not permitted for this target")
            lines.append(_atom_line(atom, serial))
            serial += 1
        if serial > 99999:
            raise Stage1Error("PDB TER serial overflow")
        last = [row for row in ordered if row.model_id == model_id][-1]
        lines.append(
            f"TER   {serial:5d}      {last.auth_comp_id:>3} {last.auth_asym_id}"
            f"{int(last.auth_seq_id):4d}{last.insertion_code or ' ':1}"
        )
        lines.append("ENDMDL")
    lines.append("END")
    return "\n".join(lines) + "\n"


def _parse_idmaps(lines):
    maps = []
    for line in lines:
        if not line.startswith("REMARK 900 IDMAP "):
            continue
        try:
            tokens = shlex.split(line[len("REMARK 900 IDMAP ") :])
            compact = dict(token.split("=", 1) for token in tokens)
        except ValueError as error:
            raise Stage1Error("Invalid archive ID mapping in exported PDB") from error
        required = {"M", "E", "LA", "LS", "AA", "AS", "IC", "LC", "AC"}
        if set(compact) != required:
            raise Stage1Error("Incomplete archive ID mapping in exported PDB")
        names = ("MODEL", "ENTITY", "LABEL_ASYM", "LABEL_SEQ", "AUTH_ASYM", "AUTH_SEQ", "ICODE", "LABEL_COMP", "AUTH_COMP")
        record = dict(zip(names, (compact[key] for key in ("M", "E", "LA", "LS", "AA", "AS", "IC", "LC", "AC"))))
        maps.append({key: ("" if value == "." else value) for key, value in record.items()})
    return maps


def _parse_exported(text, expected):
    lines = text.splitlines()
    idmaps = _parse_idmaps(lines)
    by_author = {}
    for row in idmaps:
        key = (row["MODEL"], row["AUTH_ASYM"], row["AUTH_SEQ"], row["ICODE"], row["AUTH_COMP"])
        if key in by_author:
            raise Stage1Error(f"Ambiguous archive/author residue mapping in PDB: {key}")
        by_author[key] = row
    observed = []
    model_id = None
    for line in lines:
        if line.startswith("MODEL "):
            model_id = str(int(line[10:14]))
        elif line.startswith("ENDMDL"):
            model_id = None
        elif line.startswith(("ATOM  ", "HETATM")):
            if model_id is None:
                raise Stage1Error("An exported atom is outside a MODEL record")
            try:
                row = {
                    "record_type": line[0:6].strip(),
                    "model_id": model_id,
                    "auth_asym_id": line[21],
                    "auth_seq_id": str(int(line[22:26])),
                    "insertion_code": "" if line[26] == " " else line[26],
                    "auth_comp_id": line[17:20].strip(),
                    "auth_atom_id": line[12:16].strip(),
                    "altloc_id": "" if line[16] == " " else line[16],
                    "coord": tuple(float(line[start:end]) for start, end in ((30, 38), (38, 46), (46, 54))),
                    "occupancy": float(line[54:60]) if line[54:60].strip() else None,
                    "b_factor": float(line[60:66]) if line[60:66].strip() else None,
                    "element": line[76:78].strip(),
                }
            except ValueError as error:
                raise Stage1Error("Cannot reparse an exported PDB atom record") from error
            map_key = (model_id, row["auth_asym_id"], row["auth_seq_id"], row["insertion_code"], row["auth_comp_id"])
            archive = by_author.get(map_key)
            if archive is None:
                raise Stage1Error(f"Exported atom has no archive ID mapping: {map_key}")
            row.update(
                entity_id=archive["ENTITY"],
                label_asym_id=archive["LABEL_ASYM"],
                label_seq_id=archive["LABEL_SEQ"],
                label_comp_id=archive["LABEL_COMP"],
            )
            observed.append(row)
    expected_ordered = sorted(expected, key=_atom_sort_key)
    fields = (
        "record_type",
        "model_id",
        "entity_id",
        "label_asym_id",
        "label_seq_id",
        "auth_asym_id",
        "auth_seq_id",
        "insertion_code",
        "label_comp_id",
        "auth_comp_id",
        "auth_atom_id",
        "altloc_id",
        "coord",
        "occupancy",
        "b_factor",
        "element",
    )
    expected_tuples = [tuple(getattr(atom, field) for field in fields) for atom in expected_ordered]
    observed_tuples = [tuple(row[field] for field in fields) for row in observed]
    if observed_tuples != expected_tuples:
        raise Stage1Error("Exported coordinates or archive/author identifiers do not round-trip")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        try:
            structure = PDBParser(QUIET=False).get_structure("cleaned_target", io.StringIO(text))
        except Exception as error:
            raise Stage1Error("Biopython cannot parse the exported target PDB") from error
    bio_residues = sorted(
        (str(model.serial_num), chain.id, str(residue.id[1]), "" if residue.id[2] == " " else residue.id[2])
        for model in structure
        for chain in model
        for residue in chain
    )
    archive_residues = sorted(
        (row["MODEL"], row["AUTH_ASYM"], str(int(row["AUTH_SEQ"])), row["ICODE"])
        for row in idmaps
    )
    if bio_residues != archive_residues:
        raise Stage1Error("Biopython residue identifiers do not match exported archive mappings")
    residue_index = defaultdict(list)
    for row in observed:
        key = (
            row["model_id"],
            row["entity_id"],
            row["label_asym_id"],
            row["label_seq_id"],
            row["auth_asym_id"],
            row["auth_seq_id"],
            row["insertion_code"],
            row["auth_comp_id"],
        )
        residue_index[key].append(row)
    proof = {
        "status": "pass",
        "biopython_parser": "Bio.PDB.PDBParser",
        "parser_warnings": [str(item.message) for item in caught],
        "model_count": len({row["model_id"] for row in observed}),
        "residue_model_count": len(residue_index),
        "atom_record_count": len(observed),
        "archive_and_author_identifiers_checked": True,
        "insertion_codes_checked": True,
        "coordinates_checked_without_change": True,
    }
    return proof, observed, residue_index


def _policy_context(root, policy_path=None):
    path = Path(policy_path) if policy_path is not None else Path(root) / "config" / "site_decision_policy.json"
    if not path.is_absolute():
        path = Path(root) / path
    policy = read_json(path)
    if policy.get("schema_version") != 1 or policy.get("status") != "frozen":
        raise Stage1Error("The site decision policy must be frozen")
    return path, policy


def _uncertainties(policy):
    risks = policy["reference_and_structural_context"]["required_risk_register"]
    return {
        "expected_soluble_monomer": risks["expected_soluble_monomer"],
        "assay_conformation": "unknown",
        "N280_glycan": risks["N280_glycan"],
        "N280_assay_occupancy": "unknown",
        "his_tag_placement": "unconfirmed",
        "A5_stabilisation": risks["A5_stabilisation"],
        "A5_3G1_disorder_risk": policy["candidate_sites"]["A5_3G1"]["mandatory_disorder_risk_statement"],
        "geometry_after_A5_removal": "not_established",
    }


def _glycan_treatment(structure_audit):
    annotations = structure_audit.get("deposited_glycan_annotations", {})
    return {
        "deposited_glycan_entity_ids": sorted(annotations.get("entity_ids", [])),
        "deposited_glycan_records": "removed_from_cleaned_target_and_inventoried",
        "deposited_glycan_annotations_retained_as_source_evidence": True,
        "cleaned_target_exposure_context": "retained Gc protein heavy atoms only; deposited glycans excluded",
        "assay_occupancy_inference": "not_supported",
        "N280_assay_occupancy": "unknown",
        "unmodeled_glycan_size_or_reach_inference": "not_supported",
    }


def _selected_record(selected, structure_audit):
    gc = structure_audit["gc_chains"][0]
    return {
        "pdb_id": PDB_ID,
        "entity_id": selected["gc_entity_id"],
        "label_asym_id": selected["gc_label_asym_id"],
        "archive_chain_id": selected["gc_label_asym_id"],
        "auth_asym_id": gc.get("auth_asym_id", ""),
        "author_chain_id": gc.get("auth_asym_id", ""),
        "selection_method": "existing deposited-entity alignment to UniProt Gc 649-1105 in the passing target audit",
    }


def _prepare_evaluation(root, audit_dir, contacts=None):
    context = _audit_context(root, audit_dir)
    policy_path, policy = _policy_context(root)
    contact_path = _contact_path(root, context["target_audit"]["run_id"], contacts)
    contacts = _load_and_validate_contacts(contact_path, context)
    data = MMCIF2Dict(str(context["source"].path))
    selected = identify_entities(data, context["structure_audit"])
    if selected["a5_entity_id"] is None:
        raise Stage1Error("5LJY has no identified A5 entity; refusing to claim A5 removal")
    atoms = _source_atoms(context["source"].path)
    retained = []
    removed = defaultdict(list)
    for atom in atoms:
        reason = _removal_reason(
            atom,
            selected,
            selected["glycan_entity_ids"],
            selected["polymer_entity_ids"],
        )
        if reason is None:
            retained.append(atom)
        else:
            removed[(reason, atom.residue_key)].append(atom)
    if not retained:
        raise Stage1Error("No retained Gc heavy-atom coordinates remain")
    selected_record = _selected_record(selected, context["structure_audit"])
    if not selected_record["auth_asym_id"] or any(atom.auth_asym_id != selected_record["auth_asym_id"] for atom in retained):
        raise Stage1Error("The selected archive chain does not map to one author chain")
    pdb_text = _build_pdb(retained, selected)
    proof, observed, residue_index = _parse_exported(pdb_text, retained)
    if any(atom["entity_id"] != selected["gc_entity_id"] or atom["label_asym_id"] != selected["gc_label_asym_id"] for atom in observed):
        raise Stage1Error("A5 or another non-target record remains in the cleaned target")
    target_bytes = pdb_text.encode("ascii")
    target_sha256 = sha256_bytes(target_bytes)
    source_provenance = source_references({PDB_ID: context["source"]})[PDB_ID]
    source_provenance["path"] = context["source"].record["path"]
    document = {
        "schema_version": 1,
        "mode": "evaluation",
        "status": "cleaned_target_recorded",
        "deterministic": True,
        "pdb_id": PDB_ID,
        "target_file": TARGET_FILENAME,
        "source_sha256": context["source"].sha256,
        "target_sha256": target_sha256,
        "source_snapshot": source_provenance,
        "selected_entity": selected_record,
        "selected_chain": selected_record,
        "audit_run_id": context["target_audit"]["run_id"],
        "input_provenance": {
            "target_audit_path": _relative_path(root, context["audit_path"]),
            "target_audit_sha256": sha256_file(context["audit_path"]),
            "residue_map_path": _relative_path(root, context["residue_map_path"]),
            "residue_map_sha256": sha256_file(context["residue_map_path"]),
            "policy_path": _relative_path(root, policy_path),
            "policy_sha256": sha256_file(policy_path),
            "policy_id": policy["policy_id"],
        },
        "a5_contacts": {
            "path": _relative_path(root, contact_path),
            "sha256": sha256_file(contact_path),
            "status": contacts["status"],
            "completed_before_A5_removal": True,
            "cutoffs_angstrom": [4.0, 4.5, 5.0],
        },
        "cleaning_operations": [
            {"order": 1, "operation": "verified_completed_A5_contact_maps_at_4.0_4.5_5.0_A"},
            {"order": 2, "operation": "selected_the_single_audited_Gc_entity_and_archive_chain"},
            {"order": 3, "operation": "removed_all_A5_entity_records_after_contact_validation"},
            {"order": 4, "operation": "removed_non_target_polymers_waters_ligands_glycans_and_other_non_target_records"},
            {"order": 5, "operation": "excluded_hydrogen_and_deuterium_without_adding_or_rebuilding_atoms"},
            {"order": 6, "operation": "preserved_coordinates_author_numbering_insertion_codes_and_archive_ID_mappings"},
        ],
        "target_inventory": {
            "heavy_atom_record_count": len(observed),
            "residue_model_count": len(residue_index),
            "model_ids": sorted({row["model_id"] for row in observed}, key=numeric_text),
            "all_target_construct_domains_on_selected_chain_retained": True,
        },
        "removed_record_inventory": _removed_inventory(removed),
        "glycan_treatment": _glycan_treatment(context["structure_audit"]),
        "uncertainties": _uncertainties(policy),
        "round_trip_validation": proof,
        "site_decision_performed": False,
        "hotspots_selected": False,
        "generation_authorized": False,
    }
    return target_bytes, document


def run_evaluation(root, audit_dir, output_dir, contacts=None):
    target_bytes, document = _prepare_evaluation(root, audit_dir, contacts)
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    target_path = output_dir / TARGET_FILENAME
    atomic_write(target_path, target_bytes)
    if sha256_file(target_path) != document["target_sha256"]:
        raise Stage1Error("Written evaluation target digest mismatch")
    write_json(output_dir / EVALUATION_FILENAME, document)
    return {
        "status": document["status"],
        "target_sha256": document["target_sha256"],
        "files": [EVALUATION_FILENAME, TARGET_FILENAME],
    }


def _named(node, names):
    if isinstance(node, dict):
        for name in names:
            if name in node:
                return node[name]
        for value in node.values():
            found = _named(value, names)
            if found is not MISSING:
                return found
    elif isinstance(node, list):
        for value in node:
            found = _named(value, names)
            if found is not MISSING:
                return found
    return MISSING


def _provenance_node(document):
    result = {}
    for key in ("provenance", "input_provenance", "inputs", "digests"):
        if isinstance(document.get(key), dict):
            result[key] = document[key]
    if not result:
        raise Stage1Error("Site decision lacks a provenance object")
    return result


def _required_named(document, names, description, provenance_only=False):
    node = _provenance_node(document) if provenance_only else document
    value = _named(node, names)
    if value is MISSING:
        raise Stage1Error(f"Missing {description} provenance")
    return value


def _digest(value, description):
    if isinstance(value, dict):
        value = value.get("sha256", value.get("digest", MISSING))
    if not isinstance(value, str) or len(value) != 64 or any(character not in "0123456789abcdef" for character in value):
        raise Stage1Error(f"Invalid {description} SHA-256 provenance")
    return value


def _declared_path(value):
    if isinstance(value, dict):
        path = value.get("path")
        return str(path) if path else None
    return None


def _resolve_declared_artifact(root, value, filename, expected_digest):
    declared_path = _declared_path(value)
    if declared_path:
        path = Path(declared_path)
        if not path.is_absolute():
            path = Path(root) / path
        if not path.is_file():
            raise Stage1Error(f"Declared artifact does not exist: {path}")
        if path.name != filename:
            raise Stage1Error(f"Expected {filename} provenance, got {path}")
        if sha256_file(path) != expected_digest:
            raise Stage1Error(f"Declared digest does not match {path}")
        return path
    artifact_root = Path(root) / "artifacts" / "stage1"
    candidates = sorted(artifact_root.rglob(filename)) if artifact_root.is_dir() else []
    matches = [path for path in candidates if sha256_file(path) == expected_digest]
    if len(matches) != 1:
        raise Stage1Error(f"Digest does not uniquely identify one real {filename}: {expected_digest}")
    return matches[0]


def _source_digest(document, provenance_only=False):
    value = _required_named(
        document,
        ("source_digests", "source_references", "snapshot_digests", "source_sha256", "source_digest"),
        "5LJY source",
        provenance_only=provenance_only,
    )
    if isinstance(value, dict) and PDB_ID in value:
        value = value[PDB_ID]
    return _digest(value, "5LJY source")


def _normalize_site(value):
    if isinstance(value, dict):
        value = value.get("site_id", value.get("id", value.get("site")))
    aliases = {"3D8": "3D8", "A5/3G1": "A5_3G1", "A5_3G1": "A5_3G1"}
    return aliases.get(value)


def _site_outcomes(decision):
    raw = decision.get("sites", decision.get("site_outcomes", MISSING))
    if raw is MISSING:
        raise Stage1Error("Site decision lacks per-site outcomes")
    result = {}
    if isinstance(raw, list):
        raw = {row.get("site_id", row.get("site")): row for row in raw}
    if not isinstance(raw, dict):
        raise Stage1Error("Site outcomes must be an object or list")
    for key, value in raw.items():
        site = _normalize_site(key)
        if site is None:
            raise Stage1Error(f"Unknown site in decision: {key}")
        outcome = value.get("outcome", value.get("status")) if isinstance(value, dict) else value
        if outcome not in {"suitable", "unsuitable", "unresolved"}:
            raise Stage1Error(f"Invalid outcome for {key}: {outcome}")
        result[site] = outcome
    if set(result) != {"3D8", "A5_3G1"}:
        raise Stage1Error("Decision must record both 3D8 and A5/3G1 outcomes")
    return result


def _decision_block(decision):
    block = decision.get("decision", decision)
    if not isinstance(block, dict):
        raise Stage1Error("Decision record must be an object")
    return block


def _extract_hotspots(decision, block):
    raw = block.get("hotspots", decision.get("hotspots", MISSING))
    result = []
    if raw is MISSING:
        sites = decision.get("sites", decision.get("site_outcomes", {}))
        if isinstance(sites, dict):
            for site, record in sites.items():
                if isinstance(record, dict) and "hotspots" in record:
                    result.extend(record["hotspots"])
    elif isinstance(raw, dict):
        for records in raw.values():
            if not isinstance(records, list):
                raise Stage1Error("Per-site hotspots must be lists")
            result.extend(records)
    elif isinstance(raw, list):
        result.extend(raw)
    else:
        raise Stage1Error("Hotspots must be a list or per-site object")
    if any(not isinstance(row, dict) for row in result):
        raise Stage1Error("Every hotspot must be an object")
    return result


def _validate_decision_matrix(policy, outcomes, block):
    matrix = policy["primary_secondary_and_run_decision"]["decision_matrix"]
    matches = [row for row in matrix if row["3D8"] == outcomes["3D8"] and row["A5_3G1"] == outcomes["A5_3G1"]]
    if len(matches) != 1:
        raise Stage1Error("No frozen decision-matrix branch matches the site outcomes")
    expected = matches[0]
    if "primary" not in block or "secondary" not in block or "run_scope" not in block:
        raise Stage1Error("Decision must explicitly record primary, secondary and run_scope")
    primary = _normalize_site(block["primary"]) if block["primary"] is not None else None
    secondary = _normalize_site(block["secondary"]) if block["secondary"] is not None else None
    if primary != expected["primary"] or secondary != expected["secondary"] or block["run_scope"] != expected["run_scope"]:
        raise Stage1Error("Primary/secondary/run_scope decision contradicts the frozen policy matrix")
    canary_only = block.get("canary_only", False)
    if canary_only is not (expected["run_scope"] == "canary_only"):
        raise Stage1Error("canary_only does not match the frozen decision-matrix branch")
    return expected, primary, secondary, canary_only


def _alias(record, names, description):
    for name in names:
        if name in record and record[name] is not None:
            return record[name]
    raise Stage1Error(f"Hotspot lacks {description}")


def _hotspot_coordinate_evidence(hotspot):
    evidence = hotspot.get("coordinate_evidence", {})
    status = hotspot.get("coordinate_status", evidence.get("status", evidence.get("coordinate_status")) if isinstance(evidence, dict) else None)
    if isinstance(status, dict):
        evidence = {**status, **(evidence if isinstance(evidence, dict) else {})}
        status = evidence.get("status", evidence.get("coordinate_status"))
    backbone = hotspot.get("backbone_ordered", evidence.get("backbone_ordered") if isinstance(evidence, dict) else None)
    fully = hotspot.get("fully_modeled", evidence.get("fully_modeled") if isinstance(evidence, dict) else None)
    if status != "observed" or backbone is not True or fully is not True:
        raise Stage1Error("Hotspot lacks observed, backbone-ordered and fully modeled coordinate evidence")


def _validate_eligibility_evidence(hotspot):
    exposure = _alias(hotspot, ("exposure_evidence", "exposure", "contextual_accessibility_ratio"), "exposure evidence")
    occlusion = _alias(
        hotspot,
        ("occlusion_evidence", "glycan_occlusion", "glycan_non_occlusion"),
        "glycan occlusion evidence",
    )
    if isinstance(exposure, dict) and (exposure.get("pass") is False or exposure.get("eligible") is False):
        raise Stage1Error("Hotspot review does not establish exposure eligibility")
    if isinstance(occlusion, dict) and (
        occlusion.get("occluded") is True or occlusion.get("non_occluded") is False or occlusion.get("pass") is False
    ):
        raise Stage1Error("Hotspot review does not establish glycan non-occlusion")


def _mapping_index(rows, selected):
    result = {}
    for row in rows:
        if row.get("pdb_id") != PDB_ID or row.get("entity_id") != selected["entity_id"]:
            continue
        key = (int(row["gc_position"]), int(row["uniprot_position"]))
        if key in result:
            raise Stage1Error(f"Duplicate residue mapping for hotspot lookup: {key}")
        result[key] = row
    return result


def _hotspot_identity(hotspot):
    return {
        "pdb_id": _alias(hotspot, ("pdb_id",), "PDB ID"),
        "model_id": str(_alias(hotspot, ("model_id",), "model ID")),
        "entity_id": str(_alias(hotspot, ("entity_id",), "entity ID")),
        "label_asym_id": str(_alias(hotspot, ("label_asym_id", "archive_chain_id"), "archive chain ID")),
        "label_seq_id": str(_alias(hotspot, ("label_seq_id", "archive_seq_id"), "archive sequence ID")),
        "auth_asym_id": str(_alias(hotspot, ("auth_asym_id", "author_chain_id"), "author chain ID")),
        "auth_seq_id": str(_alias(hotspot, ("auth_seq_id", "author_seq_id"), "author sequence ID")),
        "insertion_code": str(_alias(hotspot, ("insertion_code",), "insertion code")),
        "residue_name": str(_alias(hotspot, ("residue_name", "auth_comp_id"), "residue name")).upper(),
        "gc_position": int(_alias(hotspot, ("gc_position",), "Gc position")),
        "uniprot_position": int(_alias(hotspot, ("uniprot_position",), "UniProt position")),
        "expected_residue": str(_alias(hotspot, ("expected_residue",), "expected residue")).upper(),
        "deposited_residue": str(_alias(hotspot, ("deposited_residue",), "deposited residue")).upper(),
        "site_id": _normalize_site(_alias(hotspot, ("site_id", "site"), "site ID")),
        "evidence_claim_ids": _alias(hotspot, ("evidence_claim_ids",), "evidence claim IDs"),
    }


def _validate_hotspots(hotspots, outcomes, residue_index, residue_rows, selected):
    validated = []
    per_site = defaultdict(list)
    seen = set()
    mappings = _mapping_index(residue_rows, selected)
    for original in hotspots:
        identity = _hotspot_identity(original)
        if identity["site_id"] is None:
            raise Stage1Error("Hotspot has an unknown site ID")
        if not isinstance(identity["evidence_claim_ids"], list) or not identity["evidence_claim_ids"]:
            raise Stage1Error("Hotspot evidence_claim_ids must be a non-empty list")
        _hotspot_coordinate_evidence(original)
        _validate_eligibility_evidence(original)
        if identity["pdb_id"] != PDB_ID or identity["entity_id"] != selected["entity_id"]:
            raise Stage1Error("Hotspot PDB/entity identity is outside the cleaned target")
        if identity["label_asym_id"] != selected["label_asym_id"] or identity["auth_asym_id"] != selected["auth_asym_id"]:
            raise Stage1Error("Hotspot chain identity is outside the cleaned target")
        residue_key = (
            identity["model_id"],
            identity["entity_id"],
            identity["label_asym_id"],
            identity["label_seq_id"],
            identity["auth_asym_id"],
            identity["auth_seq_id"],
            identity["insertion_code"],
            identity["residue_name"],
        )
        matches = residue_index.get(residue_key, [])
        if not matches:
            raise Stage1Error(f"Decision-required hotspot is absent from the cleaned target: {identity}")
        atom_ids = {row["auth_atom_id"] for row in matches if row["element"] not in {"H", "D"}}
        required_backbone = {"N", "CA", "C", "O"} | (set() if identity["residue_name"] == "GLY" else {"CB"})
        if not required_backbone <= atom_ids or not all(all(math.isfinite(value) for value in row["coord"]) for row in matches):
            raise Stage1Error(f"Hotspot lacks observed ordered coordinates in the cleaned target: {identity}")
        mapping_key = (identity["gc_position"], identity["uniprot_position"])
        mapping = mappings.get(mapping_key)
        if mapping is None:
            raise Stage1Error(f"Hotspot has no unique verified residue mapping: {mapping_key}")
        mapping_fields = {
            "entity_id": identity["entity_id"],
            "label_asym_id": identity["label_asym_id"],
            "label_seq_id": identity["label_seq_id"],
            "auth_asym_id": identity["auth_asym_id"],
            "auth_seq_id": identity["auth_seq_id"],
            "insertion_code": identity["insertion_code"],
            "expected_residue": identity["expected_residue"],
            "deposited_residue": identity["deposited_residue"],
        }
        if any(mapping.get(field) != value for field, value in mapping_fields.items()):
            raise Stage1Error(f"Hotspot identifiers do not match the verified residue map: {identity}")
        if mapping.get("coordinate_status") != "observed" or mapping.get("discrepancy"):
            raise Stage1Error("Hotspot is not an observed reference-equivalent residue")
        if one_letter(identity["residue_name"]) != identity["deposited_residue"]:
            raise Stage1Error("Hotspot deposited residue does not match the exported residue name")
        unique_key = tuple(identity[field] for field in ("site_id", "model_id", "auth_asym_id", "auth_seq_id", "insertion_code"))
        if unique_key in seen:
            raise Stage1Error(f"Ambiguous duplicate hotspot: {unique_key}")
        seen.add(unique_key)
        coordinate_payload = [
            [row["auth_atom_id"], row["altloc_id"], list(row["coord"])]
            for row in sorted(matches, key=lambda row: (row["auth_atom_id"], row["altloc_id"]))
        ]
        record = dict(original)
        aliases = {
            "archive_chain_id": identity["label_asym_id"],
            "archive_seq_id": identity["label_seq_id"],
            "author_chain_id": identity["auth_asym_id"],
            "author_seq_id": identity["auth_seq_id"],
            "auth_asym_id": identity["auth_asym_id"],
            "auth_seq_id": identity["auth_seq_id"],
            "label_asym_id": identity["label_asym_id"],
            "label_seq_id": identity["label_seq_id"],
            "site_id": identity["site_id"],
        }
        for key, value in aliases.items():
            record.setdefault(key, value)
        record["cleaned_target_lookup"] = {
            "status": "pass",
            "full_identifier_match": True,
            "observed_coordinate_count": len(matches),
            "observed_atom_ids": sorted(atom_ids),
            "backbone_atoms_verified": sorted(required_backbone),
            "coordinate_sha256": sha256_bytes(json.dumps(coordinate_payload, separators=(",", ":")).encode("utf-8")),
        }
        validated.append(record)
        per_site[identity["site_id"]].append(record)
    for site, outcome in outcomes.items():
        count = len(per_site[site])
        if outcome == "suitable" and not 3 <= count <= 6:
            raise Stage1Error(f"Suitable site {site} requires a reviewed 3-6 hotspot set; found {count}")
        if count and not 3 <= count <= 6:
            raise Stage1Error(f"Reviewed hotspot set for {site} must contain 3-6 residues; found {count}")
    return validated


def _metrics_context(root, decision, evaluation, context, policy_path=None):
    policy_value = _required_named(
        decision,
        ("policy", "policy_file", "site_decision_policy", "policy_file_sha256", "policy_sha256", "policy_digest"),
        "policy",
        provenance_only=True,
    )
    declared_policy = _digest(policy_value, "policy")
    policy_path, policy = _policy_context(root, policy_path)
    evaluation_provenance = evaluation["input_provenance"]
    evaluation_policy = evaluation_provenance["policy_sha256"]
    if declared_policy != sha256_file(policy_path):
        raise Stage1Error("Decision/final policy digest mismatch")
    if evaluation_policy != declared_policy:
        supersedes = policy.get("supersedes")
        if not isinstance(supersedes, dict) or any(
            (
                supersedes.get("policy_id") != evaluation_provenance["policy_id"],
                supersedes.get("sha256") != evaluation_policy,
                supersedes.get("path") != evaluation_provenance["policy_path"],
            )
        ):
            raise Stage1Error("Successor policy does not supersede the exact evaluation policy")
        previous_path = root / evaluation_provenance["policy_path"]
        if not previous_path.is_file() or sha256_file(previous_path) != evaluation_policy:
            raise Stage1Error("Superseded evaluation policy bytes are missing or changed")
    declared_policy_id = _required_named(decision, ("policy_id",), "policy ID", provenance_only=True)
    if declared_policy_id != policy["policy_id"]:
        raise Stage1Error("Decision policy_id mismatch")
    metrics_value = _required_named(
        decision,
        ("patch_metrics", "metrics", "patch_metrics_sha256", "metrics_sha256", "patch_metrics_digest", "metrics_digest"),
        "patch metrics",
        provenance_only=True,
    )
    metrics_digest = _digest(metrics_value, "patch metrics")
    metrics_path = _resolve_declared_artifact(root, metrics_value, "patch_metrics.json", metrics_digest)
    metrics = read_json(metrics_path)
    if metrics.get("schema_version") != 1 or metrics.get("status") != "recorded" or metrics.get("deterministic") is not True:
        raise Stage1Error("Decision metrics are not a completed deterministic record")
    if metrics.get("audit_run_id") != context["target_audit"]["run_id"]:
        raise Stage1Error("Decision metrics audit run mismatch")
    if metrics.get("input_provenance", {}).get("target_audit_sha256") != sha256_file(context["audit_path"]):
        raise Stage1Error("Decision metrics target-audit digest mismatch")
    if _source_digest(metrics) != context["source"].sha256 or _source_digest(decision, provenance_only=True) != context["source"].sha256:
        raise Stage1Error("Decision/metrics source digest mismatch")
    cleaned_names = (
        "cleaned_target",
        "evaluation_target",
        "cleaned_target_sha256",
        "evaluation_target_sha256",
        "cleaned_target_digest",
        "evaluation_target_digest",
    )
    metrics_target = _digest(_required_named(metrics, cleaned_names, "cleaned target"), "metrics cleaned target")
    decision_target = _digest(
        _required_named(decision, cleaned_names, "cleaned target", provenance_only=True),
        "decision cleaned target",
    )
    if metrics_target != evaluation["target_sha256"] or decision_target != evaluation["target_sha256"]:
        raise Stage1Error("Cleaned-target digest differs between evaluation, metrics and decision")
    contacts_value = _named(_provenance_node(decision), ("a5_contacts", "a5_contacts_sha256", "a5_contacts_digest"))
    if contacts_value is not MISSING and _digest(contacts_value, "A5 contacts") != evaluation["a5_contacts"]["sha256"]:
        raise Stage1Error("Decision A5-contacts digest mismatch")
    return policy_path, policy, metrics_path, metrics_digest


def _decision_review_metadata(decision):
    timestamp = decision.get("reviewed_at", decision.get("review_timestamp", decision.get("reviewed_utc")))
    reviewer = decision.get("reviewer", decision.get("reviewer_provenance"))
    if not isinstance(timestamp, str) or not timestamp.endswith("Z") or not isinstance(reviewer, dict) or not reviewer:
        raise Stage1Error("Decision lacks UTC review timestamp or reviewer provenance")
    return timestamp, reviewer


def run_final(root, audit_dir, evaluation_target, site_decision, output_dir, policy_path=None):
    root = Path(root)
    context = _audit_context(root, audit_dir)
    evaluation_target = Path(evaluation_target)
    site_decision = Path(site_decision)
    if not site_decision.is_file():
        raise Stage1Error(f"Site decision does not exist: {site_decision}")
    decision_relative_path = _relative_path(root, site_decision)
    evaluation_path = evaluation_target.parent / EVALUATION_FILENAME
    if evaluation_target.name != TARGET_FILENAME or not evaluation_target.is_file() or not evaluation_path.is_file():
        raise Stage1Error("Evaluation target and its sibling evaluation_target.json are required")
    target_bytes = evaluation_target.read_bytes()
    target_digest = sha256_bytes(target_bytes)
    evaluation = read_json(evaluation_path)
    if evaluation.get("mode") != "evaluation" or evaluation.get("target_sha256") != target_digest:
        raise Stage1Error("Evaluation target digest does not match evaluation_target.json")
    if evaluation.get("source_sha256") != context["source"].sha256:
        raise Stage1Error("Evaluation source digest differs from the verified current snapshot")
    if evaluation["input_provenance"]["target_audit_sha256"] != sha256_file(context["audit_path"]):
        raise Stage1Error("Evaluation target-audit digest mismatch")
    if evaluation["input_provenance"]["residue_map_sha256"] != sha256_file(context["residue_map_path"]):
        raise Stage1Error("Evaluation residue-map digest mismatch")
    contacts_path = root / evaluation["a5_contacts"]["path"]
    if sha256_file(contacts_path) != evaluation["a5_contacts"]["sha256"]:
        raise Stage1Error("Evaluation A5-contacts artifact digest mismatch")
    _load_and_validate_contacts(contacts_path, context)
    selected = evaluation["selected_chain"]
    source_atoms = _source_atoms(context["source"].path)
    retained = [
        atom
        for atom in source_atoms
        if atom.entity_id == selected["entity_id"]
        and atom.label_asym_id == selected["label_asym_id"]
        and atom.label_seq_id
        and atom.element not in {"H", "D"}
    ]
    proof, observed, residue_index = _parse_exported(target_bytes.decode("ascii"), retained)
    if any(row["entity_id"] != selected["entity_id"] or row["label_asym_id"] != selected["label_asym_id"] for row in observed):
        raise Stage1Error("A5 or a non-target chain remains in the final target")
    decision = read_json(site_decision)
    if decision.get("schema_version") != 1:
        raise Stage1Error("Site decision must use schema_version 1")
    reviewed_at, reviewer = _decision_review_metadata(decision)
    policy_path, policy, metrics_path, metrics_digest = _metrics_context(root, decision, evaluation, context, policy_path)
    outcomes = _site_outcomes(decision)
    block = _decision_block(decision)
    matrix, primary, secondary, canary_only = _validate_decision_matrix(policy, outcomes, block)
    hotspots = _extract_hotspots(decision, block)
    residue_rows = load_residue_map(context["residue_map_path"])
    validated_hotspots = _validate_hotspots(hotspots, outcomes, residue_index, residue_rows, selected)
    no_generation = matrix["run_scope"] == "no_generation"
    canary_authorized = bool(block.get("canary_authorized", False))
    if canary_authorized and (not canary_only or not 3 <= len(validated_hotspots) <= 6):
        raise Stage1Error("Canary authorization requires the canary_only branch and a verified 3-6 hotspot set")
    generation_ready = canary_authorized and 3 <= len(validated_hotspots) <= 6
    evidence_status = block.get("evidence_status", decision.get("evidence_status", "reviewed_structural"))
    caveat_ledger = block.get("caveat_ledger", decision.get("caveat_ledger", []))
    if not isinstance(caveat_ledger, list) or not all(isinstance(item, str) and item for item in caveat_ledger):
        raise Stage1Error("Decision caveat_ledger must be a list of nonempty strings")
    if generation_ready and evidence_status == "computed_provisional" and not caveat_ledger:
        raise Stage1Error("A provisional canary requires an explicit caveat ledger")
    provisional = generation_ready and evidence_status == "computed_provisional"
    hotspot_status = (
        "provisional_verified" if provisional else "verified" if validated_hotspots else "blocked_no_eligible_hotspots"
    )
    if matrix["run_scope"] == "no_generation":
        generation_status = "no_generation"
    elif provisional:
        generation_status = "provisional_canary_ready"
    elif generation_ready:
        generation_status = "canary_ready"
    elif canary_only:
        generation_status = "canary_only_unresolved"
    elif matrix["run_scope"] == "blocked_pending_separate_review":
        generation_status = "blocked_pending_separate_review"
    else:
        generation_status = "reviewed_structural_candidate_large_generation_blocked"
    document = {
        "schema_version": 1,
        "mode": "final",
        "status": "target_verified",
        "deterministic": True,
        "evidence_status": evidence_status,
        "caveat_ledger": caveat_ledger,
        "pdb_id": PDB_ID,
        "target_file": TARGET_FILENAME,
        "source_sha256": context["source"].sha256,
        "target_sha256": target_digest,
        "policy_sha256": sha256_file(policy_path),
        "metrics_sha256": metrics_digest,
        "decision_sha256": sha256_file(site_decision),
        "source_snapshot": evaluation["source_snapshot"],
        "selected_entity": evaluation["selected_entity"],
        "selected_chain": selected,
        "audit_run_id": context["target_audit"]["run_id"],
        "decision": {
            "site_outcomes": outcomes,
            "primary": primary,
            "secondary": secondary,
            "run_scope": matrix["run_scope"],
            "required_action": matrix["required_action"],
            "canary_only": canary_only,
            "canary_authorized": canary_authorized,
            "no_generation": no_generation,
            "generation_status": generation_status,
            "large_generation_blocked": True,
            "generation_authorized": generation_ready,
            "live_provider_authorized": False,
            "reviewed_at": reviewed_at,
            "reviewer": reviewer,
        },
        "primary": primary,
        "secondary": secondary,
        "canary_only": canary_only,
        "canary_authorized": canary_authorized,
        "no_generation": no_generation,
        "generation_ready": generation_ready,
        "live_provider_authorized": False,
        "hotspots": validated_hotspots,
        "hotspot_validation": {
            "status": hotspot_status,
            "selected_hotspot_count": len(validated_hotspots),
            "counts_by_site": {
                site: sum(_normalize_site(row["site_id"]) == site for row in validated_hotspots)
                for site in ("3D8", "A5_3G1")
            },
            "all_decision_required_hotspots_present_with_observed_coordinates": True if validated_hotspots else None,
            "no_hotspots_fabricated_by_target_builder": True,
        },
        "exclusion_constraints": {
            "single_verified_Gc_entity_and_chain_only": True,
            "A5_and_other_antibodies_removed": True,
            "waters_ions_glycans_small_ligands_and_non_target_records_removed": True,
            "hydrogens_deuterium_not_added_and_excluded": True,
            "missing_atoms_or_residues_not_rebuilt_or_imputed": True,
            "biological_assembly_expansion_not_performed": True,
            "primary_and_secondary_hotspots_not_combined": True,
            "provider_submission_or_large_generation_not_authorized": True,
        },
        "cleaning_operations": evaluation["cleaning_operations"],
        "glycan_treatment": evaluation["glycan_treatment"],
        "removed_record_inventory": evaluation["removed_record_inventory"],
        "uncertainties": _uncertainties(policy),
        "policy_provenance": {
            "policy_id": policy["policy_id"],
            "path": _relative_path(root, policy_path),
            "sha256": sha256_file(policy_path),
            "status": policy["status"],
            "supersedes": policy.get("supersedes"),
        },
        "metrics_provenance": {
            "path": _relative_path(root, metrics_path),
            "sha256": metrics_digest,
            "cleaned_target_sha256": target_digest,
        },
        "decision_provenance": {
            "path": decision_relative_path,
            "sha256": sha256_file(site_decision),
            "reviewed_at": reviewed_at,
            "reviewer": reviewer,
        },
        "input_provenance": {
            **evaluation["input_provenance"],
            "a5_contacts_path": evaluation["a5_contacts"]["path"],
            "a5_contacts_sha256": evaluation["a5_contacts"]["sha256"],
            "evaluation_metadata_sha256": sha256_file(evaluation_path),
            "evaluation_target_sha256": target_digest,
        },
        "round_trip_validation": proof,
    }
    output_dir = Path(output_dir)
    output_dir.mkdir(parents=True, exist_ok=True)
    final_target = output_dir / TARGET_FILENAME
    atomic_write(final_target, target_bytes)
    if final_target.read_bytes() != target_bytes or sha256_file(final_target) != target_digest:
        raise Stage1Error("Final target is not byte-identical to the evaluation target")
    write_json(output_dir / CONFIG_FILENAME, document)
    return {
        "status": document["status"],
        "generation_status": generation_status,
        "target_sha256": target_digest,
        "hotspot_count": len(validated_hotspots),
        "files": [CONFIG_FILENAME, TARGET_FILENAME],
    }


def parser():
    result = argparse.ArgumentParser(prog="stage1.target", description="Deterministic Stage 1 cleaned-target builder")
    commands = result.add_subparsers(dest="command", required=True)
    evaluation = commands.add_parser("evaluation", help="Build the pre-review digest-recorded cleaned target")
    evaluation.add_argument("--root", required=True)
    evaluation.add_argument("--audit-dir", required=True)
    evaluation.add_argument("--output-dir", required=True)
    evaluation.add_argument("--contacts", help="Explicit completed a5_contacts.json for reproducible historical runs")
    final = commands.add_parser("final", help="Reuse an evaluation target with an independent site decision")
    final.add_argument("--root", required=True)
    final.add_argument("--audit-dir", required=True)
    final.add_argument("--evaluation-target", required=True)
    final.add_argument("--site-decision", required=True)
    final.add_argument("--output-dir", required=True)
    final.add_argument("--policy", help="Final policy, defaulting to config/site_decision_policy.json")
    return result


def main(argv=None):
    args = parser().parse_args(argv)
    try:
        if args.command == "evaluation":
            result = run_evaluation(args.root, args.audit_dir, args.output_dir, args.contacts)
        elif args.command == "final":
            result = run_final(args.root, args.audit_dir, args.evaluation_target, args.site_decision, args.output_dir, args.policy)
        else:
            raise Stage1Error(f"Unknown command: {args.command}")
    except Stage1Error as error:
        print(f"stage1.target: {error}", file=sys.stderr)
        return 1
    print(json.dumps(result, indent=2, sort_keys=True))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
