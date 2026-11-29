import copy
import json
import math
import re
import warnings
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations
from pathlib import Path

from Bio.Data import PDBData
from Bio.PDB.Atom import DisorderedAtom
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.MMCIFParser import MMCIFParser
from Bio.PDB.PDBParser import PDBParser
from Bio.PDB.Polypeptide import is_aa
from Bio.PDB.SASA import ATOMIC_RADII

from stage1.mmcif_audit import cif_rows, clean
from stage1.structure.coordinates import (
    BACKBONE_ATOMS,
    AtomRecord,
    ResidueRecord,
    StructureModel,
    atom_record,
    contact_residue_fields,
    minimum_atom_pair,
    numeric_text,
    residue_key,
    residue_sasa,
    rounded,
)
from stage1.util import Stage1Error, read_json, sha256_file


STANDARD_COMPONENT_IDS = {
    "ALA", "ARG", "ASN", "ASP", "CYS", "GLN", "GLU", "GLY", "HIS", "ILE",
    "LEU", "LYS", "MET", "PHE", "PRO", "SER", "THR", "TRP", "TYR", "VAL",
}

SIDECHAIN_HEAVY_ATOMS = {
    "A": ("CB",),
    "R": ("CB", "CG", "CD", "NE", "CZ", "NH1", "NH2"),
    "N": ("CB", "CG", "OD1", "ND2"),
    "D": ("CB", "CG", "OD1", "OD2"),
    "C": ("CB", "SG",),
    "Q": ("CB", "CG", "CD", "OE1", "NE2"),
    "E": ("CB", "CG", "CD", "OE1", "OE2"),
    "G": (),
    "H": ("CB", "CG", "ND1", "CD2", "CE1", "NE2"),
    "I": ("CB", "CG1", "CG2", "CD1"),
    "L": ("CB", "CG", "CD1", "CD2"),
    "K": ("CB", "CG", "CD", "CE", "NZ"),
    "M": ("CB", "CG", "SD", "CE"),
    "F": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ"),
    "P": ("CB", "CG", "CD"),
    "S": ("CB", "OG"),
    "T": ("CB", "OG1", "CG2"),
    "W": ("CB", "CG", "CD1", "CD2", "NE1", "CE2", "CE3", "CZ2", "CZ3", "CH2"),
    "Y": ("CB", "CG", "CD1", "CD2", "CE1", "CE2", "CZ", "OH"),
    "V": ("CB", "CG1", "CG2"),
}


@dataclass(frozen=True)
class ResidueVariant:
    residue: ResidueRecord
    altloc_id: str
    available_altloc_ids: tuple
    mixed_blank_altloc: bool

    @property
    def key(self):
        return self.residue.key + (self.altloc_id,)


@dataclass(frozen=True)
class VariantStructure:
    base: StructureModel
    variants: tuple
    representatives: dict
    covalent_pairs: frozenset

    def for_mapping(self, row):
        if not row.get("label_seq_id"):
            return []
        return [
            variant
            for variant in self.variants
            if variant.residue.entity_id == row["entity_id"]
            and variant.residue.label_asym_id == row["label_asym_id"]
            and variant.residue.label_seq_id == row["label_seq_id"]
        ]


@dataclass(frozen=True)
class EvaluationTarget:
    path: Path
    sha256: str
    descriptor_path: Path
    parser: str
    parser_warnings: tuple
    variants: tuple
    representatives: dict
    chain_ids: tuple

    def provenance(self):
        return {
            "status": "available",
            "path": str(self.path),
            "sha256": self.sha256,
            "descriptor_path": str(self.descriptor_path),
            "digest_verified": True,
            "parser": self.parser,
            "parser_warnings": list(self.parser_warnings),
            "protein_chain_ids": list(self.chain_ids),
            "sasa_context": "all protein heavy atoms from the single retained target chain; non-protein residues excluded",
        }


def atom_choice(atoms):
    return sorted(
        atoms,
        key=lambda atom: (
            atom.occupancy is None,
            -(atom.occupancy or 0.0),
            bool(atom.altloc_id),
            atom.altloc_id,
        ),
    )[0]


def build_variants(grouped):
    variants = []
    representatives = {}
    for key in sorted(grouped, key=lambda value: (value[0], value[2], numeric_text(value[4]), numeric_text(value[5]), value[6], value[7])):
        atom_groups = grouped[key]
        all_altlocs = sorted({atom.altloc_id for rows in atom_groups.values() for atom in rows})
        nonblank = [altloc for altloc in all_altlocs if altloc]
        mixed_blank = any(
            any(atom.altloc_id == "" for atom in rows) and any(atom.altloc_id for atom in rows)
            for rows in atom_groups.values()
        )
        variant_ids = nonblank or [""]
        if mixed_blank and "" not in variant_ids:
            variant_ids.insert(0, "")
        representative_atoms = tuple(atom_choice(atom_groups[atom_id]) for atom_id in sorted(atom_groups))
        representatives[key] = ResidueRecord(*key, representative_atoms)
        for altloc_id in variant_ids:
            atoms = []
            for atom_id in sorted(atom_groups):
                rows = atom_groups[atom_id]
                selected = []
                if altloc_id:
                    selected = [atom for atom in rows if atom.altloc_id == altloc_id]
                    if not selected and rows and all(atom.altloc_id == "" for atom in rows):
                        selected = rows
                else:
                    selected = [atom for atom in rows if atom.altloc_id == ""]
                if selected:
                    atoms.append(atom_choice(selected))
            if atoms:
                variants.append(
                    ResidueVariant(
                        ResidueRecord(*key, tuple(atoms)),
                        altloc_id,
                        tuple(all_altlocs),
                        mixed_blank,
                    )
                )
    variants.sort(key=lambda variant: (numeric_text(variant.residue.model_id), variant.residue.label_asym_id, numeric_text(variant.residue.label_seq_id), variant.altloc_id))
    return tuple(variants), representatives


def source_covalent_pairs(data):
    pairs = set()
    for row in cif_rows(data, "_struct_conn"):
        if clean(row.get("conn_type_id")).casefold() not in {"disulf", "covale"}:
            continue
        first = (clean(row.get("ptnr1_label_asym_id")), clean(row.get("ptnr1_label_seq_id")))
        second = (clean(row.get("ptnr2_label_asym_id")), clean(row.get("ptnr2_label_seq_id")))
        if all(first) and all(second):
            pairs.add(tuple(sorted((first, second))))
    return frozenset(pairs)


def load_source_variants(path, base):
    data = MMCIF2Dict(str(path))
    grouped = defaultdict(lambda: defaultdict(list))
    for row in cif_rows(data, "_atom_site"):
        if clean(row.get("type_symbol")).upper() in {"H", "D"}:
            continue
        model_id = clean(row.get("pdbx_PDB_model_num")) or "1"
        key = residue_key(row, model_id)
        atom_id = (clean(row.get("label_atom_id")), clean(row.get("auth_atom_id")))
        grouped[key][atom_id].append(atom_record(row))
    variants, representatives = build_variants(grouped)
    return VariantStructure(base, variants, representatives, source_covalent_pairs(data))


def descriptor_target(descriptor_path, root):
    descriptor = read_json(descriptor_path)
    nested = descriptor.get("cleaned_target", descriptor.get("evaluation_target", descriptor))
    path_value = next((nested.get(key) for key in ("path", "target_path", "file", "target_file") if nested.get(key)), None)
    digest = next((nested.get(key) for key in ("sha256", "target_sha256", "cleaned_target_sha256", "cleaned_target_digest") if nested.get(key)), None)
    if path_value is None or not digest:
        raise Stage1Error(f"Evaluation-target descriptor must contain a path and SHA-256: {descriptor_path}")
    path = Path(path_value)
    if not path.is_absolute():
        beside_descriptor = descriptor_path.parent / path
        path = beside_descriptor if beside_descriptor.exists() else root / path
    return path, str(descriptor_path), digest


def evaluation_target_identity(path, root):
    path = Path(path)
    if path.suffix.casefold() == ".json":
        return descriptor_target(path, root)
    candidates = (Path(str(path) + ".json"), path.with_suffix(".json"), path.parent / "evaluation_target.json")
    for candidate in candidates:
        if not candidate.is_file():
            continue
        descriptor = read_json(candidate)
        nested = descriptor.get("cleaned_target", descriptor.get("evaluation_target", descriptor))
        digest = next((nested.get(key) for key in ("sha256", "target_sha256", "cleaned_target_sha256", "cleaned_target_digest") if nested.get(key)), None)
        if digest:
            return path, str(candidate), digest
    raise Stage1Error(f"Evaluation target has no digest-recording JSON sidecar: {path}")


def bio_atom_records(atom):
    atoms = atom.disordered_get_list() if isinstance(atom, DisorderedAtom) or atom.is_disordered() else [atom]
    records = []
    for child in atoms:
        element = (child.element or "").upper()
        if element in {"H", "D"}:
            continue
        coord = tuple(float(value) for value in child.coord)
        if not all(math.isfinite(value) for value in coord):
            raise Stage1Error(f"Evaluation target contains non-finite coordinates for {child.name}")
        records.append(
            AtomRecord(
                child.name,
                child.name,
                element,
                (child.altloc or "").strip(),
                float(child.occupancy) if child.occupancy is not None else None,
                coord,
            )
        )
    return records


def parse_evaluation_target(path, digest):
    suffix = path.suffix.casefold()
    if suffix in {".cif", ".mmcif"}:
        parser_name = "Bio.PDB.MMCIFParser"
        parser = MMCIFParser(QUIET=False)
    elif suffix in {".pdb", ".ent"}:
        parser_name = "Bio.PDB.PDBParser"
        parser = PDBParser(QUIET=False)
    else:
        raise Stage1Error(f"Evaluation-target format must be mmCIF or PDB: {path}")
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        parsed = parser.get_structure("evaluation_target", str(path))
    grouped = defaultdict(lambda: defaultdict(list))
    for model in parsed:
        model_id = str(getattr(model, "serial_num", model.id + 1))
        for chain in model:
            for residue in chain:
                if not is_aa(residue, standard=False):
                    continue
                hetflag, auth_seq, insertion = residue.id
                key = (
                    model_id,
                    chain.id,
                    chain.id,
                    chain.id,
                    str(auth_seq),
                    str(auth_seq),
                    insertion.strip(),
                    residue.resname,
                )
                for atom in residue.get_atoms():
                    records = bio_atom_records(atom)
                    if records:
                        grouped[key][(atom.name, atom.name)].extend(records)
    variants, representatives = build_variants(grouped)
    chain_ids = sorted({variant.residue.auth_asym_id for variant in variants})
    if len(chain_ids) != 1:
        raise Stage1Error(f"Evaluation target must contain exactly one protein chain, found {chain_ids}")
    return EvaluationTarget(
        path,
        digest,
        "",
        parser_name,
        tuple(str(item.message) for item in caught),
        variants,
        representatives,
        tuple(chain_ids),
    )


def load_evaluation_target(path, root):
    target_path, descriptor_path, expected_digest = evaluation_target_identity(path, root)
    if not target_path.is_file():
        raise Stage1Error(f"Evaluation target does not exist: {target_path}")
    observed_digest = sha256_file(target_path)
    if observed_digest != expected_digest:
        raise Stage1Error(f"Evaluation-target digest mismatch: expected {expected_digest}, observed {observed_digest}")
    target = parse_evaluation_target(target_path, observed_digest)
    return EvaluationTarget(**{**target.__dict__, "descriptor_path": Path(descriptor_path)})


def standard_one_letter(comp_id):
    if comp_id.upper() not in STANDARD_COMPONENT_IDS:
        return None
    return PDBData.protein_letters_3to1_extended.get(comp_id.upper())


def expected_atoms(comp_id):
    one_letter = standard_one_letter(comp_id)
    if one_letter not in SIDECHAIN_HEAVY_ATOMS:
        return None
    return set(BACKBONE_ATOMS) | set(SIDECHAIN_HEAVY_ATOMS[one_letter])


def atom_order_evidence(variant):
    residue = variant.residue
    observed = {atom.label_atom_id for atom in residue.atoms}
    backbone_required = set(BACKBONE_ATOMS)
    if residue.comp_id.upper() != "GLY":
        backbone_required.add("CB")
    expected = expected_atoms(residue.comp_id)
    return {
        "backbone_ordered": backbone_required <= observed,
        "backbone_required_atoms": sorted(backbone_required),
        "backbone_missing_atoms": sorted(backbone_required - observed),
        "fully_modeled": expected <= observed if expected is not None else None,
        "expected_heavy_atoms": sorted(expected) if expected is not None else None,
        "missing_heavy_atoms": sorted(expected - observed) if expected is not None else None,
        "unexpected_heavy_atoms": sorted(observed - expected) if expected is not None else sorted(observed),
        "atom_template": "standard polymeric amino-acid heavy atoms; OXT reported but not required" if expected is not None else "unknown",
        "template_status": "known" if expected is not None else "unresolved",
    }


def altloc_evidence(variant):
    return {
        "available_altloc_ids": list(variant.available_altloc_ids),
        "selected_altloc_id": variant.altloc_id,
        "mixed_blank_altloc": variant.mixed_blank_altloc,
        "atoms": [
            {
                "atom_id": atom.label_atom_id,
                "altloc_id": atom.altloc_id,
                "occupancy": atom.occupancy,
                "coordinates": [rounded(value) for value in atom.coord],
            }
            for atom in variant.residue.atoms
        ],
    }


def distance_record(first, second, minimum):
    return {
        "model_id": first.residue.model_id,
        "first_altloc_variant": first.altloc_id,
        "second_altloc_variant": second.altloc_id,
        "distance_angstrom": rounded(minimum["distance"]),
        "first_atom_id": minimum["first_atom"].label_atom_id,
        "first_atom_occupancy": minimum["first_atom"].occupancy,
        "second_atom_id": minimum["second_atom"].label_atom_id,
        "second_atom_occupancy": minimum["second_atom"].occupancy,
    }


def first_contact_radius(distance, cutoffs):
    return next((cutoff for cutoff in cutoffs if distance <= cutoff + 1e-12), None)


def consistency(values):
    if not values:
        return {"status": "no_data", "distinct_values": []}
    encoded = [json.dumps(value, sort_keys=True) for value in values]
    distinct = sorted(set(encoded))
    status = "consistent" if len(distinct) == 1 and distinct[0] != "null" else ("different" if len(distinct) > 1 else "unresolved")
    return {"status": status, "distinct_values": [json.loads(value) for value in distinct]}


def declared_number(text):
    match = re.search(r"(\d+(?:\.\d+)?)\s*A", text)
    if not match:
        raise Stage1Error(f"Cannot extract declared angstrom parameter from frozen policy: {text}")
    return float(match.group(1))


def unresolved_target(n_points):
    return {
        "status": "unresolved",
        "reason": "digest-recorded cleaned Gc evaluation target was not supplied",
        "target_sha256": None,
        "target_lookup": None,
        "model_altloc_variants": [],
        "car": {
            str(points): {"asa_context_A2": None, "asa_isolated_A2": None, "car": None, "status": "unresolved"}
            for points in n_points
        },
    }


class PolicyEvidenceBuilder:
    def __init__(self, variant_structures, mappings, policy, evaluation_target=None, root="."):
        self.variant_structures = variant_structures
        self.mappings = mappings
        self.policy = policy
        parameters = policy["software_and_measurement_parameters"]
        self.n_points = tuple(parameters["implementation"]["sasa_parameters"]["n_points_convergence_series"])
        self.probe_radius = parameters["implementation"]["sasa_parameters"]["probe_radius_angstrom"]
        geometry = policy["metrics_and_checks"]["local_geometry"]["measurements"]
        continuity_match = re.search(r"(\d+(?:\.\d+)?)-(\d+(?:\.\d+)?)\s*A", geometry["peptide_continuity"])
        if not continuity_match:
            raise Stage1Error("Cannot extract peptide-continuity range from frozen policy")
        self.continuity_range = tuple(float(value) for value in continuity_match.groups())
        self.clash_minimum = declared_number(geometry["nonbonded_clash_screen"])
        self.graph_cutoff = declared_number(policy["metrics_and_checks"]["surface_coherence"]["graph_definition"]["edges"])
        self.glycan_cutoff = policy["metrics_and_checks"]["glycan_occlusion"]["residue_occluded_threshold"]["minimum_distance_angstrom_inclusive"]
        self._chain_cutoff = declared_number(policy["metrics_and_checks"]["domain_and_chain_dependence"]["contact_measurements"]["non_A5_interchain_contact"])
        self.contact_cutoffs = tuple(policy["candidate_sites"]["A5_3G1"]["decision_region"]["required_sensitivity_cutoffs_angstrom"])
        self.target = load_evaluation_target(evaluation_target, root) if evaluation_target else None
        self.source_cache = {}
        self.residue_cache = {}
        self.car_cache = {}
        self.contact_cache = {}

    def target_provenance(self):
        if self.target is not None:
            return self.target.provenance()
        return {
            "status": "unresolved",
            "reason": "digest-recorded cleaned Gc evaluation target was not supplied",
            "sha256": None,
            "digest_verified": False,
            "cleaned_target_dependent_fields": "unresolved",
        }

    def source_variants(self, pdb_id, row):
        return self.variant_structures[pdb_id].for_mapping(row)

    def partner_record(self, variant, partner, minimum, cutoff=None):
        record = distance_record(variant, partner, minimum)
        record["partner"] = partner.residue.identity()
        if cutoff is not None:
            record["contact_at_declared_cutoff"] = minimum["distance"] <= cutoff + 1e-12
            record["declared_cutoff_angstrom"] = cutoff
        return record

    def source_measurement(self, pdb_id, variant):
        cache_key = (pdb_id, variant.key)
        if cache_key in self.source_cache:
            return self.source_cache[cache_key]
        structure = self.variant_structures[pdb_id]
        model = variant.residue.model_id
        glycan = []
        for partner in structure.variants:
            if partner.residue.model_id != model or partner.residue.entity_id not in structure.base.glycan_entity_ids:
                continue
            minimum = minimum_atom_pair(variant.residue, partner.residue)
            if minimum is not None:
                glycan.append(self.partner_record(variant, partner, minimum, self.glycan_cutoff))
        non_a5 = []
        nearest_by_chain = {}
        a5 = []
        for partner in structure.variants:
            if partner.residue.model_id != model or partner.residue.entity_id not in structure.base.polymer_entity_ids:
                continue
            if partner.residue.entity_id == structure.base.a5_entity_id:
                minimum = minimum_atom_pair(variant.residue, partner.residue)
                if minimum is not None and minimum["distance"] <= max(self.contact_cutoffs) + 1e-12:
                    record = self.partner_record(variant, partner, minimum)
                    record["first_inclusive_contact_radius_angstrom"] = first_contact_radius(minimum["distance"], self.contact_cutoffs)
                    a5.append(record)
                continue
            if partner.residue.label_asym_id == variant.residue.label_asym_id:
                continue
            minimum = minimum_atom_pair(variant.residue, partner.residue)
            if minimum is None:
                continue
            record = self.partner_record(variant, partner, minimum, self.chain_cutoff_value)
            chain_id = partner.residue.label_asym_id
            if chain_id not in nearest_by_chain or record["distance_angstrom"] < nearest_by_chain[chain_id]["distance_angstrom"]:
                nearest_by_chain[chain_id] = record
            if minimum["distance"] <= self.chain_cutoff_value + 1e-12:
                non_a5.append(record)
        result = {
            "model_id": model,
            "altloc": altloc_evidence(variant),
            **atom_order_evidence(variant),
            "glycan_contacts": glycan,
            "glycan_contact_at_4_5": any(row["contact_at_declared_cutoff"] for row in glycan),
            "non_a5_interchain": {
                "contacts_at_4_5": non_a5,
                "nearest_by_label_chain": nearest_by_chain,
                "contact_at_4_5": bool(non_a5),
                "A5_excluded": True,
            },
            "a5_contacts_at_or_below_5_0": a5,
            "a5_first_contact_radii": sorted({row["first_inclusive_contact_radius_angstrom"] for row in a5}),
        }
        self.source_cache[cache_key] = result
        return result

    @property
    def chain_cutoff_value(self):
        return self._chain_cutoff

    def target_variants_for(self, source_variant):
        residue = source_variant.residue
        return [
            variant
            for variant in self.target.variants
            if variant.residue.auth_asym_id == residue.auth_asym_id
            and variant.residue.auth_seq_id == residue.auth_seq_id
            and variant.residue.insertion_code == residue.insertion_code
            and variant.residue.comp_id == residue.comp_id
        ]

    def target_context(self, current):
        residues = []
        for key, representative in self.target.representatives.items():
            if key[0] != current.residue.model_id:
                continue
            residues.append(current.residue if key == current.residue.key else representative)
        return residues

    def context_alternatives_unresolved(self, current):
        groups = defaultdict(list)
        for variant in self.target.variants:
            if variant.residue.model_id == current.residue.model_id:
                groups[variant.residue.key].append(variant)
        for key, variants in groups.items():
            if key == current.residue.key or len(variants) <= 1:
                continue
            for other in variants:
                minimum = minimum_atom_pair(current.residue, other.residue)
                if minimum is not None and minimum["distance"] <= max(self.contact_cutoffs) + 1e-12:
                    return True
        return False

    def car_measurement(self, variant):
        if variant.key in self.car_cache:
            return self.car_cache[variant.key]
        order = atom_order_evidence(variant)
        context_residues = self.target_context(variant)
        missing_radii = sorted({atom.element for residue in context_residues for atom in residue.atoms if atom.element not in ATOMIC_RADII})
        complete_inputs = bool(order["backbone_ordered"] and order["fully_modeled"] and not missing_radii)
        context_alternatives = self.context_alternatives_unresolved(variant)
        series = {}
        for points in self.n_points:
            if missing_radii:
                series[str(points)] = {"asa_context_A2": None, "asa_isolated_A2": None, "car": None, "status": "unresolved_missing_radius"}
                continue
            isolated_map = residue_sasa((variant.residue,), probe_radius=self.probe_radius, n_points=points)
            context_map = residue_sasa(context_residues, probe_radius=self.probe_radius, n_points=points)
            isolated = isolated_map.get(variant.residue.key)
            context = context_map.get(variant.residue.key)
            car = context / isolated if context is not None and isolated else None
            series[str(points)] = {
                "asa_context_A2": rounded(context),
                "asa_isolated_A2": rounded(isolated),
                "car": rounded(car),
                "status": ("computed" if complete_inputs else "computed_incomplete_policy_inputs") if car is not None else "unresolved_zero_or_missing_isolated_asa",
            }
        result = {
            "model_id": variant.residue.model_id,
            "altloc": altloc_evidence(variant),
            **order,
            "car": series,
            "missing_radii_elements": missing_radii,
            "missing_radius_check_scope": "current residue and every atom in the target SASA context",
            "context_alternatives_unresolved": context_alternatives,
            "complete_coordinate_and_radius_inputs": complete_inputs,
            "threshold_classification_applied": False,
        }
        self.car_cache[variant.key] = result
        return result

    def target_evidence(self, source_variants):
        if self.target is None:
            return unresolved_target(self.n_points)
        if not source_variants:
            return {
                **unresolved_target(self.n_points),
                "reason": "no source residue is available to look up in the cleaned target",
                "target_sha256": self.target.sha256,
            }
        target_variants = self.target_variants_for(source_variants[0])
        if not target_variants:
            return {
                **unresolved_target(self.n_points),
                "reason": "author chain/residue/insertion/name lookup was absent in the supplied cleaned target",
                "target_sha256": self.target.sha256,
                "target_lookup": {"status": "unresolved", "matched_variant_count": 0},
            }
        measurements = [self.car_measurement(variant) for variant in target_variants]
        return {
            "status": "computed",
            "reason": None,
            "target_sha256": self.target.sha256,
            "target_lookup": {
                "status": "matched",
                "matched_variant_count": len(target_variants),
                "identity": source_variants[0].residue.identity(),
            },
            "model_altloc_variants": measurements,
            "model_altloc_classification_consistency": {
                "backbone_ordered": consistency([row["backbone_ordered"] for row in measurements]),
                "fully_modeled": consistency([row["fully_modeled"] for row in measurements]),
                "CAR_measurement_status": {
                    str(points): consistency([row["car"][str(points)]["status"] for row in measurements])
                    for points in self.n_points
                },
            },
            "car": {
                str(points): {
                    "status": "computed_per_model_altloc",
                    "values": [variant["car"][str(points)]["car"] for variant in measurements],
                }
                for points in self.n_points
            },
            "threshold_classification_applied": False,
        }

    def residue_evidence(self, pdb_id, row):
        cache_key = (pdb_id, int(row["gc_position"]))
        if cache_key in self.residue_cache:
            return copy.deepcopy(self.residue_cache[cache_key])
        variants = self.source_variants(pdb_id, row)
        measurements = [self.source_measurement(pdb_id, variant) for variant in variants]
        result = {
            "status": "computed" if measurements else "unresolved",
            "reference_identity": {
                "expected_residue": row["expected_residue"],
                "deposited_residue": row["deposited_residue"],
                "discrepancy": row["discrepancy"],
                "reference_match": row["expected_residue"] == row["deposited_residue"],
            },
            "model_altloc_variants": measurements,
            "model_altloc_classification_consistency": {
                "backbone_ordered": consistency([row["backbone_ordered"] for row in measurements]),
                "fully_modeled": consistency([row["fully_modeled"] for row in measurements]),
                "glycan_contact_at_4_5": consistency([row["glycan_contact_at_4_5"] for row in measurements]),
                "non_a5_interchain_contact_at_4_5": consistency([row["non_a5_interchain"]["contact_at_4_5"] for row in measurements]),
                "a5_first_contact_radii": consistency([row["a5_first_contact_radii"] for row in measurements]),
            },
            "cleaned_target": self.target_evidence(variants),
            "domain_assignment": {"status": "unknown", "reason": "no reviewed residue-level domain assignment supplied"},
            "suitability_outcome_applied": False,
        }
        self.residue_cache[cache_key] = result
        return copy.deepcopy(result)

    def mapping_for_variant(self, pdb_id, variant):
        residue = variant.residue
        for row in self.mappings[pdb_id].values():
            if row["entity_id"] == residue.entity_id and row["label_asym_id"] == residue.label_asym_id and row["label_seq_id"] == residue.label_seq_id:
                return row
        return None

    def a5_contact_maps(self, pdb_id):
        if pdb_id in self.contact_cache:
            return self.contact_cache[pdb_id]
        structure = self.variant_structures[pdb_id]
        gc_variants = [variant for variant in structure.variants if variant.residue.entity_id == structure.base.gc_entity_id]
        a5_variants = [variant for variant in structure.variants if variant.residue.entity_id == structure.base.a5_entity_id]
        records = []
        for gc in gc_variants:
            mapping = self.mapping_for_variant(pdb_id, gc)
            for a5 in a5_variants:
                if gc.residue.model_id != a5.residue.model_id:
                    continue
                minimum = minimum_atom_pair(gc.residue, a5.residue)
                if minimum is None or minimum["distance"] > max(self.contact_cutoffs) + 1e-12:
                    continue
                records.append(
                    {
                        "pdb_id": pdb_id,
                        "model_id": gc.residue.model_id,
                        "gc_altloc_variant": gc.altloc_id,
                        "gc_altloc_occupancies": altloc_evidence(gc)["atoms"],
                        "a5_altloc_variant": a5.altloc_id,
                        "a5_altloc_occupancies": altloc_evidence(a5)["atoms"],
                        **contact_residue_fields("gc", gc.residue),
                        "gc_position": int(mapping["gc_position"]) if mapping else None,
                        "uniprot_position": int(mapping["uniprot_position"]) if mapping else None,
                        **contact_residue_fields("a5", a5.residue),
                        "distance_angstrom": rounded(minimum["distance"]),
                        "_unrounded_distance": minimum["distance"],
                        "first_inclusive_contact_radius_angstrom": first_contact_radius(minimum["distance"], self.contact_cutoffs),
                        "gc_atom_id": minimum["first_atom"].label_atom_id,
                        "a5_atom_id": minimum["second_atom"].label_atom_id,
                    }
                )
        cutoff_maps = {}
        unions = {}
        for cutoff in self.contact_cutoffs:
            groups = {
                (variant.residue.model_id, variant.residue.label_asym_id, variant.residue.auth_asym_id, variant.altloc_id): set()
                for variant in gc_variants
            }
            for record in records:
                if record["_unrounded_distance"] <= cutoff + 1e-12 and record["gc_position"] is not None:
                    groups[(record["model_id"], record["gc_label_asym_id"], record["gc_auth_asym_id"], record["gc_altloc_variant"])].add(record["gc_position"])
            maps = [
                {"model_id": key[0], "gc_label_asym_id": key[1], "gc_auth_asym_id": key[2], "gc_altloc_variant": key[3], "gc_positions": sorted(value)}
                for key, value in sorted(groups.items(), key=lambda item: (numeric_text(item[0][0]), item[0][1], item[0][2], item[0][3]))
            ]
            cutoff_maps[str(cutoff)] = maps
            unions[str(cutoff)] = sorted({position for row in maps for position in row["gc_positions"]})
        classifications = {}
        for cutoff, maps in cutoff_maps.items():
            classifications[cutoff] = consistency([row["gc_positions"] for row in maps])
        for record in records:
            del record["_unrounded_distance"]
        result = {
            "policy": "every deposited Gc/A5 model and residue altloc variant; no occupancy cutoff; A5 measured before removal",
            "contact_records_at_or_below_5_0": records,
            "per_model_altloc_cutoff_residue_sets": cutoff_maps,
            "union_gc_positions_by_cutoff": unions,
            "model_altloc_classification_consistency": classifications,
            "models_without_deposited_A5": sorted({variant.residue.model_id for variant in gc_variants} - {variant.residue.model_id for variant in a5_variants}, key=numeric_text),
            "threshold_classification_applied": False,
        }
        self.contact_cache[pdb_id] = result
        return result

    def pair_variants(self, first_variants, second_variants):
        for first in first_variants:
            for second in second_variants:
                if first.residue.model_id == second.residue.model_id:
                    yield first, second

    def geometry_records(self, pdb_id, positions, variants_by_position, covalent_pairs=None, covalent_annotation_status="deposited_struct_conn"):
        continuity = []
        clashes = []
        covalent_pairs = self.variant_structures[pdb_id].covalent_pairs if covalent_pairs is None else covalent_pairs
        for first_position, second_position in zip(positions, positions[1:]):
            if second_position != first_position + 1:
                continue
            pairs = list(self.pair_variants(variants_by_position[first_position], variants_by_position[second_position]))
            if not pairs:
                continuity.append(
                    {
                        "kind": "peptide_continuity",
                        "gc_positions": [first_position, second_position],
                        "model_id": None,
                        "distance_angstrom": None,
                        "measurement_status": "unresolved_no_shared_model_residue_variants",
                        "declared_range_angstrom": list(self.continuity_range),
                        "within_declared_range": None,
                    }
                )
                continue
            for first, second in pairs:
                first_atom = first.residue.atom("C")
                second_atom = second.residue.atom("N")
                distance = math.dist(first_atom.coord, second_atom.coord) if first_atom and second_atom else None
                continuity.append(
                    {
                        "kind": "peptide_continuity",
                        "gc_positions": [first_position, second_position],
                        "model_id": first.residue.model_id,
                        "first_altloc_variant": first.altloc_id,
                        "second_altloc_variant": second.altloc_id,
                        "distance_angstrom": rounded(distance),
                        "measurement_status": "computed" if distance is not None else "unresolved_missing_C_or_N",
                        "declared_range_angstrom": list(self.continuity_range),
                        "within_declared_range": self.continuity_range[0] - 1e-12 <= distance <= self.continuity_range[1] + 1e-12 if distance is not None else None,
                    }
                )
        for first_position, second_position in combinations(positions, 2):
            if second_position == first_position + 1:
                continue
            pairs = list(self.pair_variants(variants_by_position[first_position], variants_by_position[second_position]))
            if not pairs:
                clashes.append(
                    {
                        "kind": "nonbonded_clash_screen",
                        "gc_positions": [first_position, second_position],
                        "model_id": None,
                        "distance_angstrom": None,
                        "measurement_status": "unresolved_no_shared_model_residue_variants",
                        "declared_minimum_angstrom": self.clash_minimum,
                        "below_declared_minimum": None,
                        "excluded_deposited_covalent_pair": False,
                        "covalent_annotation_status": covalent_annotation_status,
                        "cys_sg_sg": None,
                    }
                )
                continue
            for first, second in pairs:
                minimum = minimum_atom_pair(first.residue, second.residue)
                pair_key = tuple(sorted(((first.residue.label_asym_id, first.residue.label_seq_id), (second.residue.label_asym_id, second.residue.label_seq_id))))
                covalent = pair_key in covalent_pairs
                cys_sg = None
                if first.residue.comp_id == "CYS" and second.residue.comp_id == "CYS":
                    first_sg = first.residue.atom("SG")
                    second_sg = second.residue.atom("SG")
                    if first_sg and second_sg:
                        sg_distance = math.dist(first_sg.coord, second_sg.coord)
                        cys_sg = {
                            "distance_angstrom": rounded(sg_distance),
                            "unannotated_close_pair": (not covalent and sg_distance < self.clash_minimum) if covalent_annotation_status == "deposited_struct_conn" else None,
                        }
                clashes.append(
                    {
                        "kind": "nonbonded_clash_screen",
                        "gc_positions": [first_position, second_position],
                        "model_id": first.residue.model_id,
                        "first_altloc_variant": first.altloc_id,
                        "second_altloc_variant": second.altloc_id,
                        "distance_angstrom": rounded(minimum["distance"]) if minimum else None,
                        "measurement_status": "computed" if minimum else "unresolved_missing_heavy_atoms",
                        "declared_minimum_angstrom": self.clash_minimum,
                        "below_declared_minimum": None if minimum is None else (False if covalent else minimum["distance"] < self.clash_minimum - 1e-12),
                        "excluded_deposited_covalent_pair": covalent,
                        "covalent_annotation_status": covalent_annotation_status,
                        "cys_sg_sg": cys_sg,
                    }
                )
        return continuity, clashes

    def sidechain_residue(self, residue):
        one_letter = standard_one_letter(residue.comp_id)
        atom_ids = {"CA"} if one_letter == "G" else set(SIDECHAIN_HEAVY_ATOMS.get(one_letter, ()))
        return ResidueRecord(*residue.key, tuple(atom for atom in residue.atoms if atom.label_atom_id in atom_ids))

    def graph_edges(self, positions, variants_by_position):
        edges = []
        states = defaultdict(list)
        for first_position, second_position in combinations(positions, 2):
            pairs = list(self.pair_variants(variants_by_position[first_position], variants_by_position[second_position]))
            if not pairs:
                states[(first_position, second_position)].append(None)
                continue
            for first, second in pairs:
                first_sidechain = self.sidechain_residue(first.residue)
                second_sidechain = self.sidechain_residue(second.residue)
                minimum = minimum_atom_pair(first_sidechain, second_sidechain)
                is_edge = minimum is not None and minimum["distance"] <= self.graph_cutoff + 1e-12
                states[(first_position, second_position)].append(is_edge if minimum else None)
                if is_edge:
                    edges.append(
                        {
                            "gc_positions": [first_position, second_position],
                            "model_id": first.residue.model_id,
                            "first_altloc_variant": first.altloc_id,
                            "second_altloc_variant": second.altloc_id,
                            "minimum_sidechain_distance_angstrom": rounded(minimum["distance"]),
                            "first_atom_id": minimum["first_atom"].label_atom_id,
                            "second_atom_id": minimum["second_atom"].label_atom_id,
                            "cutoff_angstrom": self.graph_cutoff,
                        }
                    )
        return edges, {f"{first}-{second}": consistency(values) for (first, second), values in states.items()}

    def target_patch_evidence(self, patch, pdb_id, positions, mappings):
        if self.target is None:
            for row in patch["residue_metrics"]:
                row["policy_evidence"]["cleaned_target"]["geometry_measurements"] = None
            return {
                "status": "unresolved",
                "reason": "digest-recorded cleaned Gc evaluation target was not supplied",
                "local_geometry": None,
                "surface_graph": None,
            }
        variants_by_position = {}
        for position in positions:
            source = self.source_variants(pdb_id, mappings[position])
            variants_by_position[position] = self.target_variants_for(source[0]) if source else []
        continuity, clashes = self.geometry_records(
            pdb_id,
            positions,
            variants_by_position,
            covalent_pairs=frozenset(),
            covalent_annotation_status="unavailable_in_evaluation_target_parser",
        )
        geometry = continuity + clashes
        for row in patch["residue_metrics"]:
            position = row["gc_position"]
            row["policy_evidence"]["cleaned_target"]["geometry_measurements"] = [
                record for record in geometry if position in record["gc_positions"]
            ]
        edges, edge_consistency = self.graph_edges(positions, variants_by_position)
        nodes = [
            {
                "gc_position": row["gc_position"],
                "backbone_ordered": row["policy_evidence"]["cleaned_target"].get("model_altloc_classification_consistency", {}).get("backbone_ordered", consistency([])),
                "fully_modeled": row["policy_evidence"]["cleaned_target"].get("model_altloc_classification_consistency", {}).get("fully_modeled", consistency([])),
                "policy_node_eligibility": "not_evaluated_no_suitability_decision",
            }
            for row in patch["residue_metrics"]
        ]
        return {
            "status": "computed",
            "target_sha256": self.target.sha256,
            "local_geometry": {
                "continuity_measurements": continuity,
                "clash_measurements": clashes,
                "continuity_classification_consistency": consistency([row["within_declared_range"] for row in continuity]),
                "clash_classification_consistency": consistency([row["below_declared_minimum"] for row in clashes]),
            },
            "surface_graph": {
                "definition": "side-chain heavy atoms <= 5.0 A in the digest-recorded target; glycine uses CA",
                "nodes": nodes,
                "edges": edges,
                "edge_classification_consistency": edge_consistency,
                "policy_node_eligibility_applied": False,
            },
        }

    def add_patch_evidence(self, patch, definition, mappings):
        pdb_id = patch["pdb_id"]
        positions = definition["gc_positions"]
        variants_by_position = {position: self.source_variants(pdb_id, mappings[position]) for position in positions}
        for row in patch["residue_metrics"]:
            row["policy_evidence"] = self.residue_evidence(pdb_id, mappings[row["gc_position"]])
        continuity, clashes = self.geometry_records(pdb_id, positions, variants_by_position)
        geometry = continuity + clashes
        for row in patch["residue_metrics"]:
            position = row["gc_position"]
            row["policy_evidence"]["geometry_measurements"] = [record for record in geometry if position in record["gc_positions"]]
        edges, edge_consistency = self.graph_edges(positions, variants_by_position)
        nodes = []
        for row in patch["residue_metrics"]:
            evidence = row["policy_evidence"]
            nodes.append(
                {
                    "gc_position": row["gc_position"],
                    "source_backbone_ordered": evidence["model_altloc_classification_consistency"]["backbone_ordered"],
                    "source_fully_modeled": evidence["model_altloc_classification_consistency"]["fully_modeled"],
                    "cleaned_target_status": evidence["cleaned_target"]["status"],
                    "policy_node_eligibility": "not_evaluated_no_suitability_decision",
                }
            )
        patch["policy_raw_evidence"] = {
            "local_geometry": {
                "continuity_measurements": continuity,
                "clash_measurements": clashes,
                "continuity_classification_consistency": consistency([row["within_declared_range"] for row in continuity]),
                "clash_classification_consistency": consistency([row["below_declared_minimum"] for row in clashes]),
                "site_outcome_applied": False,
            },
            "surface_graph": {
                "definition": "side-chain heavy atoms <= 5.0 A; glycine uses CA; raw edges are independent of unresolved policy-node eligibility",
                "nodes": nodes,
                "edges": edges,
                "edge_classification_consistency": edge_consistency,
                "policy_node_eligibility_applied": False,
            },
            "cleaned_target": self.target_patch_evidence(patch, pdb_id, positions, mappings),
            "cleaned_target_dependent_fields_status": self.target_provenance()["status"],
        }
        return patch
