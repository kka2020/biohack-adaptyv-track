import math
from collections import defaultdict
from dataclasses import dataclass
from itertools import combinations

import numpy as np
from Bio.PDB.Atom import Atom as BioAtom
from Bio.PDB.Chain import Chain as BioChain
from Bio.PDB.MMCIF2Dict import MMCIF2Dict
from Bio.PDB.Model import Model as BioModel
from Bio.PDB.Residue import Residue as BioResidue
from Bio.PDB.SASA import ShrakeRupley

from stage1.mmcif_audit import cif_rows, clean
from stage1.util import Stage1Error


CUTOFFS = (4.0, 4.5, 5.0)
BACKBONE_ATOMS = ("N", "CA", "C", "O")
WATER_COMPONENTS = {"HOH", "DOD"}
POLICY_ID = "model_min__altloc_max_occupancy_blank_tie__heavy_v1"
MODEL_ALTLOC_POLICY = (
    "lowest numeric deposited model; one altloc per atom chosen by highest numeric occupancy, "
    "then blank, then lexical altloc; hydrogen/deuterium excluded"
)


def rounded(value, digits=6):
    if value is None:
        return None
    result = round(float(value), digits)
    return 0.0 if result == 0 else result


def numeric_text(value):
    try:
        return (0, int(value), "")
    except (TypeError, ValueError):
        return (1, 0, str(value))


def residue_sort_key(residue):
    return (
        residue.label_asym_id,
        numeric_text(residue.label_seq_id),
        numeric_text(residue.auth_seq_id),
        residue.insertion_code,
        residue.comp_id,
    )


@dataclass(frozen=True)
class AtomRecord:
    label_atom_id: str
    auth_atom_id: str
    element: str
    altloc_id: str
    occupancy: object
    coord: tuple


@dataclass(frozen=True)
class ResidueRecord:
    model_id: str
    entity_id: str
    label_asym_id: str
    auth_asym_id: str
    label_seq_id: str
    auth_seq_id: str
    insertion_code: str
    comp_id: str
    atoms: tuple

    @property
    def key(self):
        return (
            self.model_id,
            self.entity_id,
            self.label_asym_id,
            self.auth_asym_id,
            self.label_seq_id,
            self.auth_seq_id,
            self.insertion_code,
            self.comp_id,
        )

    def atom(self, atom_id):
        return next((atom for atom in self.atoms if atom.label_atom_id == atom_id), None)

    def identity(self):
        return {
            "entity_id": self.entity_id,
            "label_asym_id": self.label_asym_id,
            "auth_asym_id": self.auth_asym_id,
            "label_seq_id": self.label_seq_id,
            "auth_seq_id": self.auth_seq_id,
            "insertion_code": self.insertion_code,
            "comp_id": self.comp_id,
        }


@dataclass(frozen=True)
class StructureModel:
    pdb_id: str
    source_sha256: str
    model_id: str
    residues: tuple
    gc_entity_id: str
    gc_label_asym_id: str
    a5_entity_id: object
    glycan_entity_ids: frozenset
    polymer_entity_ids: frozenset

    @property
    def by_key(self):
        return {residue.key: residue for residue in self.residues}

    @property
    def glycan_residues(self):
        return tuple(residue for residue in self.residues if residue.entity_id in self.glycan_entity_ids)

    def mapping_residue(self, row):
        if not row.get("label_seq_id"):
            return None
        matches = [
            residue
            for residue in self.residues
            if residue.entity_id == row["entity_id"]
            and residue.label_asym_id == row["label_asym_id"]
            and residue.label_seq_id == row["label_seq_id"]
        ]
        if len(matches) > 1:
            raise Stage1Error(f"Residue mapping is not unique in {self.pdb_id}: {row}")
        return matches[0] if matches else None


def normalize_description(value):
    return "".join(character for character in clean(value).casefold() if character.isalnum())


def identify_entities(data, audit):
    gc_chains = audit.get("gc_chains", [])
    if len(gc_chains) != 1:
        raise Stage1Error(f"Expected exactly one audited Gc chain in {audit['pdb_id']}, found {len(gc_chains)}")
    gc_chain = gc_chains[0]
    a5_candidates = [
        row["id"]
        for row in cif_rows(data, "_entity")
        if normalize_description(row.get("pdbx_description")) in {"a5", "scfva5"}
    ]
    if len(a5_candidates) > 1:
        raise Stage1Error(f"Multiple deposited A5 entity candidates in {audit['pdb_id']}: {a5_candidates}")
    polymer_entity_ids = frozenset(row["entity_id"] for row in cif_rows(data, "_entity_poly"))
    glycan_entity_ids = frozenset(audit.get("deposited_glycan_annotations", {}).get("entity_ids", []))
    return {
        "gc_entity_id": gc_chain["entity_id"],
        "gc_label_asym_id": gc_chain["label_asym_id"],
        "a5_entity_id": a5_candidates[0] if a5_candidates else None,
        "glycan_entity_ids": glycan_entity_ids,
        "polymer_entity_ids": polymer_entity_ids,
    }


def selected_model_id(atom_rows, pdb_id):
    model_ids = sorted({clean(row.get("pdbx_PDB_model_num")) or "1" for row in atom_rows}, key=numeric_text)
    if not model_ids:
        raise Stage1Error(f"No coordinate models are deposited for {pdb_id}")
    return model_ids[0]


def occupancy(row):
    value = clean(row.get("occupancy"))
    if not value:
        return None
    try:
        result = float(value)
    except ValueError as error:
        raise Stage1Error(f"Invalid atom occupancy: {value}") from error
    if not math.isfinite(result):
        raise Stage1Error(f"Non-finite atom occupancy: {value}")
    return result


def altloc_choice(rows):
    def choice_key(row):
        value = occupancy(row)
        altloc = clean(row.get("label_alt_id"))
        return (value is None, -(value or 0.0), bool(altloc), altloc)

    return sorted(rows, key=choice_key)[0]


def atom_record(row):
    element = clean(row.get("type_symbol")).upper()
    if not element:
        raise Stage1Error(f"Atom has no deposited element: {row}")
    try:
        coord = tuple(float(row[name]) for name in ("Cartn_x", "Cartn_y", "Cartn_z"))
    except (KeyError, ValueError) as error:
        raise Stage1Error(f"Invalid atom coordinates: {row}") from error
    if not all(math.isfinite(value) for value in coord):
        raise Stage1Error(f"Non-finite atom coordinates: {row}")
    return AtomRecord(
        label_atom_id=clean(row.get("label_atom_id")),
        auth_atom_id=clean(row.get("auth_atom_id")) or clean(row.get("label_atom_id")),
        element=element,
        altloc_id=clean(row.get("label_alt_id")),
        occupancy=occupancy(row),
        coord=coord,
    )


def residue_key(row, model_id):
    return (
        model_id,
        clean(row.get("label_entity_id")),
        clean(row.get("label_asym_id")),
        clean(row.get("auth_asym_id")),
        clean(row.get("label_seq_id")),
        clean(row.get("auth_seq_id")),
        clean(row.get("pdbx_PDB_ins_code")),
        clean(row.get("label_comp_id")),
    )


def load_structure(path, pdb_id, source_sha256, audit):
    data = MMCIF2Dict(str(path))
    atom_rows = cif_rows(data, "_atom_site")
    model_id = selected_model_id(atom_rows, pdb_id)
    grouped = defaultdict(lambda: defaultdict(list))
    for row in atom_rows:
        if (clean(row.get("pdbx_PDB_model_num")) or "1") != model_id:
            continue
        if clean(row.get("type_symbol")).upper() in {"H", "D"}:
            continue
        key = residue_key(row, model_id)
        atom_id = (clean(row.get("label_atom_id")), clean(row.get("auth_atom_id")))
        grouped[key][atom_id].append(row)
    residues = []
    for key, atom_groups in grouped.items():
        atoms = []
        for atom_id in sorted(atom_groups):
            selected = atom_record(altloc_choice(atom_groups[atom_id]))
            if not selected.label_atom_id:
                raise Stage1Error(f"Atom has no label_atom_id in {pdb_id}: {key}")
            atoms.append(selected)
        residues.append(ResidueRecord(*key, tuple(atoms)))
    residues.sort(key=residue_sort_key)
    return StructureModel(
        pdb_id=pdb_id,
        source_sha256=source_sha256,
        model_id=model_id,
        residues=tuple(residues),
        **identify_entities(data, audit),
    )


def minimum_atom_pair(first, second):
    first_atoms = sorted(first.atoms, key=lambda atom: (atom.label_atom_id, atom.altloc_id, atom.auth_atom_id))
    second_atoms = sorted(second.atoms, key=lambda atom: (atom.label_atom_id, atom.altloc_id, atom.auth_atom_id))
    if not first_atoms or not second_atoms:
        return None
    first_coords = np.asarray([atom.coord for atom in first_atoms], dtype=np.float64)
    second_coords = np.asarray([atom.coord for atom in second_atoms], dtype=np.float64)
    differences = first_coords[:, None, :] - second_coords[None, :, :]
    squared = np.einsum("ijk,ijk->ij", differences, differences)
    first_index, second_index = np.unravel_index(int(np.argmin(squared)), squared.shape)
    return {
        "first_atom": first_atoms[first_index],
        "second_atom": second_atoms[second_index],
        "distance": float(np.sqrt(squared[first_index, second_index])),
    }


def mapping_index(residue_rows, pdb_id):
    result = {}
    for row in residue_rows:
        if row["pdb_id"] != pdb_id or not row.get("label_seq_id"):
            continue
        key = (row["entity_id"], row["label_asym_id"], row["label_seq_id"])
        if key in result:
            raise Stage1Error(f"Duplicate residue mapping for {pdb_id} {key}")
        result[key] = row
    return result


def contact_residue_fields(prefix, residue):
    return {
        f"{prefix}_entity_id": residue.entity_id,
        f"{prefix}_label_asym_id": residue.label_asym_id,
        f"{prefix}_auth_asym_id": residue.auth_asym_id,
        f"{prefix}_label_seq_id": residue.label_seq_id,
        f"{prefix}_auth_seq_id": residue.auth_seq_id,
        f"{prefix}_insertion_code": residue.insertion_code,
        f"{prefix}_comp_id": residue.comp_id,
    }


def compute_a5_contacts(structure, residue_rows, cutoffs=CUTOFFS):
    cutoffs = tuple(float(cutoff) for cutoff in cutoffs)
    if not cutoffs or any(cutoff <= 0 for cutoff in cutoffs) or tuple(sorted(cutoffs)) != cutoffs:
        raise ValueError("Contact cutoffs must be positive and ordered")
    output = {cutoff: [] for cutoff in cutoffs}
    if structure.a5_entity_id is None:
        return output
    gc_residues = [residue for residue in structure.residues if residue.entity_id == structure.gc_entity_id]
    a5_residues = [residue for residue in structure.residues if residue.entity_id == structure.a5_entity_id]
    mappings = mapping_index(residue_rows, structure.pdb_id)
    for gc_residue in gc_residues:
        mapping = mappings.get((gc_residue.entity_id, gc_residue.label_asym_id, gc_residue.label_seq_id))
        for a5_residue in a5_residues:
            minimum = minimum_atom_pair(gc_residue, a5_residue)
            if minimum is None or minimum["distance"] > max(cutoffs) + 1e-12:
                continue
            record = {
                "pdb_id": structure.pdb_id,
                "model_id": structure.model_id,
                **contact_residue_fields("gc", gc_residue),
                "gc_position": int(mapping["gc_position"]) if mapping else None,
                "uniprot_position": int(mapping["uniprot_position"]) if mapping else None,
                "gc_mapping_status": "mapped" if mapping else "unmapped_construct_residue",
                "gc_atom_id": minimum["first_atom"].label_atom_id,
                "gc_auth_atom_id": minimum["first_atom"].auth_atom_id,
                "gc_altloc_id": minimum["first_atom"].altloc_id,
                **contact_residue_fields("a5", a5_residue),
                "a5_atom_id": minimum["second_atom"].label_atom_id,
                "a5_auth_atom_id": minimum["second_atom"].auth_atom_id,
                "a5_altloc_id": minimum["second_atom"].altloc_id,
                "distance_angstrom": rounded(minimum["distance"]),
                "model_altloc_policy": POLICY_ID,
                "source_sha256": structure.source_sha256,
            }
            for cutoff in cutoffs:
                if minimum["distance"] <= cutoff + 1e-12:
                    output[cutoff].append(record)
    for contacts in output.values():
        contacts.sort(
            key=lambda row: (
                row["gc_label_asym_id"],
                numeric_text(row["gc_label_seq_id"]),
                row["gc_insertion_code"],
                row["a5_label_asym_id"],
                numeric_text(row["a5_label_seq_id"]),
                row["a5_insertion_code"],
            )
        )
    return output


def contact_identity(row):
    fields = (
        "pdb_id",
        "model_id",
        "gc_entity_id",
        "gc_label_asym_id",
        "gc_auth_asym_id",
        "gc_label_seq_id",
        "gc_auth_seq_id",
        "gc_insertion_code",
        "a5_entity_id",
        "a5_label_asym_id",
        "a5_auth_asym_id",
        "a5_label_seq_id",
        "a5_auth_seq_id",
        "a5_insertion_code",
    )
    return tuple(row[field] for field in fields)


def validate_nested_contacts(contacts_by_cutoff, cutoffs=CUTOFFS):
    identities = {}
    records = {}
    for cutoff in cutoffs:
        contacts = contacts_by_cutoff[cutoff]
        identities[cutoff] = {contact_identity(row) for row in contacts}
        records[cutoff] = {contact_identity(row): row for row in contacts}
        if len(identities[cutoff]) != len(contacts):
            raise Stage1Error(f"Duplicate Gc-A5 residue-pair contacts at cutoff {cutoff}")
    checks = []
    for smaller, larger in zip(cutoffs, cutoffs[1:]):
        subset = identities[smaller] <= identities[larger]
        identical = all(records[smaller][key] == records[larger][key] for key in identities[smaller]) if subset else False
        checks.append(
            {
                "smaller_cutoff_angstrom": smaller,
                "larger_cutoff_angstrom": larger,
                "is_subset": subset,
                "shared_records_identical": identical,
            }
        )
    return {
        "status": "pass" if all(check["is_subset"] and check["shared_records_identical"] for check in checks) else "fail",
        "checks": checks,
        "contact_counts": {str(cutoff): len(identities[cutoff]) for cutoff in cutoffs},
    }


def source_residue(structure, row, prefix):
    expected = {
        "model_id": row["model_id"],
        **{key[len(prefix) + 1 :]: value for key, value in row.items() if key.startswith(prefix + "_") and key[len(prefix) + 1 :] in {
            "entity_id", "label_asym_id", "auth_asym_id", "label_seq_id", "auth_seq_id", "insertion_code", "comp_id"
        }},
    }
    matches = []
    for residue in structure.residues:
        observed = {"model_id": residue.model_id, **residue.identity()}
        if all(observed[field] == value for field, value in expected.items()):
            matches.append(residue)
    if len(matches) != 1:
        raise Stage1Error(f"Contact residue does not round-trip uniquely to {structure.pdb_id}: {expected}")
    return matches[0]


def validate_contact_round_trip(row, structure):
    if row["source_sha256"] != structure.source_sha256:
        raise Stage1Error("Contact source SHA-256 differs from its verified mmCIF")
    gc_residue = source_residue(structure, row, "gc")
    a5_residue = source_residue(structure, row, "a5")
    minimum = minimum_atom_pair(gc_residue, a5_residue)
    if minimum is None:
        raise Stage1Error("Contact atoms no longer resolve in the source model")
    observed = (
        minimum["first_atom"].label_atom_id,
        minimum["first_atom"].altloc_id,
        minimum["second_atom"].label_atom_id,
        minimum["second_atom"].altloc_id,
    )
    expected = (row["gc_atom_id"], row["gc_altloc_id"], row["a5_atom_id"], row["a5_altloc_id"])
    if observed != expected or abs(minimum["distance"] - row["distance_angstrom"]) > 5e-6:
        raise Stage1Error(f"Contact atom pair or distance does not round-trip: {row}")
    return True


def build_bio_model(residues):
    model = BioModel(0)
    bio_residues = {}
    by_chain = defaultdict(list)
    for residue in residues:
        by_chain[residue.label_asym_id].append(residue)
    serial = 1
    for chain_id in sorted(by_chain):
        chain = BioChain(chain_id)
        model.add(chain)
        for residue_index, residue in enumerate(sorted(by_chain[chain_id], key=residue_sort_key), start=1):
            bio_residue = BioResidue((" ", residue_index, " "), residue.comp_id, "")
            chain.add(bio_residue)
            for atom in sorted(residue.atoms, key=lambda value: (value.label_atom_id, value.altloc_id)):
                bio_atom = BioAtom(
                    atom.label_atom_id,
                    np.asarray(atom.coord, dtype=np.float64),
                    0.0,
                    atom.occupancy if atom.occupancy is not None else 1.0,
                    atom.altloc_id or "",
                    atom.label_atom_id,
                    serial,
                    element=atom.element,
                )
                bio_residue.add(bio_atom)
                serial += 1
            bio_residues[residue.key] = bio_residue
    return model, bio_residues


def residue_sasa(residues, probe_radius=1.4, n_points=100):
    residues = tuple(residue for residue in residues if residue.comp_id.upper() not in WATER_COMPONENTS and residue.atoms)
    if not residues:
        return {}
    model, bio_residues = build_bio_model(residues)
    ShrakeRupley(probe_radius=probe_radius, n_points=n_points).compute(model, level="R")
    return {key: float(residue.sasa) for key, residue in bio_residues.items()}


def sasa_contexts(structure):
    full_residues = tuple(residue for residue in structure.residues if residue.comp_id.upper() not in WATER_COMPONENTS)
    without_glycans = tuple(residue for residue in full_residues if residue.entity_id not in structure.glycan_entity_ids)
    without_a5 = tuple(residue for residue in full_residues if residue.entity_id != structure.a5_entity_id)
    full = residue_sasa(full_residues)
    return {
        "deposited_model": full,
        "without_deposited_glycans": full if len(without_glycans) == len(full_residues) else residue_sasa(without_glycans),
        "without_a5": full if structure.a5_entity_id is None else residue_sasa(without_a5),
    }


def nearest_residue(residue, partners):
    nearest = None
    for partner in partners:
        minimum = minimum_atom_pair(residue, partner)
        if minimum is None:
            continue
        candidate = (minimum["distance"], residue_sort_key(partner), partner, minimum)
        if nearest is None or candidate[:2] < nearest[:2]:
            nearest = candidate
    if nearest is None:
        return None
    distance, _, partner, minimum = nearest
    return {
        **partner.identity(),
        "distance_angstrom": rounded(distance),
        "patch_atom_id": minimum["first_atom"].label_atom_id,
        "partner_atom_id": minimum["second_atom"].label_atom_id,
    }


def connected_components(nodes, edges):
    adjacency = {node: set() for node in nodes}
    for first, second in edges:
        adjacency[first].add(second)
        adjacency[second].add(first)
    components = []
    unseen = set(nodes)
    while unseen:
        start = min(unseen)
        stack = [start]
        unseen.remove(start)
        component = []
        while stack:
            node = stack.pop()
            component.append(node)
            for neighbor in sorted(adjacency[node], reverse=True):
                if neighbor in unseen:
                    unseen.remove(neighbor)
                    stack.append(neighbor)
        components.append(sorted(component))
    return sorted(components, key=lambda component: (-len(component), component))


def residue_contact_graph(residues_by_position, cutoffs=CUTOFFS):
    ordered = {position: residue for position, residue in residues_by_position.items() if residue is not None and residue.atoms}
    minima = {}
    for first, second in combinations(sorted(ordered), 2):
        minimum = minimum_atom_pair(ordered[first], ordered[second])
        if minimum is not None and minimum["distance"] <= max(cutoffs) + 1e-12:
            minima[(first, second)] = minimum["distance"]
    output = {}
    for cutoff in cutoffs:
        edges = sorted(pair for pair, distance in minima.items() if distance <= cutoff + 1e-12)
        if not ordered:
            output[cutoff] = {
                "status": "no_ordered_coordinates",
                "node_count": 0,
                "edge_count": None,
                "component_count": None,
                "largest_component_fraction": None,
                "components": None,
                "edges": None,
            }
            continue
        components = connected_components(sorted(ordered), edges)
        output[cutoff] = {
            "status": "computed",
            "node_count": len(ordered),
            "edge_count": len(edges),
            "component_count": len(components),
            "largest_component_fraction": rounded(len(components[0]) / len(ordered)),
            "components": components,
            "edges": [
                {"gc_positions": list(pair), "minimum_distance_angstrom": rounded(minima[pair])} for pair in edges
            ],
        }
    return output


def external_polymer_contacts(structure, patch_residues, cutoffs=CUTOFFS):
    patch_keys = {residue.key for residue in patch_residues if residue is not None}
    partners = [
        residue
        for residue in structure.residues
        if residue.entity_id in structure.polymer_entity_ids and residue.key not in patch_keys
    ]
    records = []
    for patch_residue in sorted((residue for residue in patch_residues if residue is not None), key=residue_sort_key):
        for partner in partners:
            minimum = minimum_atom_pair(patch_residue, partner)
            if minimum is None or minimum["distance"] > max(cutoffs) + 1e-12:
                continue
            records.append((minimum["distance"], patch_residue, partner))
    output = {}
    for cutoff in cutoffs:
        if not patch_keys:
            missing = {"status": "no_ordered_coordinates", "contact_count": None, "contacts": None}
            output[cutoff] = {
                "same_gc_chain_non_patch": dict(missing),
                "other_polymer_chain": {**missing, "partner_label_asym_ids": None},
            }
            continue
        same_chain = []
        other_chain = []
        for distance, patch_residue, partner in records:
            if distance > cutoff + 1e-12:
                continue
            record = {
                "patch": patch_residue.identity(),
                "partner": partner.identity(),
                "minimum_distance_angstrom": rounded(distance),
            }
            if (
                partner.entity_id == structure.gc_entity_id
                and partner.label_asym_id == patch_residue.label_asym_id
            ):
                same_chain.append(record)
            elif partner.label_asym_id != patch_residue.label_asym_id:
                other_chain.append(record)
        output[cutoff] = {
            "same_gc_chain_non_patch": {"status": "computed", "contact_count": len(same_chain), "contacts": same_chain},
            "other_polymer_chain": {
                "status": "computed",
                "contact_count": len(other_chain),
                "partner_label_asym_ids": sorted({row["partner"]["label_asym_id"] for row in other_chain}),
                "contacts": other_chain,
            },
        }
    return output


def local_backbone_comparison(reference, mobile, positions):
    pairs = []
    missing = []
    for position in positions:
        first = reference.get(position)
        second = mobile.get(position)
        if first is None or second is None:
            missing.append(position)
            continue
        residue_pairs = []
        for atom_id in BACKBONE_ATOMS:
            first_atom = first.atom(atom_id)
            second_atom = second.atom(atom_id)
            if first_atom is not None and second_atom is not None:
                residue_pairs.append((atom_id, first_atom, second_atom))
        if residue_pairs:
            pairs.append((position, residue_pairs))
        else:
            missing.append(position)
    atom_pairs = [(position, atom_id, first, second) for position, residue_pairs in pairs for atom_id, first, second in residue_pairs]
    base = {
        "status": "computed",
        "method": "patch-local Kabsch/SVD superposition of shared N,CA,C,O atoms; mobile fitted to reference",
        "whole_protein_superposition": False,
        "reference_atom_count": len(atom_pairs),
        "paired_residue_count": len(pairs),
        "positions_without_shared_backbone": missing,
        "atom_pairs": [{"gc_position": position, "atom_id": atom_id} for position, atom_id, _, _ in atom_pairs],
    }
    if len(atom_pairs) < 3:
        return {**base, "status": "insufficient_coordinates", "rmsd_angstrom": None, "per_residue": None}
    fixed = np.asarray([first.coord for _, _, first, _ in atom_pairs], dtype=np.float64)
    moving = np.asarray([second.coord for _, _, _, second in atom_pairs], dtype=np.float64)
    fixed_center = fixed.mean(axis=0)
    moving_center = moving.mean(axis=0)
    fixed_zero = fixed - fixed_center
    moving_zero = moving - moving_center
    left, singular_values, right = np.linalg.svd(moving_zero.T @ fixed_zero)
    if np.linalg.matrix_rank(moving_zero) < 2 or np.linalg.matrix_rank(fixed_zero) < 2:
        return {
            **base,
            "status": "degenerate_collinear_coordinates",
            "singular_values": [rounded(value) for value in singular_values],
            "rmsd_angstrom": None,
            "per_residue": None,
        }
    rotation = left @ right
    if np.linalg.det(rotation) < 0:
        left[:, -1] *= -1
        rotation = left @ right
    fitted = moving_zero @ rotation + fixed_center
    displacements = fitted - fixed
    per_residue = []
    offset = 0
    for position, residue_pairs in pairs:
        count = len(residue_pairs)
        residue_displacements = displacements[offset : offset + count]
        per_residue.append(
            {
                "gc_position": position,
                "paired_atom_count": count,
                "rmsd_angstrom": rounded(np.sqrt(np.mean(np.sum(residue_displacements ** 2, axis=1)))),
            }
        )
        offset += count
    return {
        **base,
        "singular_values": [rounded(value) for value in singular_values],
        "rmsd_angstrom": rounded(np.sqrt(np.mean(np.sum(displacements ** 2, axis=1)))),
        "per_residue": per_residue,
    }
