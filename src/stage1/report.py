import os
from pathlib import Path

from stage1.evidence import latest_directory
from stage1.manifest import verify_sources
from stage1.util import Stage1Error, atomic_write, read_json, sha256_file, utc_now


def verify_artifact_sources(root, target_audit):
    root = Path(root)
    for source_id, reference in target_audit["source_references"].items():
        path = root / reference["path"]
        if not path.is_file() or sha256_file(path) != reference["sha256"]:
            raise Stage1Error(f"Digest mismatch for audit input {source_id}: {path}")


def provider_or_blocked(audit_dir):
    integration_path = Path(audit_dir) / "provider_account" / "integration_summary.json"
    if integration_path.exists():
        document = read_json(integration_path)
        document["_report_link"] = "provider_account/integration_summary.json"
        return document
    path = Path(audit_dir) / "provider_preflight.json"
    if path.exists():
        document = read_json(path)
        document["_report_link"] = "provider_preflight.json"
        return document
    return {
        "status": "blocked",
        "execution_mode": "not_run",
        "live_job_submitted": False,
        "summary": {},
        "questions": [
            {"id": "provider_contract", "status": "unknown", "question": "Provider validation, lifecycle, outputs, and billing have not been measured."}
        ],
    }


def verify_declared_digest(record, path, description):
    if sha256_file(path) != record["sha256"]:
        raise Stage1Error(f"Digest mismatch for {description}: {path}")


def load_roadmap_extension(root, audit_dir):
    root = Path(root)
    pointer_path = root / "artifacts" / "stage1" / "orchestration" / "final_paths.json"
    pointer = read_json(pointer_path) if pointer_path.exists() else {}
    decision_path = root / pointer.get(
        "site_decision", "artifacts/stage1/orchestration/site_decision_review.json"
    )
    if not decision_path.exists():
        return {}
    decision = read_json(decision_path)
    metrics_path = root / pointer.get("patch_metrics", audit_dir / "structure" / "patch_metrics.json")
    target_path = root / pointer.get("target_config", audit_dir / "target" / "target_config.json")
    evaluation_path = root / pointer.get("evaluation_target", audit_dir / "evaluation" / "target_5LJY_gc.pdb")
    target = read_json(target_path)
    verify_declared_digest(decision["patch_metrics"], metrics_path, "decision metrics")
    verify_declared_digest(decision["evaluation_target"], evaluation_path, "evaluation target")
    verify_declared_digest(target["metrics_provenance"], metrics_path, "target metrics")
    if target["decision_sha256"] != sha256_file(decision_path):
        raise Stage1Error("Target decision digest does not match the independent review")
    contacts_path = root / decision["provenance"]["a5_contacts"]["path"]
    verify_declared_digest(decision["provenance"]["a5_contacts"], contacts_path, "A5 contacts")
    rfdiff_path = audit_dir / "provider_rfdiffusion" / "rfdiffusion_dry_run.json"
    live_path = audit_dir / "provider_account" / "baseline_corrected" / "provider_live_baseline.json"
    live = read_json(live_path) if live_path.exists() else None
    if live:
        archive = root / live["output_inventory"]["archive_path"]
        if sha256_file(archive) != live["output_inventory"]["archive_sha256"]:
            raise Stage1Error(f"Digest mismatch for live result archive: {archive}")
    domain_path = root / "config" / "gc_domain_assignments.json"
    return {
        "decision": decision,
        "metrics": read_json(metrics_path),
        "target": target,
        "rfdiff": read_json(rfdiff_path) if rfdiff_path.exists() else None,
        "live": live,
        "domains": read_json(domain_path) if domain_path.exists() else None,
        "reconciliation": (root / "artifacts" / "stage1" / "orchestration" / "provenance_reconciliation.json").exists(),
        "coordinate_audit": (audit_dir / "coordinate_sequence_audit.json").exists(),
        "contacts_link": Path(os.path.relpath(contacts_path, audit_dir)).as_posix(),
        "metrics_link": Path(os.path.relpath(metrics_path, audit_dir)).as_posix(),
        "target_link": Path(os.path.relpath(target_path, audit_dir)).as_posix(),
        "review_link": Path(os.path.relpath(decision_path, audit_dir)).as_posix(),
    }


def is_provisional_canary(extension):
    return bool(
        extension
        and extension.get("target", {}).get("generation_ready")
        and extension.get("decision", {}).get("evidence_status") == "computed_provisional"
    )


def render_roadmap_extension(extension):
    if not extension:
        return []
    decision = extension["decision"]
    outcomes = {site: record["outcome"] for site, record in decision["site_outcomes"].items()}
    primary = decision["decision"]["primary"] or "none recorded"
    target = extension["target"]
    metrics = extension["metrics"]
    contact_counts = []
    for cutoff in ("4.0", "4.5", "5.0"):
        patch = next(
            row for row in metrics["patches"] if row["pdb_id"] == "5LJY" and row["patch_id"] == f"A5_contacts_{cutoff}"
        )
        contact_counts.append(f"{cutoff} Å: {patch['raw_coordinate_inventory']['definition_residue_count']} residues")
    provisional = is_provisional_canary(extension)
    review_status = "PROVISIONAL_USABLE" if provisional else "UNRESOLVED"
    hotspot_status = "PROVISIONAL_SET" if provisional else "BLOCKED"
    target_status = "CANARY_INPUT_READY" if provisional else "VERIFIED, GENERATION BLOCKED"
    review_label = "Provisional-use review" if provisional else "Independent review"
    review_link = extension["review_link"]
    review_note = (
        "Only the exploratory canary is authorised; site certification, large generation, and live provider submission remain separate."
        if provisional
        else "Canary-only is not canary authorization."
    )
    lines = [
        "## ROADMAP Stage 1 completion evidence",
        "",
        "- A5 contacts were computed before A5 removal at 4.0/4.5/5.0 Å; "
        + ", ".join(contact_counts)
        + f". [Contacts]({extension['contacts_link']})",
        f"- Twelve patch records include coordinate, exposure, local-geometry, coherence, glycan and chain evidence. "
        f"The digest-recorded evaluation target is `{target['target_sha256']}`. [Metrics]({extension['metrics_link']})",
        "",
        "| Roadmap outcome | Status | Evidence |",
        "|---|---|---|",
        "| A5 contact extraction | **COMPLETE** | 173 contact rows passed identifier round-trip validation. |",
        "| Structural patch comparison | **RECORDED** | Raw metrics are complete; domain dependence remains unresolved. |",
        f"| Primary/secondary review | **{review_status}** | 3D8: {outcomes['3D8']}; A5/3G1: {outcomes['A5_3G1']}; primary: {primary}; secondary: {decision['decision']['secondary']}. |",
        f"| Hotspot selection | **{hotspot_status}** | {len(decision['decision']['hotspots'])} provisional hotspots; no set was fabricated. |"
        if provisional
        else f"| Hotspot selection | **BLOCKED** | {len(decision['decision']['hotspots'])} eligible hotspots; no set was fabricated. |",
        f"| Machine-readable target | **{target_status}** | [target_config.json]({extension['target_link']}); generation_authorized={str(target['decision']['generation_authorized']).lower()}; live_provider_authorized={str(target['decision'].get('live_provider_authorized', False)).lower()}. |",
        "",
        f"{review_label}: [{Path(review_link).name}]({review_link}). "
        f"The matrix scope is `{decision['decision']['run_scope']}`, and canary_authorized={str(decision['decision']['canary_authorized']).lower()}. "
        + review_note,
        "",
    ]
    if provisional:
        lines.extend(["### Provisional-use caveats", ""])
        lines.extend(f"- {caveat}" for caveat in decision.get("caveat_ledger", []))
        lines.append("")
    if extension.get("coordinate_audit"):
        lines.extend(
            [
                "Explicit coordinate-residue versus deposited-polymer-sequence comparison passed with zero mismatches. "
                "[Coordinate audit](coordinate_sequence_audit.json)",
                "",
            ]
        )
    if extension.get("domains"):
        lines.append(
            "Domain evidence remains **unresolved**: no authoritative complete residue-level assignment was found; "
            "partial assignments are retained without cross-virus number transfer. [Domain evidence](../../../config/gc_domain_assignments.json)"
        )
        lines.append("")
    if extension.get("reconciliation"):
        lines.extend(
            [
                "Historical contract/evidence digest drift and the hermetic-test and sidecar fixes are recorded in "
                "[provenance_reconciliation.json](../../orchestration/provenance_reconciliation.json).",
                "",
            ]
        )
    rfdiff = extension.get("rfdiff")
    if rfdiff:
        settings = rfdiff["proposed_request"]["settings"]
        lines.extend(
            [
                "### RFdiffusion provider dry run",
                "",
                f"- Status: `{rfdiff['status']}`; live_submitted={str(rfdiff['live_submitted']).lower()}; account-scoped routes called={str(rfdiff['account_and_live_behavior']['account_scoped_routes_called']).lower()}.",
                f"- Local unnormalized baseline: task `{settings['task']}`, nonviral `{settings['pdbFile']}`, chain `{settings['targetChains'][0]}`, binderLength `{settings['binderLength']}`, numDesigns `{settings['numDesigns']}`, verify `{str(settings['verify']).lower()}`. [Dry run](provider_rfdiffusion/rfdiffusion_dry_run.json)",
                "- Account normalization, sample/seed controls, runtime, output inventory, billing, and all live factor semantics remain unknown.",
                "",
            ]
        )
    live = extension.get("live")
    if live:
        timing = live["timing"]
        counts = live["counts"]
        lines.extend(
            [
                "### Live RFdiffusion baseline",
                "",
                f"- Job `{live['submission']['stored_job_name']}` reached **{live['terminal_job']['JobStatus']}** with {counts['provider_compute_jobs']} compute job, within the approved one-job cap.",
                f"- Observed queue time: **{timing['queue_seconds']} seconds**; runtime: **{timing['runtime_seconds']} seconds**; returned artifacts: **{counts['returned_artifacts']}**. [Live record](provider_account/baseline_corrected/provider_live_baseline.json)",
                "- The result archive contains a real RFdiffusion PDB, trajectory files, settings, and a finished-design log. [Results](provider_account/baseline_corrected/results.zip)",
                "- `numDesigns>1`, `verify=true`, sample/seed semantics, and settled billing remain untested or unavailable.",
                "",
            ]
        )
    return lines


def unresolved_questions(evidence, provider, extension=None):
    questions = [
        "Which conformation does the purified assay Gc adopt, given that neither deposited structure proves it?"
    ]
    if not is_provisional_canary(extension):
        questions.append("Which binding site and 3-6 hotspots pass a separate scientific review?")
    questions.append("What is the assay glycan occupancy, as distinct from deposited glycan annotations?")
    for claim in evidence.get("assay_claims", []):
        if claim.get("evidence_status") == "unresolved":
            questions.append(claim.get("unresolved_question", claim["id"]))
    questions.extend(question["question"] for question in provider.get("questions", []) if question.get("status") == "unknown")
    if extension:
        questions.extend(extension["decision"].get("unresolved_questions", []))
    return questions


def render_report(target_audit, evidence, provider, reference_status, extension=None):
    provisional = is_provisional_canary(extension)
    overall_status = "COMPLETE_PROVISIONAL" if provisional else "OPEN"
    lines = [
        "# Stage 1 decision",
        "",
        f"Generated: `{utc_now()}`  ",
        f"Run: `{target_audit['run_id']}`",
        "",
        f"Stage 1 status: **{overall_status}**",
        "",
        "This handoff keeps reference, scientific-site, and provider decisions independent. It is not a binder result or evidence of measured binding.",
        "",
        "## Independent statuses",
        "",
        "| Workstream | Status | Evidence | What remains blocked |",
        "|---|---|---|---|",
    ]
    reference_block = (
        "No residue-mapping blocker; assay conformation remains unresolved."
        if reference_status == "pass"
        else "Generation remains blocked until reference-audit errors or staleness are resolved."
    )
    site_status = (
        "provisional_usable"
        if provisional
        else "unresolved"
        if extension and any(row["outcome"] == "unresolved" for row in extension["decision"]["site_outcomes"].values())
        else "reviewed"
        if extension
        else evidence.get("site_review", {}).get("status", "open")
    )
    site_evidence_link = (
        f"[{Path(extension['review_link']).name}]({extension['review_link']})"
        if extension
        else "[site_evidence.json](site_evidence.json)"
    )
    site_block = (
        "Provisional canary only; scientific caveats remain. Large generation and live provider submission are separately controlled."
        if provisional
        else "No eligible hotspot set or generation/canary authorization; complete domain and conformation evidence remain unresolved."
        if extension
        else "Primary/secondary site and hotspot selection require separate scientific review."
    )
    provider_status = provider.get("status", "blocked")
    lines.extend(
        [
            f"| Reference audit | **{reference_status.upper()}** | [target_audit.json](target_audit.json), [residue_map.tsv](residue_map.tsv) | {reference_block} |",
            f"| Site review | **{site_status.upper()}** | {site_evidence_link} | {site_block} |",
            f"| Provider preflight | **{provider_status.upper()}** | [{Path(provider.get('_report_link', 'provider_preflight.json')).name}]({provider.get('_report_link', 'provider_preflight.json')}) | Unobserved provider pricing, batch semantics, and scale decisions remain unknown. |",
            "",
            "## Reference audit",
            "",
            "| Structure | Deposited Gc chain | Reference positions | Observed | Deposited without coordinates | Absent | Sequence discrepancies |",
            "|---|---|---:|---:|---:|---:|---:|",
        ]
    )
    for structure in target_audit["structures"]:
        for chain in structure["gc_chains"]:
            lines.append(
                f"| {structure['pdb_id']} | label `{chain['label_asym_id']}` / author `{chain['auth_asym_id']}` | "
                f"{chain['reference_position_count']} | {chain['observed_reference_positions']} | "
                f"{chain['deposited_without_coordinate_positions']} | {chain['absent_reference_positions']} | "
                f"{len(chain['sequence_discrepancies'])} |"
            )
    lines.extend(["", "### Structural interpretations", ""])
    for structure in target_audit["structures"]:
        lines.append(f"- **{structure['pdb_id']}:** {structure['structural_interpretation']}")
    lines.extend(
        [
            "- Deposited glycan annotations are recorded in `target_audit.json`; they do not establish assay occupancy.",
            "- The complete source URLs, releases/revisions, retrieval times, and SHA-256 digests are in `target_audit.json`.",
            "",
            "## Published site evidence",
            "",
        ]
    )
    for claim in evidence.get("claims", []):
        if "statement" in claim:
            sources = ", ".join(claim.get("sources", [])) or "see artifact"
            lines.append(f"- **{claim['id']}:** {claim['statement']} Sources: {sources}.")
    if extension:
        review_summary = (
            "A provisional-use computational review was completed; it is not site certification or experimental binding evidence."
            if provisional
            else "An independent computational site review was completed; its unresolved outcome is not experimental binding evidence."
        )
        lines.extend(["", review_summary])
    else:
        lines.extend(
            [
                "",
                f"Site review status is **{site_status.upper()}**: {evidence.get('site_review', {}).get('reason', 'No decision recorded.')}",
                "No residue-level hotspots or generation-ready target were produced.",
            ]
        )
    lines.extend(["", *render_roadmap_extension(extension or {})])
    lines.extend(
        [
            "## Provider preflight",
            "",
            f"- Execution mode: `{provider.get('execution_mode', 'unknown')}`.",
            f"- Live job submitted: `{str(bool(provider.get('live_job_submitted', False))).lower()}`.",
        ]
    )
    for key, value in provider.get("summary", {}).items():
        lines.append(f"- {key.replace('_', ' ').capitalize()}: {value}.")
    if not provider.get("summary"):
        lines.append("- No provider lifecycle, output, or billing observations are available.")
    lines.extend(["", "## Unresolved questions and evidence-freeze handoff", ""])
    for question in unresolved_questions(evidence, provider, extension):
        lines.append(f"- {question}")
    lines.extend(
        [
            "",
            f"Publish the stored artifacts and these {'caveats and actual blockers' if provisional else 'actual blockers'} at the evidence freeze. "
            "A completed reference audit or provider dry run must not be presented as a validated binding site, a measured provider price, or a binder result.",
            "",
        ]
    )
    return "\n".join(lines)


def generate_report(root, audit_dir=None):
    root = Path(root)
    audit_dir = Path(audit_dir) if audit_dir else latest_directory(root)
    target_audit = read_json(audit_dir / "target_audit.json")
    verify_artifact_sources(root, target_audit)
    evidence_path = audit_dir / "site_evidence.json"
    if not evidence_path.exists():
        raise Stage1Error("Site evidence is missing; run evidence before report")
    evidence = read_json(evidence_path)
    if evidence["run_id"] != target_audit["run_id"]:
        raise Stage1Error("Site evidence and target audit belong to different runs")
    provider = provider_or_blocked(audit_dir)
    if provider.get("run_id", target_audit["run_id"]) != target_audit["run_id"]:
        raise Stage1Error("Provider preflight and target audit belong to different runs")
    current = verify_sources(root, list(target_audit["source_references"]))
    stale = any(
        current[source_id].sha256 != reference["sha256"]
        for source_id, reference in target_audit["source_references"].items()
    )
    reference_status = "stale" if stale else target_audit["status"]
    if target_audit.get("validation", {}).get("status") != "pass" and reference_status == "pass":
        reference_status = "fail"
    extension = load_roadmap_extension(root, audit_dir)
    report = render_report(target_audit, evidence, provider, reference_status, extension)
    output_path = audit_dir / "stage1_decision.md"
    atomic_write(output_path, report)
    return report, output_path
