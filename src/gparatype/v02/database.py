"""GparatypeDB loader and validator (v0.2)."""

from __future__ import annotations

import csv
import hashlib
import json
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any


@dataclass
class SerovarRecord:
    serovar: int
    strain: str
    aliases: str
    special_case: str
    evidence_mode: str
    readiness: str


@dataclass
class ComponentRecord:
    component_id: str
    serovar: int
    reference_strain: str
    gene_name: str
    aliases: str
    accession: str
    gene_order: int
    orientation: str
    sequence_length: int
    upstream_neighbor: str
    downstream_neighbor: str
    source_publication: str
    doi: str
    local_fasta: str
    sequence_sha256: str
    notes: str = ""


@dataclass
class DiagnosticTarget:
    serovar: int
    gene: str
    accession: str
    aliases: str
    source: str
    notes: str = ""


@dataclass
class SpecialCase:
    case_id: str
    serovars: list[int]
    description: str
    rule: str


@dataclass
class GparatypeDatabase:
    path: Path
    version: str
    checksum_manifest_sha256: str
    serovars: dict[int, SerovarRecord] = field(default_factory=dict)
    components: list[ComponentRecord] = field(default_factory=list)
    components_by_accession: dict[str, ComponentRecord] = field(default_factory=dict)
    components_by_serovar: dict[int, list[ComponentRecord]] = field(default_factory=dict)
    architectures_long: list[dict[str, str]] = field(default_factory=list)
    gene_aliases: list[dict[str, str]] = field(default_factory=list)
    diagnostic_targets: dict[int, DiagnosticTarget] = field(default_factory=dict)
    special_cases: list[SpecialCase] = field(default_factory=list)
    provenance: dict[str, Any] = field(default_factory=dict)
    fasta_path: Path | None = None
    modes: dict[int, dict[str, str]] = field(default_factory=dict)
    result_states: list[dict[str, str]] = field(default_factory=list)
    physical_architecture: dict[str, dict[str, str]] = field(default_factory=dict)
    reference_assembly_selection: list[dict[str, str]] = field(default_factory=list)

    def architecture_for(self, serovar: int) -> list[ComponentRecord]:
        return sorted(
            self.components_by_serovar.get(serovar, []),
            key=lambda c: c.gene_order,
        )


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_tsv(path: Path) -> list[dict[str, str]]:
    with path.open("r", encoding="utf-8", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))



def _parse_physical_coordinate(value: str) -> int:
    from decimal import Decimal, InvalidOperation

    try:
        number = Decimal(value)
    except (InvalidOperation, ValueError, TypeError):
        raise ValueError(
            f"Invalid coordinate: {value!r}"
        ) from None

    if not number.is_finite():
        raise ValueError("Non-finite coordinate")

    if number != number.to_integral_value():
        raise ValueError("Fractional coordinate")

    if number < 1:
        raise ValueError("Non-positive coordinate")

    return int(number)


def _resolve_database_version(root, version):
    freeze_file = root / "VERSION_FREEZE.txt"

    if freeze_file.is_file():

        lines = freeze_file.read_text().splitlines()
        freeze_version = lines[0].strip() if lines else ""

        if (
            version == "GparatypeDB-2026.1-dev"
            and freeze_version == "GparatypeDB-2026.1-freeze"
        ):
            return freeze_version

    return version


def validate_database(path: Path | str) -> list[str]:
    """Validate GparatypeDB directory. Return empty list if OK."""
    root = Path(path)
    errors: list[str] = []
    required = [
        "VERSION.txt",
        "db_manifest.tsv",
        "canonical_serovars.tsv",
        "howell_cds_components.tsv",
        "howell_cds_all.fasta",
        "canonical_architectures_long.tsv",
        "gene_aliases.tsv",
        "diagnostic_targets.tsv",
        "special_cases.tsv",
        "provenance.json",
        "checksums.sha256",
        "serovar_evidence_modes.tsv",
        "result_state_specification.tsv",
    ]
    for name in required:
        if not (root / name).is_file():
            errors.append(f"missing_required_file:{name}")

    if errors:
        return errors

    version = (root / "VERSION.txt").read_text(encoding="utf-8").strip()
    version = _resolve_database_version(root, version)

    accepted_versions = {
        "GparatypeDB-2026.1-dev",
        "GparatypeDB-2026.1-freeze",
        "GparatypeDB-2026.2",
    }
    if version not in accepted_versions:
        errors.append(f"unexpected_db_version:{version}")

    serovars = _read_tsv(root / "canonical_serovars.tsv")
    if len(serovars) != 15:
        errors.append(f"canonical_serovars_count:{len(serovars)}!=15")
    sero_ids = sorted(int(r["serovar"]) for r in serovars)
    if sero_ids != list(range(1, 16)):
        errors.append(f"canonical_serovar_ids:{sero_ids}")

    comps = _read_tsv(root / "howell_cds_components.tsv")
    if len(comps) != 253:
        errors.append(f"howell_cds_components_count:{len(comps)}!=253")

    ids = [r["component_id"] for r in comps]
    if len(ids) != len(set(ids)):
        errors.append("duplicate_component_ids")

    accessions = [r["accession"] for r in comps]
    if len(accessions) != len(set(accessions)):
        errors.append("duplicate_component_accessions")

    for r in comps:
        if not r.get("accession"):
            errors.append(f"missing_accession:{r.get('component_id')}")
        if not r.get("sequence_sha256"):
            errors.append(f"missing_sequence_checksum:{r.get('component_id')}")
        if not r.get("source_publication") and not r.get("doi"):
            errors.append(f"missing_provenance:{r.get('component_id')}")

    # gene-order / adjacency internal validity
    by_sero: dict[int, list[dict[str, str]]] = {}
    for r in comps:
        by_sero.setdefault(int(r["serovar"]), []).append(r)
    for s, rows in by_sero.items():
        rows_sorted = sorted(rows, key=lambda x: int(x["gene_order"]))
        orders = [int(x["gene_order"]) for x in rows_sorted]
        if orders != list(range(1, len(orders) + 1)):
            errors.append(f"gene_order_gap_serovar_{s}:{orders}")
        for i, row in enumerate(rows_sorted):
            up = (row.get("upstream_neighbor") or "").strip()
            down = (row.get("downstream_neighbor") or "").strip()
            if i > 0 and up and up not in ("", "NONE"):
                prev = rows_sorted[i - 1]["gene_name"]
                if up != prev:
                    errors.append(
                        f"upstream_mismatch_s{s}_{row['accession']}:expected_{prev}_got_{up}"
                    )
            if i < len(rows_sorted) - 1 and down and down not in ("", "NONE"):
                nxt = rows_sorted[i + 1]["gene_name"]
                if down != nxt:
                    errors.append(
                        f"downstream_mismatch_s{s}_{row['accession']}:expected_{nxt}_got_{down}"
                    )

    special = _read_tsv(root / "special_cases.tsv")
    linked = False
    for row in special:
        if row.get("case_id") == "SPECIAL_CASE_5_12":
            seros = {int(x) for x in row.get("serovars", "").replace(";", ",").split(",") if x.strip()}
            if seros == {5, 12}:
                linked = True
    if not linked:
        errors.append("special_case_5_12_not_linked")

    # fasta count
    fasta = root / "howell_cds_all.fasta"
    n_seq = sum(1 for line in fasta.read_text(encoding="utf-8").splitlines() if line.startswith(">"))
    if n_seq != 253:
        errors.append(f"fasta_sequence_count:{n_seq}!=253")

    # checksums file present and covers key files
    chk = (root / "checksums.sha256").read_text(encoding="utf-8")
    if "howell_cds_all.fasta" not in chk or "howell_cds_components.tsv" not in chk:
        errors.append("checksums_incomplete")

    # verify listed checksums
    for line in chk.splitlines():
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        parts = line.split()
        if len(parts) < 2:
            continue
        digest, rel = parts[0], parts[-1]
        fp = root / rel
        if not fp.is_file():
            errors.append(f"checksum_missing_file:{rel}")
            continue
        got = _sha256_file(fp)
        if got != digest:
            errors.append(f"checksum_mismatch:{rel}")

    if version == "GparatypeDB-2026.2":

        evidence_files = [
            "reference_physical_architecture.tsv",
            "reference_assembly_selection.tsv",
            "reference_curation_manifest.tsv",
            "reference_correction_history.tsv",
            "reference_limitations.json",
        ]

        checksum_names = {
            line.split()[-1]
            for line in chk.splitlines()
            if line.strip()
            and not line.startswith("#")
            and len(line.split()) >= 2
        }

        for name in evidence_files:
            if not (root / name).is_file():
                errors.append(
                    f"missing_physical_evidence_file:{name}"
                )
            elif name not in checksum_names:
                errors.append(
                    f"physical_evidence_checksum_missing:{name}"
                )

        physical_path = (
            root / "reference_physical_architecture.tsv"
        )

        if physical_path.is_file():

            rows = _read_tsv(physical_path)

            required_fields = {
                "accession",
                "component_id",
                "serovar",
                "final_evidence_class",
                "genomic_start",
                "genomic_end",
                "genomic_strand",
                "proposed_physical_orientation",
                "nested_CDS",
                "parent_accession",
                "proposed_gene_order",
            }

            if not rows or not required_fields.issubset(
                rows[0]
            ):
                errors.append(
                    "physical_evidence_schema_invalid"
                )

            else:
                physical_ids = [
                    r["accession"] for r in rows
                ]

                if len(rows) != 253:
                    errors.append(
                        "physical_evidence_count_invalid"
                    )

                if len(set(physical_ids)) != len(rows):
                    errors.append(
                        "duplicate_physical_accessions"
                    )

                if set(physical_ids) != set(accessions):
                    errors.append(
                        "physical_accession_inventory_mismatch"
                    )

                component_lookup = {
                    r["accession"]: r for r in comps
                }

                physical_lookup = {
                    r["accession"]: r for r in rows
                }

                mapped_count = 0
                nested_count = 0
                reverse_count = 0

                for row in rows:

                    acc = row["accession"]
                    component = component_lookup.get(acc)

                    if component is None:
                        continue

                    if row["component_id"] != component["component_id"]:
                        errors.append(
                            f"physical_component_id_mismatch:{acc}"
                        )

                    if row["serovar"] != component["serovar"]:
                        errors.append(
                            f"physical_serovar_mismatch:{acc}"
                        )

                    if row["proposed_gene_order"] != component["gene_order"]:
                        errors.append(
                            f"physical_gene_order_mismatch:{acc}"
                        )

                    orientation = row[
                        "proposed_physical_orientation"
                    ]

                    if orientation == "-":
                        reverse_count += 1

                    if row["genomic_start"].strip():

                        mapped_count += 1

                        try:
                            lo = _parse_physical_coordinate(row["genomic_start"])
                            hi = _parse_physical_coordinate(row["genomic_end"])

                            if lo < 1 or hi < lo:
                                raise ValueError

                        except (ValueError, TypeError):
                            errors.append(
                                f"invalid_physical_coordinates:{acc}"
                            )

                        if row["genomic_strand"] not in {
                            "+", "-"
                        }:
                            errors.append(
                                f"invalid_genomic_strand:{acc}"
                            )

                        if orientation not in {"+", "-"}:
                            errors.append(
                                f"invalid_relative_orientation:{acc}"
                            )

                    else:

                        if orientation != "UNVERIFIED":
                            errors.append(
                                f"unsupported_physical_orientation:{acc}"
                            )

                    if row["nested_CDS"].lower() == "true":

                        nested_count += 1

                        parent = physical_lookup.get(
                            row["parent_accession"]
                        )

                        if parent is None:
                            errors.append(
                                f"missing_nested_parent:{acc}"
                            )
                        else:
                            try:
                                valid_parent = (
                                    parent["accession"] != acc
                                    and parent["serovar"] == row["serovar"]
                                    and parent.get("contig") == row.get("contig")
                                    and _parse_physical_coordinate(parent["genomic_start"])
                                        <= _parse_physical_coordinate(row["genomic_start"])
                                    and _parse_physical_coordinate(parent["genomic_end"])
                                        >= _parse_physical_coordinate(row["genomic_end"])
                                )
                            except (ValueError, TypeError):
                                valid_parent = False

                            if not valid_parent:
                                errors.append(
                                    f"invalid_nested_parent:{acc}"
                                )

                if mapped_count != 137:
                    errors.append(
                        f"physical_mapped_count:{mapped_count}!=137"
                    )

                if nested_count != 2:
                    errors.append(
                        f"nested_CDS_count:{nested_count}!=2"
                    )

                if reverse_count != 3:
                    errors.append(
                        f"relative_reverse_count:{reverse_count}!=3"
                    )

        selection_path = (
            root / "reference_assembly_selection.tsv"
        )

        if selection_path.is_file():
            selection = _read_tsv(selection_path)

            if len(selection) != 8:
                errors.append(
                    "primary_assembly_selection_count_invalid"
                )

    return errors


def load_database(path: Path | str | None = None) -> GparatypeDatabase:
    from gparatype.utils import project_root

    if path is None:
        path = default_database_path()
    root = Path(path)
    errs = validate_database(root)
    if errs:
        raise ValueError(f"GparatypeDB validation failed: {errs}")

    version = (root / "VERSION.txt").read_text(encoding="utf-8").strip()
    version = _resolve_database_version(root, version)

    checksum_of_manifest = _sha256_file(root / "checksums.sha256")

    db = GparatypeDatabase(
        path=root,
        version=version,
        checksum_manifest_sha256=checksum_of_manifest,
        fasta_path=root / "howell_cds_all.fasta",
    )

    for row in _read_tsv(root / "canonical_serovars.tsv"):
        s = int(row["serovar"])
        db.serovars[s] = SerovarRecord(
            serovar=s,
            strain=row.get("strain", ""),
            aliases=row.get("aliases", ""),
            special_case=row.get("special_case", ""),
            evidence_mode=row.get("evidence_mode", ""),
            readiness=row.get("readiness", ""),
        )

    for row in _read_tsv(root / "howell_cds_components.tsv"):
        rec = ComponentRecord(
            component_id=row["component_id"],
            serovar=int(row["serovar"]),
            reference_strain=row.get("reference_strain", ""),
            gene_name=row["gene_name"],
            aliases=row.get("aliases", ""),
            accession=row["accession"],
            gene_order=int(row["gene_order"]),
            orientation=row.get("orientation", ""),
            sequence_length=int(row.get("sequence_length") or 0),
            upstream_neighbor=row.get("upstream_neighbor", ""),
            downstream_neighbor=row.get("downstream_neighbor", ""),
            source_publication=row.get("source_publication", ""),
            doi=row.get("doi", ""),
            local_fasta=row.get("local_fasta", ""),
            sequence_sha256=row.get("sequence_sha256", ""),
            notes=row.get("notes", ""),
        )
        db.components.append(rec)
        db.components_by_accession[rec.accession] = rec
        db.components_by_serovar.setdefault(rec.serovar, []).append(rec)

    db.architectures_long = _read_tsv(root / "canonical_architectures_long.tsv")
    db.gene_aliases = _read_tsv(root / "gene_aliases.tsv")

    for row in _read_tsv(root / "diagnostic_targets.tsv"):
        s = int(row["serovar"])
        db.diagnostic_targets[s] = DiagnosticTarget(
            serovar=s,
            gene=row["gene"],
            accession=row["accession"],
            aliases=row.get("aliases", ""),
            source=row.get("source", ""),
            notes=row.get("notes", ""),
        )

    for row in _read_tsv(root / "special_cases.tsv"):
        seros = [
            int(x.strip())
            for x in row.get("serovars", "").replace(";", ",").split(",")
            if x.strip()
        ]
        db.special_cases.append(
            SpecialCase(
                case_id=row["case_id"],
                serovars=seros,
                description=row.get("description", ""),
                rule=row.get("rule", ""),
            )
        )

    for row in _read_tsv(root / "serovar_evidence_modes.tsv"):
        s = int(row["serovar"])
        db.modes[s] = row

    db.result_states = _read_tsv(root / "result_state_specification.tsv")
    db.provenance = json.loads((root / "provenance.json").read_text(encoding="utf-8"))
    if version == "GparatypeDB-2026.2":

        db.physical_architecture = {
            row["accession"]: row
            for row in _read_tsv(
                root / "reference_physical_architecture.tsv"
            )
        }

        db.reference_assembly_selection = _read_tsv(
            root / "reference_assembly_selection.tsv"
        )

    return db


def _package_bundled_database_path() -> Path:
    """GparatypeDB directory shipped inside the installed gparatype package."""
    return Path(__file__).resolve().parent.parent / "data" / "GparatypeDB-2026.2"


def default_database_path() -> Path:
    from gparatype.utils import project_root

    bundled = _package_bundled_database_path()
    if bundled.is_dir() and (bundled / "checksums.sha256").is_file():
        return bundled

    return project_root() / "data" / "gparatype_db" / "GparatypeDB-2026.2"
