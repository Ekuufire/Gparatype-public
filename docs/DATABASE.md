# GparatypeDB (public release)

## Bundled database

| Item | Value |
|---|---|
| Repository directory | `data/gparatype_db/GparatypeDB-2026.2/` |
| Package directory (pip install) | `gparatype/data/GparatypeDB-2026.2/` inside site-packages |
| Freeze label | `GparatypeDB-2026.2` (see `VERSION.txt`) |
| Scientific content identity | Byte-identical copies at both locations |
| `VERSION.txt` label | `GparatypeDB-2026.2` |
| Default in public code | `default_database_path()` → package copy if present, else repository copy |

## Contents

| File | Role |
|---|---|
| `howell_cds_all.fasta` | 253 Howell CDS reference sequences |
| `howell_cds_components.tsv` | Component metadata (gene order, neighbors, checksums) |
| `canonical_serovars.tsv` | 15 canonical serovar records |
| `canonical_architectures_long.tsv` | Long-form architecture table |
| `diagnostic_targets.tsv` | Per-serovar diagnostic gene / accession |
| `serovar_evidence_modes.tsv` | Hybrid-engine evidence mode per serovar |
| `special_cases.tsv` | Special rules (e.g. combined 5/12) |
| `gene_aliases.tsv` | Gene alias table |
| `result_state_specification.tsv` | v0.2 result state definitions |
| `provenance.json` | Source publication / DOI metadata for components |
| `db_manifest.tsv` | File inventory with SHA256 hashes |
| `checksums.sha256` | Checksum manifest (see below) |
| `FREEZE_README.txt` | Freeze policy notes |
| `VERSION.txt` | Database version |
| `parent_db_manifest.tsv` | Parent database provenance |
| `reference_assembly_selection.tsv` | Reference assembly selection |
| `reference_correction_history.tsv` | Reference correction history |
| `reference_curation_manifest.tsv` | Reference curation evidence |
| `reference_limitations.json` | Reference-specific limitations |
| `reference_physical_architecture.tsv` | Physical architecture evidence |

## Checksum marker

The SHA256 hash **of the `checksums.sha256` file itself**:

```
b145053a0e2d6a002d9a3d591600ecd1044b3444a609381684b4c834d76e3a6d
```

Verify:

```bash
cd data/gparatype_db/GparatypeDB-2026.2
sha256sum checksums.sha256
# After pip install, the same file is at:
# python -c "from gparatype.v02.database import default_database_path; print(default_database_path()/ 'checksums.sha256')"
sha256sum -c checksums.sha256   # optional: verify all listed files
```

## Usage

Default (no flag needed after install):

```bash
gparatype --input assembly.fasta --engine 0.2.1 --output-dir results/run
```

Explicit override:

```bash
gparatype --input assembly.fasta \
  --database data/gparatype_db/GparatypeDB-2026.2 \
  --output-dir results/run
```

## Not included

- Historical development databases (not shipped with this release)
- Whole-genome validation cohorts
- Phase analysis outputs or curated signature tables from private development

## Modification policy

Do **not** edit scientific TSV/FASTA content in the freeze tree for threshold tuning or strain-specific logic. Treat this directory as read-only for reproducibility.
