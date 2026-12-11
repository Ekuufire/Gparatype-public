# Reproducibility (Gparatype 0.2.2)

Checkpoint for the architecture-aware hybrid research prototype public distribution.
Scientific calling rules and the revised GparatypeDB-2026.2 release content are **frozen**; do not retune
to “improve” metrics on the discovery cohort.

## Pin these identifiers

| Item | Value |
|---|---|
| Research label | `0.2.2` |
| Software `__version__` | `0.2.2` |
| Default CLI engine | `0.2.1` (hybrid) |
| Database directory | `data/gparatype_db/GparatypeDB-2026.2` |
| DB checksum marker (`checksums.sha256` file hash) | `b145053a0e2d6a002d9a3d591600ecd1044b3444a609381684b4c834d76e3a6d` |

Historical v0.2.1 private development commit hashes (for manuscript cross-reference only; not shipped):

| Item | Value |
|---|---|
| Research-freeze tag | `v0.2.1-research-freeze` |
| Research-freeze commit | `cc72d103b396316ae7fbf9ebda06729647960e0c` |
| Hybrid implementation commit | `d42b5564d44a20f616223b3f908625636882ac56` |
| Phase 5F benchmark commit | `49c191d156ad0c3b114c4dfbad51cb6712ada90c` |

## Environment

- Python ≥3.9 (`pyproject.toml`)
- **BLAST+** (`blastn` on `PATH`) for live genome searches
- Install: `pip install .` or `pip install -e ".[dev]"`

```bash
python -m venv /tmp/gparatype-public-test-venv
source /tmp/gparatype-public-test-venv/bin/activate
pip install "/path/to/Gparatype-public[dev]"
gparatype --version
blastn -version
pytest
```

## Database

Public default: `default_database_path()` resolves to `GparatypeDB-2026.2`.

```bash
cd data/gparatype_db/GparatypeDB-2026.2
sha256sum checksums.sha256
sha256sum -c checksums.sha256
```

## Example run

```bash
gparatype --input <assembly.fasta> --engine 0.2.1 \
  --output-dir results/example_run
```

CLI flag is **`--database`** (not `--db`).

Expected outputs under `--output-dir`:

- `<sample>.gparatype_v02.txt`
- `<sample>.gparatype_v02.json`
- `summary.tsv`
- `architecture_evidence.tsv`
- `component_evidence.tsv`

Interpret states using [LIMITATIONS.md](LIMITATIONS.md) and `V02_RESULT_STATES`.

## Genomes not shipped

Whole-genome validation FASTAs are **not** included in this public tree. Obtain
public *G. parasuis* assemblies from NCBI (e.g. BioProject accessions cited in
Howell et al. and subsequent population studies) for independent testing.

Do **not** fabricate expected serovar calls when demonstrating on downloaded genomes
unless you have independent metadata.

## Tests

```bash
pytest
```

Public tests cover database loading, version pins, interpretation logic, and
install path independence — without requiring private validation genomes.


## Database revision and historical reproduction

Gparatype v0.2.2 bundles GparatypeDB-2026.2 while
retaining the default hybrid engine selector 0.2.1.

Internal paired verification retained classification
outcomes across 322 benchmark genomes following
reference architecture corrections. Representative
release regression testing reproduced scientific
outputs for four benchmark genomes.

These checks do not constitute independent external
or clinical validation.

For exact reproduction of the original public release,
use the historical v0.2.1 tag and its original database.
