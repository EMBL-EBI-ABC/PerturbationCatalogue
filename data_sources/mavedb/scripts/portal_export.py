#!/usr/bin/env python3
"""Export database-ready MAVE tables from a completed Nextflow output directory."""

from __future__ import annotations

import argparse
from contextlib import closing, nullcontext
import csv
import json
import logging
import math
from pathlib import Path
import shutil
import sqlite3
import sys
import tempfile
from typing import Any, Iterable, Iterator

import pyarrow as pa
import pyarrow.parquet as pq

REPOSITORY_ROOT = Path(__file__).resolve().parents[3]
if str(REPOSITORY_ROOT) not in sys.path:
    sys.path.insert(0, str(REPOSITORY_ROOT))

from data_sources.mavedb.analysis._gmm_pipeline import read_plan
from data_sources.mavedb.scripts._pipeline_cache import ResultStore, file_identity
from data_sources.mavedb.scripts.package_gmm_outputs import model_output_root
from data_sources.mavedb.scripts.process_mavedb import (
    AA_3_TO_1,
    AMINO_ACIDS,
    MUTATIONS,
    NON_SINGLE,
    PROTEIN_REFERENCE_PREFIX,
    SINGLE_PATTERN,
    WT_HGVS_CODES,
)

LOGGER = logging.getLogger(__name__)
SCHEMA_VERSION = 1
SCORE_SETS = "mave_score_sets.parquet"
VARIANTS = "mave_variant_scores.parquet"
BATCH_SIZE = 50_000
DATASET_COUNTS = (
    "region_start",
    "region_end",
    "region_length",
    "n_variants",
    "n_scored_variants",
    "n_missing_scores",
    "n_invalid_scores",
    "n_analyzed_variants",
    "positions_50",
    "positions_75",
    "positions_100",
)
COVERAGE = (
    "completeness_missense",
    "coverage_50",
    "coverage_75",
    "coverage_100",
    "coverage_nonsense",
    "coverage_synonymous",
)
FIT_COUNTS = ("eligible_rows", "selected_rows", "fit_rows")
RESIDUE_COUNTS = ("eligible_checks", "compared_checks", "matches", "mismatches")
RESIDUE_FRACTIONS = ("agreement_fraction", "check_coverage_fraction")

SCORE_SET_SCHEMA = pa.schema(
    [
        pa.field("dataset_id", pa.string(), nullable=False),
        pa.field("position_reference", pa.string()),
        pa.field("offset_uniprot", pa.int64()),
        *(pa.field(name, pa.int64()) for name in DATASET_COUNTS),
        *(pa.field(name, pa.float64()) for name in COVERAGE),
        pa.field("fit_status", pa.string(), nullable=False),
        pa.field("top_model", pa.string()),
        *(pa.field(name, pa.int64()) for name in FIT_COUNTS),
        pa.field("failure_reason", pa.string()),
        pa.field("candidate_warnings", pa.string()),
        pa.field("eligibility_reasons", pa.list_(pa.string())),
        pa.field("eligibility_details", pa.string()),
        *(pa.field(f"residue_{name}", pa.int64()) for name in RESIDUE_COUNTS),
        *(pa.field(f"residue_{name}", pa.float64()) for name in RESIDUE_FRACTIONS),
    ]
)
VARIANT_SCHEMA = pa.schema(
    [
        pa.field("dataset_id", pa.string(), nullable=False),
        pa.field("target_key", pa.string(), nullable=False),
        pa.field("target_name", pa.string()),
        pa.field("identifier_uniprot", pa.string()),
        pa.field("taxid", pa.int64()),
        pa.field("position", pa.int64(), nullable=False),
        pa.field("wt", pa.string(), nullable=False),
        pa.field("mut", pa.string(), nullable=False),
        pa.field("original_score", pa.float64(), nullable=False),
        pa.field("original_n", pa.int64(), nullable=False),
        pa.field("original_sd", pa.float64()),
        pa.field("fitted_score", pa.float64()),
        pa.field("fitted_n", pa.int64(), nullable=False),
        pa.field("residue_status", pa.string()),
        pa.field("residue_effective_status", pa.string()),
        pa.field("residue_effective_uniprot_position", pa.int64()),
        pa.field("residue_offset_applied", pa.bool_()),
    ]
)

CREATE_STAGING = """
CREATE TABLE original (
    dataset_id TEXT, target_key TEXT, target_name TEXT, identifier_uniprot TEXT,
    taxid INTEGER, position INTEGER, wt TEXT, mut TEXT, score REAL, n INTEGER, sd REAL,
    PRIMARY KEY (dataset_id, target_key, position, wt, mut)
) WITHOUT ROWID;
CREATE TABLE fitted (
    dataset_id TEXT, source_row INTEGER, position INTEGER, wt TEXT, mut TEXT, score REAL,
    PRIMARY KEY (dataset_id, source_row)
) WITHOUT ROWID;
CREATE TABLE residue (
    dataset_id TEXT, accession TEXT, position INTEGER, wt TEXT, status TEXT,
    effective_status TEXT, effective_position INTEGER, offset_applied INTEGER,
    PRIMARY KEY (dataset_id, accession, position, wt)
) WITHOUT ROWID;
"""

JOINED_VARIANTS = """
WITH fit_cells AS (
    SELECT dataset_id, position, wt, mut, AVG(score) AS score, COUNT(*) AS n
    FROM fitted GROUP BY dataset_id, position, wt, mut
)
SELECT o.dataset_id, o.target_key, o.target_name, o.identifier_uniprot, o.taxid,
       o.position, o.wt, o.mut, o.score, o.n, o.sd,
       f.score, COALESCE(f.n, 0), r.status, r.effective_status, r.effective_position,
       r.offset_applied
FROM original o
LEFT JOIN fit_cells f USING (dataset_id, position, wt, mut)
LEFT JOIN residue r ON r.dataset_id = o.dataset_id AND r.position = o.position
       AND r.wt = o.wt AND r.accession = o.identifier_uniprot
ORDER BY o.dataset_id, o.target_key, o.position, o.wt, o.mut
"""


def _text(value: str) -> str | None:
    return None if value in {"", "NA"} else value


def _integer(value: str) -> int | None:
    return int(value) if _text(value) is not None else None


def _number(value: str) -> float | None:
    if _text(value) is None:
        return None
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"Expected a finite numeric value, found {value!r}")
    return number


def _boolean(value: str) -> bool:
    if value not in {"TRUE", "FALSE"}:
        raise ValueError(f"Expected TRUE or FALSE, found {value!r}")
    return value == "TRUE"


def _rows(path: Path, columns: Iterable[str]) -> Iterator[dict[str, str]]:
    with path.open(encoding="utf-8", newline="") as handle:
        reader = csv.DictReader(handle, delimiter="\t")
        header = reader.fieldnames or []
        missing = sorted(set(columns) - set(header))
        if missing or len(set(header)) != len(header):
            raise ValueError(f"Invalid columns in {path}: missing {', '.join(missing)}")
        for row in reader:
            if None in row or None in row.values():
                raise ValueError(f"Invalid TSV row {reader.line_num} in {path}")
            yield row


def _by_dataset(
    path: Path, key: str, columns: Iterable[str], *, deduplicate: bool = False
) -> dict[str, dict[str, str]]:
    rows: dict[str, dict[str, str]] = {}
    for row in _rows(path, (key, *columns)):
        dataset_id = row[key]
        if not _text(dataset_id) or (
            dataset_id in rows and (not deduplicate or row != rows[dataset_id])
        ):
            raise ValueError(
                f"Missing, duplicate, or conflicting ID {dataset_id!r} in {path}"
            )
        rows[dataset_id] = row
    return rows


def _manifest(path: Path) -> dict[str, Any]:
    data = json.loads(path.read_text(encoding="utf-8"))
    if not isinstance(data, dict):
        raise ValueError(f"Expected a JSON object in {path}")
    return data


def _check_identity(label: str, actual: dict, expected: dict) -> None:
    if actual != {key: expected.get(key) for key in ("bytes", "sha256")}:
        raise ValueError(f"{label} differs from its recorded pipeline input or output")


def _load_sources(
    root: Path, tables_dir: Path
) -> tuple[dict[str, Path], dict[str, Any], dict[str, Any]]:
    paths: dict[str, Path] = {}
    inputs: dict[str, Any] = {}

    def add(name: str, source: str | Path, expected: dict | None = None) -> Path:
        path = root / source
        label = (
            path.relative_to(root).as_posix()
            if path.is_relative_to(root)
            else str(path)
        )
        if not path.is_file():
            raise FileNotFoundError(f"Missing completed pipeline artifact: {path}")
        actual = file_identity(path)
        if expected is not None:
            _check_identity(label, actual, expected)
        paths[name] = path
        inputs[label] = actual
        return path

    processing = _manifest(add("processing", "processed/processing_manifest.json"))
    if processing.get("schema_version") != 1:
        raise ValueError("Unsupported processing manifest")
    metadata = add(
        "metadata", "processed/metadata.tsv", processing["outputs"]["metadata.tsv"]
    )
    scores = add("scores", "processed/scores.tsv", processing["outputs"]["scores.tsv"])

    tables = _manifest(add("tables", tables_dir / "completion.json"))
    if tables.get("schema_version") != 1 or tables.get("status") != "completed":
        raise ValueError("The derived tables have no supported completion record")
    _check_identity(
        "Derived tables' processing manifest",
        inputs["processed/processing_manifest.json"],
        tables["processing_manifest"],
    )
    add(
        "original",
        tables_dir / "maves/singles.tsv",
        tables["outputs"]["maves/singles.tsv"],
    )

    plan_path = add("plan", "gmm/batch_plan.json")
    plan = read_plan(plan_path)
    if plan["configuration"].get("input_format") != "catalogue":
        raise ValueError("Portal export requires a catalogue GMM fit")
    _check_identity(
        "GMM plan metadata input",
        inputs[metadata.relative_to(root).as_posix()],
        plan["inputs"]["metadata"],
    )
    _check_identity(
        "GMM plan scores input",
        inputs[scores.relative_to(root).as_posix()],
        plan["inputs"]["scores"],
    )
    gmm = _manifest(add("gmm", "gmm/completion.json"))
    # The collector verifies every planned batch before publishing either status.
    if gmm.get("schema_version") != 1 or gmm.get("status") not in (
        "completed",
        "study_failures",
    ):
        raise ValueError(
            f"Unsupported GMM completion record in {paths['gmm']}: "
            f"schema_version={gmm.get('schema_version')!r}, status={gmm.get('status')!r}"
        )
    _check_identity("GMM completion plan", inputs["gmm/batch_plan.json"], gmm["plan"])
    merged = model_output_root(plan) / "merged"
    for name, filename in (
        ("fitted", "score.tsv"),
        ("diagnostics", "qc/study_diagnostics.tsv"),
        ("eligibility", "qc/eligibility.tsv"),
    ):
        relative = (merged / filename).as_posix()
        expected = gmm.get("merged_outputs", {}).get(relative)
        if expected is None:
            raise ValueError(f"GMM completion record is missing {relative}")
        add(name, f"gmm/{relative}", expected)

    if (root / "residue_check").exists():
        residues = _manifest(
            add("residue_manifest", "residue_check/pipeline_manifest.json")
        )
        if (
            residues.get("stage") != "residue_check"
            or residues.get("status") != "completed"
        ):
            raise ValueError("The residue checks have no supported completion record")
        for filename in ("metadata.tsv", "scores.tsv"):
            _check_identity(
                f"Residue check {filename} input",
                inputs[f"processed/{filename}"],
                residues["inputs"][filename],
            )
        for key, filename in (
            ("residue", "residue_checks.tsv"),
            ("residue_summary", "dataset_summary.tsv"),
        ):
            add(key, f"residue_check/{filename}", residues["outputs"][filename])

    return paths, plan, inputs


def _matrix_offset(meta: dict[str, str]) -> int | None:
    if meta["position_reference"] != "uniprot":
        return None
    value = meta["offset_uniprot"]
    if value.startswith("["):
        # The canonical singles table uses the first UniProt identifier.
        offsets = json.loads(value)
        accessions = json.loads(meta["identifier_uniprot"])
        value = next(
            (
                str(offset)
                for accession, offset in zip(accessions, offsets, strict=True)
                if accession is not None
            ),
            "",
        )
    offset = _integer(value)
    if offset is None:
        raise ValueError(f"Missing matrix offset for {meta['dataset_id']}")
    return offset


def _score_sets(
    metadata: dict[str, dict[str, str]],
    diagnostics: dict[str, dict[str, str]],
    eligibility: dict[str, dict[str, str]],
    residues: dict[str, dict[str, str]],
) -> Iterator[dict[str, Any]]:
    for dataset_id, meta in sorted(metadata.items()):
        diagnostic = diagnostics.get(dataset_id)
        exclusion = eligibility.get(dataset_id)
        residue = residues.get(dataset_id, {})
        status = "not_selected"
        if diagnostic is not None:
            status = "completed" if _boolean(diagnostic["success"]) else "failed"
        elif exclusion is not None:
            status = "excluded"
        yield {
            "dataset_id": dataset_id,
            "position_reference": _text(meta["position_reference"]),
            "offset_uniprot": _matrix_offset(meta),
            **{name: _integer(meta[name]) for name in DATASET_COUNTS},
            **{name: _number(meta[name]) for name in COVERAGE},
            "fit_status": status,
            **(
                {name: _integer(diagnostic[name]) for name in FIT_COUNTS}
                if diagnostic
                else {}
            ),
            **(
                {
                    name: _text(diagnostic[name])
                    for name in ("top_model", "failure_reason", "candidate_warnings")
                }
                if diagnostic
                else {}
            ),
            "eligibility_reasons": (
                exclusion["reason"].split(";") if exclusion else None
            ),
            "eligibility_details": _text(exclusion["details"]) if exclusion else None,
            **{
                f"residue_{name}": _integer(residue.get(name, ""))
                for name in RESIDUE_COUNTS
            },
            **{
                f"residue_{name}": _number(residue.get(name, ""))
                for name in RESIDUE_FRACTIONS
            },
        }


def _original_rows(path: Path, metadata: dict[str, dict[str, str]]) -> Iterator[tuple]:
    columns = (
        "score_urn",
        "target_name",
        "identifier_uniprot",
        "taxid",
        "position",
        "wt",
        "mut",
        "score",
        "n",
        "sd",
    )
    for row in _rows(path, columns):
        dataset_id = row["score_urn"]
        if dataset_id not in metadata:
            raise ValueError(f"Original score has no matching metadata: {dataset_id}")
        position = _integer(row["position"])
        wt, mut = row["wt"], row["mut"]
        score = _number(row["score"])
        if (
            position is None
            or wt not in AMINO_ACIDS
            or mut not in MUTATIONS
            or score is None
        ):
            continue
        target_name, accession = _text(row["target_name"]), _text(
            row["identifier_uniprot"]
        )
        taxid = _integer(row["taxid"])
        target_key = json.dumps(
            [target_name, accession, taxid], separators=(",", ":"), ensure_ascii=False
        )
        count = _integer(row["n"])
        if count is None or count < 1:
            raise ValueError(
                f"Invalid original observation count for {dataset_id} at {position}"
            )
        yield (
            dataset_id,
            target_key,
            target_name,
            accession,
            taxid,
            position,
            wt,
            mut,
            score,
            count,
            _number(row["sd"]),
        )


def _fitted_rows(
    path: Path,
    metadata: dict[str, dict[str, str]],
    diagnostics: dict[str, dict[str, str]],
) -> Iterator[tuple]:
    offsets = {
        dataset_id: _matrix_offset(metadata[dataset_id]) or 0
        for dataset_id in diagnostics
    }
    for row in _rows(
        path, ("score_urn", "source_row", "hgvs_pro", "w", "model", "top_model")
    ):
        if row["top_model"] != "TRUE":
            if row["top_model"] not in {"FALSE", "NA", ""}:
                raise ValueError(
                    f"Invalid top_model value in {path}: {row['top_model']!r}"
                )
            continue
        dataset_id = row["score_urn"]
        diagnostic = diagnostics.get(dataset_id)
        if (
            not diagnostic
            or diagnostic["success"] != "TRUE"
            or diagnostic["top_model"] != row["model"]
        ):
            raise ValueError(
                f"Selected fitted scores conflict with diagnostics for {dataset_id}"
            )
        source_row = _integer(row["source_row"])
        if source_row is None or source_row < 1:
            raise ValueError(f"Invalid fitted source_row for {dataset_id}")
        hgvs = PROTEIN_REFERENCE_PREFIX.sub("", row["hgvs_pro"])
        if hgvs in WT_HGVS_CODES or NON_SINGLE.search(hgvs):
            continue
        match = SINGLE_PATTERN.fullmatch(hgvs)
        score = _number(row["w"])
        if match is None or score is None:
            continue
        ref, position, alt = match.groups()
        if len(alt) > 3:
            continue
        wt = AA_3_TO_1.get(ref)
        mut = AA_3_TO_1.get(ref if alt == "=" else alt)
        if wt in AMINO_ACIDS and mut in MUTATIONS:
            yield dataset_id, source_row, int(position) + offsets[
                dataset_id
            ], wt, mut, score


def _residue_rows(path: Path, dataset_ids: set[str]) -> Iterator[tuple]:
    columns = (
        "dataset_id",
        "uniprot_accession",
        "uniprot_position",
        "hgvs_ref_aa",
        "status",
        "effective_status",
        "effective_uniprot_position",
        "offset_applied",
    )
    for row in _rows(path, columns):
        if row["dataset_id"] not in dataset_ids:
            raise ValueError(
                f"Residue check has no matching metadata: {row['dataset_id']}"
            )
        accession = _text(row["uniprot_accession"])
        position = _integer(row["uniprot_position"])
        if (
            accession is None
            or position is None
            or row["hgvs_ref_aa"] not in AMINO_ACIDS
        ):
            continue
        yield (
            row["dataset_id"],
            accession,
            position,
            row["hgvs_ref_aa"],
            row["status"],
            row["effective_status"],
            _integer(row["effective_uniprot_position"]),
            _boolean(row["offset_applied"]),
        )


def _insert_original(connection: sqlite3.Connection, rows: Iterable[tuple]) -> None:
    # Several source targets can emit the same matrix cell. Keep its measured
    # statistics once, and report conflicting values for the same portal key.
    insert = """
        INSERT INTO original VALUES (?, ?, ?, ?, ?, ?, ?, ?, ?, ?, ?)
        ON CONFLICT (dataset_id, target_key, position, wt, mut) DO NOTHING
    """
    for row in rows:
        if connection.execute(insert, row).rowcount:
            continue
        dataset_id, target_key, _, _, _, position, wt, mut, score, count, sd = row
        existing = connection.execute(
            """
            SELECT score, n, sd FROM original
            WHERE dataset_id = ? AND target_key = ? AND position = ?
                  AND wt = ? AND mut = ?
            """,
            (dataset_id, target_key, position, wt, mut),
        ).fetchone()
        if existing != (score, count, sd):
            raise ValueError(
                f"Conflicting original scores for {dataset_id}, "
                f"target {target_key}, position {position}, {wt}>{mut}: "
                f"{existing} differs from {(score, count, sd)} (score, n, sd)"
            )


def _write_variants(
    staging: Path,
    paths: dict[str, Path],
    metadata: dict[str, dict[str, str]],
    diagnostics: dict[str, dict[str, str]],
) -> int:
    with closing(sqlite3.connect(staging.parent / "matrix.sqlite3")) as connection:
        connection.executescript(CREATE_STAGING)
        with connection:
            _insert_original(connection, _original_rows(paths["original"], metadata))
            try:
                connection.executemany(
                    "INSERT INTO fitted VALUES (?, ?, ?, ?, ?, ?)",
                    _fitted_rows(paths["fitted"], metadata, diagnostics),
                )
                if "residue" in paths:
                    connection.executemany(
                        "INSERT INTO residue VALUES (?, ?, ?, ?, ?, ?, ?, ?)",
                        _residue_rows(paths["residue"], set(metadata)),
                    )
            except sqlite3.IntegrityError as error:
                raise ValueError(
                    f"Duplicate fitted observation or residue key: {error}"
                ) from error
        ambiguous = connection.execute("""
            SELECT o.dataset_id FROM original o
            WHERE EXISTS (SELECT 1 FROM fitted f WHERE f.dataset_id = o.dataset_id)
            GROUP BY o.dataset_id HAVING COUNT(DISTINCT o.target_key) > 1
            LIMIT 1
            """).fetchone()
        if ambiguous:
            raise ValueError(
                f"Cannot align fitted scores to multiple targets for {ambiguous[0]}"
            )
        count = 0
        matched_fits = 0
        fitted_count_index = VARIANT_SCHEMA.get_field_index("fitted_n")
        cursor = connection.execute(JOINED_VARIANTS)
        with pq.ParquetWriter(staging / VARIANTS, VARIANT_SCHEMA) as writer:
            while batch := cursor.fetchmany(BATCH_SIZE):
                columns = list(zip(*batch))
                arrays = [
                    pa.array(
                        (
                            [None if value is None else bool(value) for value in values]
                            if pa.types.is_boolean(field.type)
                            else values
                        ),
                        type=field.type,
                    )
                    for field, values in zip(VARIANT_SCHEMA, columns)
                ]
                writer.write_batch(
                    pa.RecordBatch.from_arrays(arrays, schema=VARIANT_SCHEMA)
                )
                count += len(batch)
                matched_fits += sum(row[fitted_count_index] for row in batch)
        if (
            matched_fits
            != connection.execute("SELECT COUNT(*) FROM fitted").fetchone()[0]
        ):
            raise ValueError(
                "Some fitted observations could not be aligned to the original matrix. "
                "If the singles were generated before the HGVS prefix fix, regenerate "
                "the derived tables and pass their directory with --tables-dir."
            )
        return count


def _publish(staging: Path, destination: Path) -> None:
    backup = destination.with_name(".portal_export.previous")
    if backup.is_symlink() or destination.is_symlink():
        raise ValueError(
            f"Portal export paths must be ordinary directories: {destination}"
        )
    if backup.exists():
        if destination.exists():
            shutil.rmtree(backup)
        else:
            backup.rename(destination)
    if destination.exists():
        if not (destination / "manifest.json").is_file() or set(
            path.name for path in destination.iterdir()
        ) != {SCORE_SETS, VARIANTS, "manifest.json"}:
            raise ValueError(
                f"Refusing to replace an unrecognised export directory: {destination}"
            )
        destination.rename(backup)
    try:
        staging.rename(destination)
    except (OSError, KeyboardInterrupt, SystemExit):
        if backup.exists():
            backup.rename(destination)
        raise
    if backup.exists():
        shutil.rmtree(backup)


def export_portal(
    outdir: Path, *, tables_dir: Path | None = None, pipeline_lock_held: bool = False
) -> Path:
    """Publish an export from finished artifacts, using the existing writer lock."""
    root = Path(outdir).expanduser().resolve()
    if not root.is_dir():
        raise FileNotFoundError(
            f"Completed pipeline output directory does not exist: {root}"
        )
    lock = nullcontext() if pipeline_lock_held else ResultStore(root).lock()
    with lock:
        tables = (
            root / "tables" if tables_dir is None else tables_dir.expanduser().resolve()
        )
        paths, plan, inputs = _load_sources(root, tables)
        metadata = _by_dataset(
            paths["metadata"],
            "dataset_id",
            (
                "position_reference",
                "offset_uniprot",
                "identifier_uniprot",
                *DATASET_COUNTS,
                *COVERAGE,
            ),
        )
        diagnostics = _by_dataset(
            paths["diagnostics"],
            "study_id",
            (
                "success",
                "top_model",
                "failure_reason",
                "candidate_warnings",
                *FIT_COUNTS,
            ),
        )
        eligibility = _by_dataset(
            paths["eligibility"], "study_id", ("reason", "details"), deduplicate=True
        )
        planned = {assignment[1] for assignment in plan["assignments"]}
        if planned != diagnostics.keys():
            missing = sorted(planned - diagnostics.keys())[:5]
            extra = sorted(diagnostics.keys() - planned)[:5]
            raise ValueError(
                f"GMM plan and diagnostics disagree (missing: {missing}; extra: {extra})"
            )
        if planned & eligibility.keys():
            raise ValueError(
                "GMM eligibility exclusions overlap with studies selected for fitting"
            )
        residue_summary = (
            _by_dataset(
                paths["residue_summary"],
                "dataset_id",
                (*RESIDUE_COUNTS, *RESIDUE_FRACTIONS),
            )
            if "residue_summary" in paths
            else {}
        )
        if (
            unknown := (planned | eligibility.keys() | residue_summary.keys())
            - metadata.keys()
        ):
            raise ValueError(
                f"Fitting or residue artifacts have no matching metadata: {sorted(unknown)[:5]}"
            )

        with tempfile.TemporaryDirectory(prefix=".portal-export-", dir=root) as temp:
            staging = Path(temp) / "export"
            staging.mkdir()
            score_sets = pa.Table.from_pylist(
                list(_score_sets(metadata, diagnostics, eligibility, residue_summary)),
                schema=SCORE_SET_SCHEMA,
            )
            pq.write_table(score_sets, staging / SCORE_SETS)
            variants = _write_variants(staging, paths, metadata, diagnostics)
            outputs = {
                name: {"rows": count, **file_identity(staging / name)}
                for name, count in ((SCORE_SETS, len(score_sets)), (VARIANTS, variants))
            }
            (staging / "manifest.json").write_text(
                json.dumps(
                    {
                        "schema_version": SCHEMA_VERSION,
                        "inputs": inputs,
                        "gmm_profile": plan["configuration"]["profile"],
                        "gmm_model": plan["configuration"]["model"],
                        "outputs": outputs,
                    },
                    indent=2,
                    sort_keys=True,
                )
                + "\n",
                encoding="utf-8",
            )
            destination = root / "portal_export"
            _publish(staging, destination)
        LOGGER.info(
            "Exported %d score sets and %d variants to %s",
            len(score_sets),
            variants,
            destination,
        )
        return destination


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--outdir", type=Path, required=True, help="Completed Nextflow output directory"
    )
    parser.add_argument(
        "--tables-dir",
        type=Path,
        help="Alternate derived tables from the same canonical run (default: <outdir>/tables)",
    )
    parser.add_argument(
        "--pipeline-lock-held", action="store_true", help=argparse.SUPPRESS
    )
    args = parser.parse_args(argv)
    logging.basicConfig(level=logging.INFO, format="%(levelname)s: %(message)s")
    try:
        export_portal(
            args.outdir,
            tables_dir=args.tables_dir,
            pipeline_lock_held=args.pipeline_lock_held,
        )
    except (
        OSError,
        ValueError,
        KeyError,
        TypeError,
        csv.Error,
        sqlite3.Error,
    ) as error:
        parser.error(str(error))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
