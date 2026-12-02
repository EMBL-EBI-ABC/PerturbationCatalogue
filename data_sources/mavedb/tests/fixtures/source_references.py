"""Synthetic reference source bundle shared by MaveDB tests."""

from __future__ import annotations

import json
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq

from data_sources.mavedb.analysis import _reference_io
from data_sources.mavedb.analysis._reference_sources import SOURCE_SCHEMA_VERSION


def _parquet(root: Path, name: str, rows: list[dict], **options: object) -> Path:
    directory = root / name
    directory.mkdir(parents=True)
    path = directory / "part.parquet"
    pq.write_table(pa.Table.from_pylist(rows), path, **options)
    return path


def source_file_record(path: Path, root: Path) -> dict:
    return _reference_io.file_record(path) | {"path": path.relative_to(root).as_posix()}


def make_source_inputs(tmp_path: Path) -> dict[str, Path]:
    """Write a small local reference source bundle and its manifest."""
    root = tmp_path / "sources"
    root.mkdir()
    mapping = tmp_path / "mapping.tsv"
    mapping.write_text("From\tTo\nP1\tE1.7\n")
    parquet_paths = {
        "coding_variants": _parquet(
            root,
            "coding_variant_table",
            [
                {
                    "targetId": "E1",
                    "variantId": "v1",
                    "uniprotAccessions": ["P1"],
                    "aminoAcidPosition": 3,
                    "referenceAminoAcid": "A",
                    "alternateAminoAcid": "G",
                }
            ],
            compression="NONE",
            use_dictionary=False,
            write_statistics=False,
        ),
        "evidence": _parquet(
            root,
            "evidence_eva",
            [
                {
                    "targetId": "E1",
                    "variantId": "v1",
                    "clinicalSignificances": ["pathogenic"],
                }
            ],
        ),
        "credible_sets": _parquet(
            root,
            "credible_set",
            [
                {
                    "studyLocusId": "locus1",
                    "studyId": "study1",
                    "variantId": "v1",
                    "chromosome": "1",
                    "position": 10,
                    "region": "1:1-20",
                    "beta": 0.2,
                    "zScore": 6.0,
                    "pValueMantissa": 1.0,
                    "pValueExponent": -9,
                }
            ],
        ),
        "pharmacogenomics": _parquet(
            root,
            "pharmacogenomics",
            [
                {
                    "targetFromSourceId": "E1",
                    "variantId": "v1",
                    "drugs": [{"drugFromSource": "Drug", "drugId": "CHEMBL1"}],
                    "literature": ["123", "456"],
                    "genotypeId": "gt1",
                    "isDirectTarget": True,
                    "genotype": "A/G",
                    "genotypeAnnotationText": "annotation",
                    "directionality": "increased",
                    "evidenceLevel": "1A",
                    "variantFunctionalConsequenceId": "SO:1",
                    "studyId": "pgx1",
                    "phenotypeFromSourceId": "p1",
                    "phenotypeText": "phenotype",
                    "pgxCategory": "efficacy",
                }
            ],
        ),
        "drugs": _parquet(
            root,
            "drug_molecule",
            [
                {
                    "linkedTargets": {"count": 1, "rows": ["E1"]},
                    "synonyms": ["A", "B"],
                    "id": "CHEMBL1",
                    "name": "Drug",
                    "canonicalSmiles": "C",
                    "inchiKey": "KEY",
                    "drugType": "Small molecule",
                    "blackBoxWarning": False,
                    "yearOfFirstApproval": 2000,
                    "maximumClinicalTrialPhase": 4.0,
                    "isApproved": True,
                    "hasBeenWithdrawn": False,
                    "description": "Description",
                }
            ],
        ),
    }
    pockets = tmp_path / "pockets.tsv"
    pockets.write_text(
        "struct_id\tpocket_id\tpocket_resid\tpocket_score_combined_scaled\t"
        "pocket_rad_gyration\tpocket_plddt_mean\n"
        "P1-F1-model_v4\tpk1\t{3,4}\t801\t2.5\t90\n"
    )
    sources = {
        name: {
            "path": path.parent.relative_to(tmp_path).as_posix(),
            "files": [source_file_record(path, tmp_path)],
        }
        for name, path in parquet_paths.items()
    }
    sources["pockets"] = source_file_record(pockets, tmp_path)
    sources["id_map"] = source_file_record(mapping, tmp_path)
    source_manifest = tmp_path / "downloads.json"
    source_manifest.write_text(
        json.dumps(
            {"schema_version": SOURCE_SCHEMA_VERSION, "sources": sources}, indent=2
        )
        + "\n"
    )
    return {
        "root": root,
        "map": mapping,
        "pockets": pockets,
        "manifest": source_manifest,
    }
