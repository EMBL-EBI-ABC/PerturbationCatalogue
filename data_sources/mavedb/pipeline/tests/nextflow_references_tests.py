"""Offline checks for complete reference bundles and consumer-specific reuse."""

from __future__ import annotations

import json
from pathlib import Path
import shutil
import tarfile

import pandas as pd
import pyarrow as pa
import pyarrow.parquet as pq
import pytest

from data_sources.mavedb.analysis import _reference_io
from data_sources.mavedb.analysis._reference_sources import SOURCE_SCHEMA_VERSION
from data_sources.mavedb.pipeline.tests.nextflow_reuse_tests import (
    FIXTURE,
    OfflinePipeline,
    REPO,
    pytestmark,
)
from data_sources.mavedb.scripts._pipeline_cache import ResultStore, file_identity


def _parquet(root: Path, name: str, rows: list[dict], **options: object) -> Path:
    directory = root / name
    directory.mkdir(parents=True)
    path = directory / "part.parquet"
    pq.write_table(pa.Table.from_pylist(rows), path, **options)
    return path


def _record(path: Path, root: Path) -> dict:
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
            "files": [_record(path, tmp_path)],
        }
        for name, path in parquet_paths.items()
    }
    sources["pockets"] = _record(pockets, tmp_path)
    sources["id_map"] = _record(mapping, tmp_path)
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


def _sources(root: Path) -> Path:
    root.mkdir()
    files = make_source_inputs(root)
    manifest = files["manifest"]
    payload = json.loads(manifest.read_text())
    payload["sources"] = {
        name: payload["sources"][name]
        for name in ("coding_variants", "evidence", "credible_sets", "id_map")
    }
    manifest.write_text(json.dumps(payload) + "\n")
    return manifest


def test_generated_reference_tables_and_durable_reuse(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path)
    pipeline.reference_sources_manifest = _sources(tmp_path / "tiny raw references")
    submitted = pipeline.run()
    assert "PREPARE_MAVEDB_VARIANTS" in submitted
    assert "PACKAGE_MAVEDB_REFERENCES" in submitted
    assert "IMPORT_MAVEDB_VARIANTS" not in submitted
    assert "FETCH_MAVEDB_TAXONOMY" not in submitted
    assert "FIT_GMM_BATCH" not in submitted
    references = pipeline.output / "references"
    assert (references / "taxonomy/taxcat.dmp").read_bytes() == (
        FIXTURE / "taxcat.dmp"
    ).read_bytes()
    for table in ("mave_clinvar_variants.tsv", "mave_gwas_variants.tsv"):
        assert len(pd.read_csv(references / "variants" / table, sep="\t")) == 1
    assert (references / "manifest.json").is_file()
    assert (references / "variants/manifest.json").is_file()
    assert (references / "pipeline_manifest.json").is_file()
    original = pipeline.generations()
    assert set(original) == {"ingest", "references", "process", "tables"}

    shutil.rmtree(pipeline.work)
    shutil.rmtree(tmp_path / ".nextflow/cache", ignore_errors=True)
    assert pipeline.run() == set()
    assert pipeline.generations() == original

    submitted = pipeline.run("--rerun", "references")
    assert "PACKAGE_MAVEDB_REFERENCES" in submitted
    assert "PROCESS_MAVEDB" not in submitted
    assert "GENERATE_MAVEDB_TABLES" not in submitted
    regenerated = pipeline.generations()
    assert regenerated["references"] != original["references"]
    assert regenerated["process"] == original["process"]
    assert regenerated["tables"] == original["tables"]


def test_fresh_acquisition_is_self_contained_and_reuses_retained_sources(
    tmp_path: Path,
) -> None:
    pipeline = OfflinePipeline(tmp_path)
    pipeline.supply_taxonomy = False
    pipeline.import_variants = False
    raw_root = tmp_path / "served reference files"
    source_manifest = _sources(raw_root)
    sources = json.loads(source_manifest.read_text())["sources"]
    taxonomy_archive = raw_root / "taxonomy.tar.gz"
    with tarfile.open(taxonomy_archive, "w:gz") as archive:
        archive.add(FIXTURE / "taxcat.dmp", arcname="categories.dmp")
    # The sandbox disallows listening sockets. Route file:// directory reads
    # to fixture index pages while exercising the real acquisition processes.
    wrapper = tmp_path / "fixture transport python"
    real_python = str(REPO / ".venv/bin/python")
    wrapper.write_text(
        f"#!{real_python}\n"
        "import runpy\nimport sys\nimport urllib.request\n"
        "original_open = urllib.request.urlopen\n"
        "def open_fixture(request, *args, **kwargs):\n"
        "    url = getattr(request, 'full_url', str(request))\n"
        "    if url.startswith('file:') and url.endswith('/'):\n"
        "        return original_open(url + 'index.html', *args, **kwargs)\n"
        "    return original_open(request, *args, **kwargs)\n"
        "urllib.request.urlopen = open_fixture\n"
        "sys.argv = sys.argv[1:]\n"
        "runpy.run_path(sys.argv[0], run_name='__main__')\n"
    )
    wrapper.chmod(0o755)
    pipeline.python = wrapper
    arguments = ["--taxonomy_url", taxonomy_archive.as_uri()]
    for name in ("coding_variants", "evidence", "credible_sets"):
        path = raw_root / sources[name]["files"][0]["path"]
        (path.parent / "index.html").write_text(
            f'<a href="{path.name}">{path.name}</a>\n'
        )
        arguments += [f"--{name}_url", path.parent.as_uri() + "/"]
    submitted = pipeline.run(*arguments)
    assert {
        "FETCH_MAVEDB_TAXONOMY",
        "DOWNLOAD_MAVEDB_VARIANT_SOURCES",
        "PREPARE_MAVEDB_VARIANTS",
        "PACKAGE_MAVEDB_REFERENCES",
    } <= submitted
    references = pipeline.output / "references"
    assert (references / "sources/manifest.json").is_file()
    assert not (references / "sources/external.json").exists()
    original = pipeline.generations()
    shutil.rmtree(raw_root)
    shutil.rmtree(pipeline.work)
    shutil.rmtree(tmp_path / "reference checkpoints")
    shutil.rmtree(tmp_path / ".nextflow/cache", ignore_errors=True)

    # Original sources are gone; reuse and explicit preparation use saved data.
    assert pipeline.run(*arguments) == set()
    assert pipeline.generations() == original
    submitted = pipeline.run(*arguments, "--rerun", "references")
    assert "PREPARE_MAVEDB_VARIANTS" in submitted
    assert "PACKAGE_MAVEDB_REFERENCES" in submitted
    assert not submitted & {
        "DOWNLOAD_MAVEDB_VARIANT_SOURCES",
        "FETCH_MAVEDB_TAXONOMY",
        "PROCESS_MAVEDB",
        "GENERATE_MAVEDB_TABLES",
        "FIT_GMM_BATCH",
    }
    assert pipeline.generations()["process"] == original["process"]
    assert pipeline.generations()["tables"] == original["tables"]


def test_failed_reference_import_preserves_previous_bundle(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path)
    pipeline.run()
    original = pipeline.generations()
    references = pipeline.output / "references"
    before = {
        path.relative_to(references).as_posix(): path.read_bytes()
        for path in references.rglob("*")
        if path.is_file()
    }
    pipeline.clinvar.write_text("invalid\theader\n")
    with pytest.raises(AssertionError, match="columns"):
        pipeline.run("--rerun", "references")
    assert pipeline.generations() == original
    assert before == {
        path.relative_to(references).as_posix(): path.read_bytes()
        for path in references.rglob("*")
        if path.is_file()
    }
    assert (
        "Submitted process >"
        not in (tmp_path / f"stdout-{pipeline.runs}.log").read_text()
    )


def test_modified_external_source_is_rejected_before_tasks(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path)
    source_manifest = _sources(tmp_path / "raw source inputs")
    pipeline.reference_sources_manifest = source_manifest
    pipeline.run()
    original = pipeline.generations()
    record = json.loads(source_manifest.read_text())["sources"]["coding_variants"][
        "files"
    ][0]
    partition = source_manifest.parent / record["path"]
    partition.write_bytes(partition.read_bytes() + b"changed")
    with pytest.raises(AssertionError):
        pipeline.run()
    assert pipeline.generations() == original
    assert (
        "Submitted process >"
        not in (tmp_path / f"stdout-{pipeline.runs}.log").read_text()
    )


@pytest.mark.parametrize(
    "damaged_file", ["variants/mave_gwas_variants.tsv", "pipeline_manifest.json"]
)
def test_explicit_rerun_repairs_damaged_references(
    tmp_path: Path, damaged_file: str
) -> None:
    pipeline = OfflinePipeline(tmp_path)
    pipeline.run()
    original = pipeline.generations()
    damaged = pipeline.output / "references" / damaged_file
    damaged.write_text("damaged cached output\n")
    with pytest.raises(AssertionError):
        pipeline.run()
    assert (
        "Submitted process >"
        not in (tmp_path / f"stdout-{pipeline.runs}.log").read_text()
    )

    submitted = pipeline.run("--rerun", "references")
    assert "PACKAGE_MAVEDB_REFERENCES" in submitted
    assert not submitted & {"PROCESS_MAVEDB", "GENERATE_MAVEDB_TABLES", "FIT_GMM_BATCH"}
    repaired = pipeline.generations()
    assert repaired["references"] != original["references"]
    assert repaired["process"] == original["process"]
    assert repaired["tables"] == original["tables"]
    assert (
        pipeline.output / "references/variants/mave_gwas_variants.tsv"
    ).read_bytes() == (pipeline.gwas.read_bytes())


def test_taxonomy_selector_explains_renamed_reference_stage(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path)
    with pytest.raises(AssertionError, match=r"renamed|replaced|--rerun references"):
        pipeline.run("--rerun", "taxonomy")
    assert "Submitted process >" not in (tmp_path / "stdout-1.log").read_text()


def test_legacy_taxonomy_snapshot_is_adopted_without_live_download(
    tmp_path: Path,
) -> None:
    pipeline = OfflinePipeline(tmp_path)
    snapshot = tmp_path / "legacy taxonomy"
    snapshot.mkdir()
    shutil.copyfile(FIXTURE / "taxcat.dmp", snapshot / "taxcat.dmp")
    missing_original = tmp_path / "deleted old work/taxcat.dmp"
    (snapshot / "manifest.json").write_text(
        json.dumps(
            {
                "schema_version": 1,
                "source": str(missing_original),
                "path": "taxcat.dmp",
                **file_identity(snapshot / "taxcat.dmp"),
            }
        )
        + "\n"
    )
    store = ResultStore(pipeline.output)
    store.commit("taxonomy", snapshot, {"source": str(missing_original)}, {})
    pipeline.supply_taxonomy = False
    submitted = pipeline.run()
    assert "FETCH_MAVEDB_TAXONOMY" not in submitted
    assert (pipeline.output / "references/taxonomy/taxcat.dmp").read_bytes() == (
        FIXTURE / "taxcat.dmp"
    ).read_bytes()
    stages = pipeline.generations()
    assert "references" in stages
    assert "taxonomy" not in stages
    assert pipeline.run() == set()


@pytest.mark.parametrize("refresh", [False, True])
def test_interrupted_reference_replacement_resumes_component_checkpoints(
    tmp_path: Path, refresh: bool
) -> None:
    pipeline = OfflinePipeline(tmp_path)
    pipeline.run()
    original = pipeline.generations()
    store = ResultStore(pipeline.output)
    assert store.pending("references") is None

    # Fail publication through an interpreter wrapper, using the public Python
    # option rather than adding a failure hook to production pipeline code.
    marker = tmp_path / "fail package once"
    marker.touch()
    calls = tmp_path / "reference helper calls.txt"
    wrapper = tmp_path / "python wrapper"
    real_python = str(REPO / ".venv/bin/python")
    wrapper.write_text(
        f"#!{real_python}\n"
        "import os\nimport sys\nfrom pathlib import Path\n"
        "if len(sys.argv) > 2 and Path(sys.argv[1]).name == 'package_reference_outputs.py':\n"
        f"    with Path({str(calls)!r}).open('a') as handle:\n"
        "        handle.write(sys.argv[2] + '\\n')\n"
        f"    if sys.argv[2] == 'assemble' and Path({str(marker)!r}).exists():\n"
        "        sys.exit(86)\n"
        f"os.execv({real_python!r}, [{real_python!r}, *sys.argv[1:]])\n"
    )
    wrapper.chmod(0o755)
    pipeline.python = wrapper
    pipeline.gwas.write_text(
        pipeline.gwas.read_text() + "study1\t0.1\t1\t-9\tP1\t3\tA\tG\n"
    )
    refresh_arguments = ("--refresh_references",) if refresh else ()
    with pytest.raises(AssertionError):
        pipeline.run("--rerun", "references", *refresh_arguments)
    pending = store.pending("references")
    assert pending is not None
    assert pipeline.generations() == original
    before = calls.read_text().splitlines()
    assert before.count("import-taxonomy") == 1
    assert before.count("import-variants") == 1

    marker.unlink()
    submitted = pipeline.run(*refresh_arguments)
    assert "PACKAGE_MAVEDB_REFERENCES" in submitted
    assert not submitted & {"PROCESS_MAVEDB", "GENERATE_MAVEDB_TABLES", "FIT_GMM_BATCH"}
    assert store.pending("references") is None
    completed = pipeline.generations()
    assert completed["references"] != original["references"]
    assert completed["process"] == original["process"]
    assert completed["tables"] == original["tables"]
    assert (
        pipeline.output / "references/variants/mave_gwas_variants.tsv"
    ).read_bytes() == pipeline.gwas.read_bytes()
    after = calls.read_text().splitlines()
    assert after.count("import-taxonomy") == 1
    assert after.count("import-variants") == 1
    assert (tmp_path / "reference checkpoints" / pending).is_dir()
    assert pipeline.run() == set()
    assert store.pending("references") is None
