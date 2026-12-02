"""Opt-in offline integration checks using the actual Nextflow scheduler.

Run from the repository root:
    MAVEDB_NEXTFLOW_INTEGRATION=1 .venv/bin/python -m pytest \
        data_sources/mavedb/pipeline/tests/nextflow_reuse_tests.py -q

Only bounded fixtures are processed; fitted tables are synthetic contract data.
These tests never fit GMMs or download references. Work, logs and published
results live in tmp_path.
"""

from __future__ import annotations

import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import zipfile

import pytest

REPO = Path(__file__).resolve().parents[4]
PIPELINE = REPO / "data_sources/mavedb/pipeline"
FIXTURE = PIPELINE / "assets/processing-smoke"
NEXTFLOW = shutil.which("nextflow")
pytestmark = pytest.mark.skipif(
    os.environ.get("MAVEDB_NEXTFLOW_INTEGRATION") != "1" or NEXTFLOW is None,
    reason="Set MAVEDB_NEXTFLOW_INTEGRATION=1 and install Nextflow for offline integration",
)


class OfflinePipeline:
    def __init__(self, root: Path, *, processed: Path | None = None):
        self.root = root
        self.processed = processed
        self.python = REPO / ".venv/bin/python"
        self.work = root / "disposable work"
        self.output = root / "saved analysis"
        self.archive = root / "source fixture.zip"
        self.runs = 0
        self.taxonomy = FIXTURE / "taxcat.dmp"
        self.supply_taxonomy = True
        self.import_variants = True
        self.reference_sources_manifest: Path | None = None
        self.clinvar = root / "clinvar input.tsv"
        self.gwas = root / "gwas input.tsv"
        self.clinvar.write_text(
            "uniprotAccessions\tclinicalSignificances\taminoAcidPosition\t"
            "referenceAminoAcid\talternateAminoAcid\n"
        )
        self.gwas.write_text(
            "studyId\tbeta\tpValueMantissa\tpValueExponent\tuniprotAccessions\t"
            "aminoAcidPosition\treferenceAminoAcid\talternateAminoAcid\n"
        )
        with zipfile.ZipFile(self.archive, "w") as archive:
            for path in sorted(FIXTURE.rglob("*")):
                if path.is_file():
                    archive.write(path, path.relative_to(FIXTURE))

    def run(self, *extra: str) -> set[str]:
        self.runs += 1
        source_arguments = (
            [
                "--processed_dir",
                str(self.processed),
                "--run_gmm",
                "--gmm_profile",
                "smoke",
                "--gmm_model",
                "flexible",
            ]
            if self.processed is not None
            else [
                "--archive",
                str(self.archive),
            ]
        )
        if self.supply_taxonomy:
            source_arguments += ["--taxonomy", str(self.taxonomy)]
        if self.reference_sources_manifest is not None:
            source_arguments += [
                "--reference_sources_manifest",
                str(self.reference_sources_manifest),
            ]
        elif self.processed is None and self.import_variants:
            source_arguments += [
                "--validation_clinvar",
                str(self.clinvar),
                "--validation_gwas",
                str(self.gwas),
            ]
        result = subprocess.run(
            [
                NEXTFLOW,
                "-log",
                str(self.root / f"nextflow-{self.runs}.log"),
                "run",
                str(PIPELINE),
                "-profile",
                "local",
                "-ansi-log",
                "false",
                "-work-dir",
                str(self.work),
                "--outdir",
                str(self.output),
                "--python",
                str(self.python),
                "--references_cache_dir",
                str(self.root / "reference checkpoints"),
                *source_arguments,
                *extra,
            ],
            cwd=self.root,
            env=os.environ
            | {
                "NXF_OFFLINE": "true",
                "NXF_ANSI_LOG": "false",
                # These integration fixtures must never run a real sampler.
                "CMDSTAN": str(self.root / "sampler-is-deliberately-unavailable"),
                # Fail unintended HTTP acquisition promptly; sources are local.
                "http_proxy": "http://127.0.0.1:9",
                "https_proxy": "http://127.0.0.1:9",
                "no_proxy": "127.0.0.1,localhost",
            },
            stdout=subprocess.PIPE,
            stderr=subprocess.STDOUT,
            text=True,
            timeout=240,
            check=False,
        )
        (self.root / f"stdout-{self.runs}.log").write_text(result.stdout)
        assert result.returncode == 0, result.stdout
        assert "MaveDB results verified and published." in result.stdout
        assert not (self.output / ".pipeline").exists()
        assert (self.output / "pipeline_state.json").is_file()
        assert (self.output / "pipeline_publication.json").is_file()
        assert not any(path.is_symlink() for path in self.output.rglob("*"))
        submitted = re.findall(r"Submitted process > ([^\s(]+)", result.stdout)
        return {name.split(":")[-1] for name in submitted}

    def generations(self) -> dict[str, str]:
        state = json.loads((self.output / "pipeline_state.json").read_text())
        return {
            stage: json.loads(
                (self.output / value["path"] / "pipeline_manifest.json").read_text()
            )["generation"]
            for stage, value in state["results"].items()
        }


def test_completed_outputs_reuse_and_explicit_reruns(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path)
    expected = {
        "INGEST_MAVEDB_ARCHIVE",
        "IMPORT_MAVEDB_TAXONOMY",
        "IMPORT_MAVEDB_VARIANTS",
        "PACKAGE_MAVEDB_REFERENCES",
        "PROCESS_MAVEDB",
        "GENERATE_MAVEDB_TABLES",
    }
    assert pipeline.run() == expected
    original = pipeline.generations()
    assert set(original) == {"ingest", "references", "process", "tables"}
    assert (pipeline.output / "processed/scores.tsv").is_file()
    assert (pipeline.output / "tables/maves/singles.tsv").is_file()
    for relative in ("ingest/current", "references", "processed", "tables"):
        assert (pipeline.output / relative / "pipeline_manifest.json").is_file()

    # Durable reuse is automatic and does not need Nextflow's -resume switch.
    assert pipeline.run() == set()
    assert pipeline.generations() == original

    shutil.rmtree(pipeline.work)
    shutil.rmtree(tmp_path / ".nextflow/cache", ignore_errors=True)
    assert pipeline.run() == set()
    assert pipeline.generations() == original

    # An explicit rerun wins even when native task resumption is requested.
    assert pipeline.run("--rerun", "tables", "-resume") == {"GENERATE_MAVEDB_TABLES"}
    selective = pipeline.generations()
    assert selective["tables"] != original["tables"]
    for stage in {"ingest", "references", "process"}:
        assert selective[stage] == original[stage]

    rerun_tasks = pipeline.run("--rerun", "all", "-resume")
    assert (
        {
            "INGEST_MAVEDB_ARCHIVE",
            "PACKAGE_MAVEDB_REFERENCES",
            "PROCESS_MAVEDB",
            "GENERATE_MAVEDB_TABLES",
        }
        <= rerun_tasks
        <= expected
    )
    regenerated = pipeline.generations()
    assert all(regenerated[stage] != selective[stage] for stage in selective)


def test_optional_basic_qc_reuses_completed_source_stages(tmp_path: Path) -> None:
    pipeline = OfflinePipeline(tmp_path)
    pipeline.run()
    original = pipeline.generations()
    assert pipeline.run("--run_qc") == {"MAVEDB_BASIC_QC"}
    with_qc = pipeline.generations()
    assert "qc" in with_qc
    assert all(with_qc[stage] == path for stage, path in original.items())
    assert pipeline.run("--run_qc") == set()
    assert pipeline.generations() == with_qc


def _gmm_params(pipeline: OfflinePipeline) -> dict:
    return {
        "outdir": str(pipeline.output),
        "python": str(REPO / ".venv/bin/python"),
        "archive": None,
        "zenodo_url": "https://example.invalid/no-download.zip",
        "archive_sha256": None,
        "download_dir": None,
        "taxonomy": None,
        "taxonomy_url": "https://example.invalid/no-download.tar.gz",
        "processed_dir": str(pipeline.processed),
        "ingest_only": False,
        "run_gmm": True,
        "run_reports": False,
        "run_qc": False,
        "rerun": "",
        "gmm_profile": "smoke",
        "gmm_model": "flexible",
        "gmm_variants_per_batch": 50000,
        "gmm_study_ids": [],
        "gmm_max_parallel": 2,
        "gmm_fail_on_study_error": False,
        "gmm_cache_dir": str(pipeline.root / "compiled"),
    }


def _fake_batches(root: Path, plan_path: Path) -> list[Path]:
    """Make checksummed software-contract fixtures, without numerical modeling."""
    from data_sources.mavedb.analysis._gmm_pipeline import file_identity, write_json
    from data_sources.mavedb.scripts.package_gmm_outputs import (
        NATIVE_TABLE_FILENAMES,
        model_output_root,
    )

    plan = json.loads(plan_path.read_text())
    model = model_output_root(plan)
    batches = []
    for index in range(1, plan["batch_count"] + 1):
        studies = [row[1] for row in plan["assignments"] if row[0] == index]
        batch = root / f"batch-{index}"
        outputs = {}
        for name, filename in NATIVE_TABLE_FILENAMES.items():
            relative = model / f"{Path(filename).stem}{index}.tsv"
            path = batch / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(
                "dataset_id\tscore_urn\tvalue\n"
                + "".join(f"{study}\t{study}\t1\n" for study in studies)
            )
            outputs[name] = {"path": relative.as_posix(), **file_identity(path)}
        for name in ("study_diagnostics", "run_metadata", "eligibility", "exclusions"):
            suffix = "json" if name == "run_metadata" else "tsv"
            relative = model / "qc" / f"batch{index}" / f"{name}.{suffix}"
            path = batch / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("{}\n" if suffix == "json" else "value\n1\n")
            outputs[name] = {"path": relative.as_posix(), **file_identity(path)}
        write_json(
            batch / "summary.json",
            {
                "schema_version": 1,
                "status": "completed",
                "plan": file_identity(plan_path),
                "batch_index": index,
                "study_ids": studies,
                "processed_study_count": len(studies),
                "successful_study_count": len(studies),
                "failed_study_count": 0,
                "score_rows_written": len(studies),
                "failures": [],
                "outputs": outputs,
            },
        )
        batches.append(batch)
    return batches


def test_packaged_gmm_adoption_and_merge_never_schedule_fits(tmp_path: Path) -> None:
    from data_sources.mavedb.analysis._gmm_pipeline import (
        collect_batches,
        file_identity,
        write_json,
    )
    from data_sources.mavedb.scripts import pipeline_runtime as runtime
    from data_sources.mavedb.scripts.package_gmm_outputs import package_outputs

    processed = PIPELINE / "assets/gmm-smoke"
    pipeline = OfflinePipeline(tmp_path, processed=processed)
    plan_path = tmp_path / "synthetic-plan.json"
    write_json(
        plan_path,
        {
            "schema_version": 1,
            "status": "batch_plan",
            "configuration": runtime.gmm_configuration(_gmm_params(pipeline)),
            "implementation": {},
            "inputs": {
                "scores": file_identity(processed / "scores.tsv"),
                "metadata": file_identity(processed / "metadata.tsv"),
            },
            "batch_count": 1,
            "assignments": [[1, "urn:mavedb:00000001-a-1", 500]],
        },
    )
    collected = tmp_path / "synthetic-collected"
    collect_batches(
        plan_path, _fake_batches(tmp_path / "fake-batches", plan_path), collected
    )
    package_outputs(collected, pipeline.output / "gmm")
    expected_completion = (pipeline.output / "gmm/completion.json").read_bytes()

    # The only saved input is a legacy packaged bundle: no registry or work cache.
    assert pipeline.run() == set()
    adopted = pipeline.generations()
    assert set(adopted) == {"process", "gmm", "merge"}
    assert (pipeline.output / "gmm-fit/completion.json").is_file()
    assert (pipeline.output / "gmm/completion.json").read_bytes() == expected_completion
    assert pipeline.run("--rerun", "merge", "-resume") == {"PACKAGE_GMM_OUTPUTS"}
    merged = pipeline.generations()
    assert merged["gmm"] == adopted["gmm"]
    assert merged["merge"] != adopted["merge"]
    assert (pipeline.output / "gmm/completion.json").read_bytes() == expected_completion

    shutil.rmtree(pipeline.work)
    shutil.rmtree(tmp_path / ".nextflow/cache", ignore_errors=True)
    assert pipeline.run() == set()
    assert pipeline.generations() == merged


def test_checkpointed_gmm_batches_continue_without_fitting(
    tmp_path: Path, monkeypatch
) -> None:
    from data_sources.mavedb.scripts import pipeline_runtime as runtime
    from data_sources.mavedb.scripts._pipeline_cache import ResultStore

    pipeline = OfflinePipeline(tmp_path, processed=PIPELINE / "assets/gmm-smoke")
    monkeypatch.chdir(tmp_path)
    request = runtime.prepare(_gmm_params(pipeline))
    p = runtime.read_json(request)
    canonical = runtime.resolve(request, "process", {})["path"]
    inputs = {"process": canonical}
    # Real planning snapshots the current source; it never imports a sampler.
    decision = runtime.resolve(request, "gmm-plan", inputs)
    planned = tmp_path / "planned"
    source = REPO / "data_sources/mavedb"
    code = planned / "code/data_sources/mavedb"
    for relative in (
        "scripts/fit_gmm_batch.py",
        "analysis/gmm.py",
        "analysis/_gmm_batch.py",
        "analysis/_gmm_inputs.py",
        "analysis/_gmm_stan.py",
        "analysis/_gmm_pipeline.py",
    ):
        target = code / relative
        target.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(source / relative, target)
    shutil.copytree(source / "analysis/stan", code / "analysis/stan")
    result = subprocess.run(
        [
            p["python"],
            str(code / "scripts/fit_gmm_batch.py"),
            "--scores",
            str(Path(canonical) / "scores.tsv"),
            "--meta",
            str(Path(canonical) / "metadata.tsv"),
            "--list-batches",
            "--summary-json",
            str(planned / "batch_plan.json"),
            *runtime.gmm_arguments(p),
        ],
        env=os.environ | {"PYTHONDONTWRITEBYTECODE": "1"},
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        check=False,
    )
    assert result.returncode == 0, result.stdout
    plan_root = runtime.register(Path(decision["spec"]), planned)
    batches = _fake_batches(
        tmp_path / "checkpoint-fixtures", plan_root / "batch_plan.json"
    )
    store = ResultStore(pipeline.output)
    for index, batch in enumerate(batches, 1):
        inputs = {"process": canonical, "gmm-plan": str(plan_root)}
        store.commit(
            runtime.stage_key("gmm-batch", p, index),
            batch,
            runtime.settings("gmm-batch", p),
            runtime.dependencies("gmm-batch", inputs),
        )
    checkpoints = pipeline.generations()
    assert store.pending("gmm") is not None

    assert pipeline.run() == {"COLLECT_GMM_BATCHES", "PACKAGE_GMM_OUTPUTS"}
    completed = pipeline.generations()
    assert all(completed[stage] == path for stage, path in checkpoints.items())
    assert store.pending("gmm") is None
    assert pipeline.run() == set()


@pytest.mark.parametrize("operation", ["call", "acquire"])
def test_policy_failure_preserves_reason_in_nextflow_log(
    tmp_path: Path, operation: str
) -> None:
    diagnostic = "specific cache validation reason"
    (tmp_path / "lib").symlink_to(PIPELINE / "lib", target_is_directory=True)
    stub = tmp_path / "fail.py"
    stub.write_text(
        'import sys\nsys.stderr.write("MaveDB pipeline: specific cache validation reason\\n")\nsys.exit(1)\n'
    )
    engine = f"[python: {json.dumps(str(REPO / '.venv/bin/python'))}, runtime: {json.dumps(str(stub))}]"
    invocation = (
        f"MavedbCache.call({engine}, ['resolve'], [:])"
        if operation == "call"
        else f"MavedbCache.acquire({engine}, {json.dumps(str(tmp_path))})"
    )
    script = tmp_path / "main.nf"
    script.write_text("workflow {\n    " + invocation + "\n}\n")
    logfile = tmp_path / "nextflow.log"
    result = subprocess.run(
        [NEXTFLOW, "-log", str(logfile), "run", str(script), "-ansi-log", "false"],
        cwd=tmp_path,
        env=os.environ | {"NXF_OFFLINE": "true"},
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
    )
    assert result.returncode != 0
    assert diagnostic in result.stdout
    assert diagnostic in logfile.read_text()


def test_policy_stderr_does_not_corrupt_successful_json(tmp_path: Path) -> None:
    (tmp_path / "lib").symlink_to(PIPELINE / "lib", target_is_directory=True)
    stub = tmp_path / "success.py"
    stub.write_text(
        'import sys\nsys.stderr.write("INFO: reuse diagnostic\\n")\nprint(\'{"status":"completed"}\')\n'
    )
    engine = f"[python: {json.dumps(str(REPO / '.venv/bin/python'))}, runtime: {json.dumps(str(stub))}]"
    script = tmp_path / "main.nf"
    script.write_text(
        "workflow {\n    def response = MavedbCache.call("
        + engine
        + ", ['resolve'], [:])\n    assert response.status == 'completed'\n}\n"
    )
    result = subprocess.run(
        [
            NEXTFLOW,
            "-log",
            str(tmp_path / "nextflow.log"),
            "run",
            str(script),
            "-ansi-log",
            "false",
        ],
        cwd=tmp_path,
        env=os.environ | {"NXF_OFFLINE": "true"},
        stdout=subprocess.PIPE,
        stderr=subprocess.STDOUT,
        text=True,
        timeout=60,
    )
    assert result.returncode == 0, result.stdout
    assert "INFO: reuse diagnostic" in result.stdout


def test_plain_command_reuses_imported_taxonomy_without_original_work(
    tmp_path: Path,
) -> None:
    pipeline = OfflinePipeline(tmp_path)
    supplied = tmp_path / "old-work/taxcat.dmp"
    supplied.parent.mkdir()
    shutil.copyfile(FIXTURE / "taxcat.dmp", supplied)
    pipeline.taxonomy = supplied
    pipeline.run()
    original = pipeline.generations()
    shutil.rmtree(supplied.parent)
    pipeline.supply_taxonomy = False
    assert pipeline.run() == set()
    assert pipeline.generations() == original
    assert (pipeline.output / "tables/maves/singles.tsv").is_file()
