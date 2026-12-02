"""Reuse policy and selective regeneration without invoking a GMM sampler."""

from __future__ import annotations

import json
import shutil
import sys
import tempfile
import unittest
import zipfile
from pathlib import Path
from unittest.mock import patch

from data_sources.mavedb.scripts import pipeline_runtime as runtime
from data_sources.mavedb.scripts._pipeline_cache import CacheError, ResultStore

ASSETS = Path(__file__).resolve().parents[2] / "pipeline/assets"


class PipelineRuntimeTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve()
        self.out = self.root / "published"
        self.store = ResultStore(self.out)
        self.counter = 0
        self.processed = self.root / "canonical"
        self.processed.mkdir()
        for name in ("scores.tsv", "metadata.tsv"):
            shutil.copyfile(ASSETS / "gmm-smoke" / name, self.processed / name)

    def params(self, **overrides) -> dict:
        return {
            "outdir": str(self.out),
            "python": sys.executable,
            "archive": None,
            "zenodo_url": "https://example.invalid/pinned.zip",
            "archive_sha256": None,
            "download_dir": None,
            "taxonomy": None,
            "taxonomy_url": "https://example.invalid/taxonomy.tar.gz",
            "reference_sources_manifest": None,
            "references_cache_dir": str(self.root / "references-cache"),
            "refresh_references": False,
            "processed_dir": None,
            "ingest_only": False,
            "run_gmm": False,
            "run_validation": False,
            "run_reports": False,
            "run_qc": False,
            "rerun": "",
            "gmm_profile": "smoke",
            "gmm_model": "flexible",
            "gmm_variants_per_batch": 50000,
            "gmm_study_ids": [],
            "gmm_max_parallel": 2,
            "gmm_fail_on_study_error": False,
            "gmm_cache_dir": str(self.root / "compiled"),
        } | overrides

    def source(self, **files: str) -> Path:
        self.counter += 1
        source = self.root / f"source-{self.counter}"
        source.mkdir()
        for relative, content in (files or {"output.tsv": "value\n1\n"}).items():
            path = source / relative
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(content)
        return source

    def save_gmm(self, p: dict) -> Path:
        return self.store.commit(
            "gmm",
            self.source(**{"batch_plan.json": "{}", "completion.json": "{}"}),
            runtime.settings("gmm", p),
            runtime.dependencies("gmm", {"process": str(self.processed)}),
        )

    def collected_outputs(self, p: dict) -> tuple[Path, Path]:
        from data_sources.mavedb.analysis._gmm_pipeline import collect_batches
        from data_sources.mavedb.scripts.package_gmm_outputs import (
            NATIVE_TABLE_FILENAMES,
            model_output_root,
        )

        plan = {
            "schema_version": 1,
            "status": "batch_plan",
            "configuration": runtime.gmm_configuration(p),
            "batch_count": 1,
            "assignments": [[1, "study-a", 1]],
        }
        plan_root = self.source(**{"batch_plan.json": json.dumps(plan)})
        batch = self.source()
        model = model_output_root(plan)
        outputs = {}
        for name, filename in NATIVE_TABLE_FILENAMES.items():
            path = batch / model / f"{Path(filename).stem}1.tsv"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("dataset_id\tscore_urn\tvalue\nstudy-a\tstudy-a\t1\n")
            outputs[name] = {
                "path": path.relative_to(batch).as_posix(),
                **runtime.file_identity(path),
            }
        for name in ("study_diagnostics", "run_metadata", "eligibility", "exclusions"):
            suffix = "json" if name == "run_metadata" else "tsv"
            path = batch / model / "qc/batch1" / f"{name}.{suffix}"
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("{}\n" if suffix == "json" else "value\n1\n")
            outputs[name] = {
                "path": path.relative_to(batch).as_posix(),
                **runtime.file_identity(path),
            }
        runtime.write_json(
            batch / "summary.json",
            {
                "schema_version": 1,
                "status": "completed",
                "plan": runtime.file_identity(plan_root / "batch_plan.json"),
                "batch_index": 1,
                "study_ids": ["study-a"],
                "processed_study_count": 1,
                "successful_study_count": 1,
                "failed_study_count": 0,
                "score_rows_written": 1,
                "failures": [],
                "outputs": outputs,
            },
        )
        collection = self.root / f"collected-{self.counter}"
        collect_batches(plan_root / "batch_plan.json", [batch], collection)
        return collection, plan_root

    def test_invalid_rerun_selectors_fail_before_starting_work(self) -> None:
        for selector in ("unknown", "gmm,typo", "all,gmm"):
            with self.subTest(selector=selector):
                with patch("subprocess.run") as execute:
                    with self.assertRaisesRegex(CacheError, "Invalid --rerun"):
                        runtime.prepare(self.params(rerun=selector))
                    execute.assert_not_called()
        self.assertIsNone(self.store.pending("gmm"))

    def test_selected_stages_enable_their_dependencies(self) -> None:
        request = runtime.prepare(self.params(rerun="reports,qc"))
        p = runtime.read_json(request)
        self.assertEqual(set(p["selected"]), {"reports", "qc"})
        self.assertEqual(
            set(p["enabled"]),
            {
                "ingest",
                "references",
                "process",
                "tables",
                "gmm",
                "merge",
                "reports",
                "qc",
            },
        )

    def validation_references(self) -> tuple[Path, Path]:
        clinvar = self.root / "clinvar.tsv"
        clinvar.write_text(
            "uniprotAccessions\tclinicalSignificances\taminoAcidPosition\t"
            "referenceAminoAcid\talternateAminoAcid\n"
        )
        gwas = self.root / "gwas.tsv"
        gwas.write_text(
            "studyId\tbeta\tpValueMantissa\tpValueExponent\tuniprotAccessions\t"
            "aminoAcidPosition\treferenceAminoAcid\talternateAminoAcid\n"
        )
        return clinvar, gwas

    def test_validation_is_opt_in_and_enables_gmm_and_merge(self) -> None:
        clinvar, gwas = self.validation_references()
        request = runtime.prepare(
            self.params(
                run_validation="true",
                validation_clinvar=str(clinvar),
                validation_gwas=str(gwas),
            )
        )
        p = runtime.read_json(request)
        self.assertEqual(
            set(p["enabled"]),
            {"ingest", "references", "process", "tables", "gmm", "merge", "validation"},
        )
        self.assertIsNotNone(self.store.pending("gmm"))

    def test_validation_references_are_checked_before_gmm_attempt(self) -> None:
        clinvar, gwas = self.validation_references()
        with self.assertRaisesRegex(CacheError, "validation_clinvar"):
            runtime.prepare(self.params(run_validation=True, validation_gwas=str(gwas)))
        self.assertIsNone(self.store.pending("gmm"))

        clinvar.write_text("wrong\theader\n")
        with self.assertRaisesRegex(CacheError, "required TSV columns"):
            runtime.prepare(
                self.params(
                    run_validation=True,
                    validation_clinvar=str(clinvar),
                    validation_gwas=str(gwas),
                )
            )
        self.assertIsNone(self.store.pending("gmm"))

        clinvar.write_text("")
        with self.assertRaisesRegex(CacheError, "is empty"):
            runtime.prepare(
                self.params(
                    run_validation=True,
                    validation_clinvar=str(clinvar),
                    validation_gwas=str(gwas),
                )
            )
        clinvar.unlink()
        clinvar.mkdir()
        with self.assertRaisesRegex(CacheError, "regular TSV file"):
            runtime.prepare(
                self.params(
                    run_validation=True,
                    validation_clinvar=str(clinvar),
                    validation_gwas=str(gwas),
                )
            )
        self.assertIsNone(self.store.pending("gmm"))

    def test_validation_dependencies_recheck_references_at_register_and_finish(
        self,
    ) -> None:
        clinvar, gwas = self.validation_references()
        params = self.params(
            run_validation=True,
            validation_clinvar=str(clinvar),
            validation_gwas=str(gwas),
            validation_no_plots="false",
            validation_formats="png,pdf",
        )
        request = runtime.prepare(params)
        merge = self.source(**{"merged.tsv": "gmm\n1\n"})
        paths = {
            "process": str(self.processed),
            "merge": str(merge),
            "clinvar": str(clinvar),
            "gwas": str(gwas),
        }
        decision = runtime.resolve(request, "validation", paths)
        spec = runtime.read_json(decision["spec"])
        self.assertEqual(
            set(spec["identities"]),
            {
                "scores.tsv",
                "metadata.tsv",
                "merge",
                "clinvar",
                "gwas",
                "implementation",
            },
        )
        self.assertIn(
            "data_sources/mavedb/pipeline/modules/validation.nf",
            spec["identities"]["implementation"],
        )
        self.assertFalse(spec["settings"]["no_plots"])
        self.assertEqual(spec["settings"]["formats"], ["png", "pdf"])

        output = self.source(**{"counts.tsv": "count\n0\n"})
        gwas.write_text(gwas.read_text() + "changed\n")
        with self.assertRaisesRegex(CacheError, "Inputs changed"):
            runtime.register(Path(decision["spec"]), output)
        self.assertIsNone(self.store.record("validation"))

        # A fresh validation run records the current reference. A later default
        # run can still detect a changed reference from saved provenance.
        request = runtime.prepare(params | {"rerun": "references"})
        decision = runtime.resolve(request, "validation", paths)
        saved = runtime.register(Path(decision["spec"]), output)
        clean_paths = {
            "process": str(self.processed),
            "merge": str(merge),
            "validation": str(saved),
        }
        runtime.finish(request, clean_paths)

        clinvar.write_text(clinvar.read_text() + "changed\n")
        with self.assertRaisesRegex(CacheError, "rerun validation"):
            runtime.finish(request, clean_paths)

    def test_rerun_all_only_selects_enabled_stages(self) -> None:
        request = runtime.prepare(self.params(rerun="all"))
        p = runtime.read_json(request)
        self.assertEqual(
            set(p["selected"]), {"ingest", "references", "process", "tables"}
        )
        self.assertNotIn("gmm", p["enabled"])
        request = runtime.prepare(self.params(rerun="all", run_gmm=True))
        p = runtime.read_json(request)
        self.assertEqual(set(p["selected"]), set(p["enabled"]))
        self.assertIn("gmm", p["selected"])
        self.assertNotIn("reports", p["selected"])

    def test_normal_source_run_includes_tables_without_an_optional_flag(self) -> None:
        request = runtime.prepare(self.params())
        self.assertEqual(
            set(runtime.read_json(request)["enabled"]),
            {"ingest", "references", "process", "tables"},
        )
        ingest = runtime.prepare(self.params(ingest_only=True))
        self.assertEqual(runtime.read_json(ingest)["enabled"], ["ingest"])

    def test_processed_gmm_input_does_not_enable_raw_or_table_stages(self) -> None:
        request = runtime.prepare(
            self.params(processed_dir=str(self.processed), run_gmm=True)
        )
        self.assertEqual(
            set(runtime.read_json(request)["enabled"]), {"process", "gmm", "merge"}
        )
        with self.assertRaisesRegex(CacheError, "--processed_dir"):
            runtime.prepare(
                self.params(processed_dir=str(self.processed), rerun="tables")
            )

    def test_existing_tables_cache_reuses_and_publishes_under_tables(self) -> None:
        raw = self.source(**{"mavedb_dump/main.json": "[]"})
        taxonomy = self.source(**{"taxcat.dmp": "known taxonomy"})
        paths = {
            "ingest": str(raw),
            "taxonomy": str(taxonomy),
            "process": str(self.processed),
        }
        existing = self.store.commit(
            "tables",
            self.source(**{"maves/singles.tsv": "score\n1\n"}),
            {},
            runtime.dependencies("tables", paths),
        )
        request = runtime.prepare(self.params())
        with patch("subprocess.run", side_effect=AssertionError("must reuse")):
            result = runtime.resolve(request, "tables", paths)
        self.assertEqual(result["path"], str(existing))
        self.assertNotIn("spec", result)
        runtime.finish(request, paths | {"tables": result["path"]})
        self.assertEqual((self.out / "tables").resolve(), existing)
        self.assertTrue((self.out / "tables/maves/singles.tsv").is_file())

    def test_incompatible_ingest_only_and_external_source_requests_fail(self) -> None:
        for changes in (
            {"ingest_only": True, "run_gmm": True},
            {"ingest_only": True, "rerun": "qc"},
            {"processed_dir": str(self.processed), "run_qc": True},
            {"processed_dir": str(self.processed), "rerun": "ingest"},
        ):
            with self.subTest(changes=changes):
                with self.assertRaises(CacheError):
                    runtime.prepare(self.params(**changes))

    def test_completed_gmm_reuses_collection_without_planning_or_fitting(self) -> None:
        p = self.params(run_gmm=True)
        saved = self.save_gmm(p)
        request = runtime.prepare(p)
        with patch("subprocess.run", side_effect=AssertionError("must reuse")):
            resolved = runtime.resolve(
                request, "gmm-plan", {"process": str(self.processed)}
            )
        self.assertEqual(resolved["path"], str(saved))
        self.assertTrue(resolved["collected"])
        self.assertNotIn("spec", resolved)
        self.assertIsNone(self.store.pending("gmm"))

    def test_external_snapshot_is_portable_and_refresh_requires_selector(self) -> None:
        params = self.params(processed_dir=str(self.processed))
        request = runtime.prepare(params)
        saved = Path(runtime.resolve(request, "process", {})["path"])
        self.assertNotEqual(saved, self.processed)
        self.assertEqual(
            (saved / "scores.tsv").read_bytes(),
            (self.processed / "scores.tsv").read_bytes(),
        )
        runtime.finish(request, {"process": str(saved)})
        (self.processed / "scores.tsv").write_text("changed input")
        with self.assertRaisesRegex(CacheError, "--rerun process"):
            runtime.resolve(runtime.prepare(params.copy()), "process", {})
        replacement = runtime.resolve(
            runtime.prepare(params | {"rerun": "process"}), "process", {}
        )
        self.assertEqual(
            (Path(replacement["path"]) / "scores.tsv").read_text(), "changed input"
        )
        shutil.rmtree(self.processed)
        reused = runtime.resolve(runtime.prepare(params.copy()), "process", {})
        self.assertEqual(reused["path"], replacement["path"])

    def test_explicit_gmm_rerun_creates_a_new_whole_stage_attempt(self) -> None:
        p = self.params(run_gmm=True)
        saved = self.save_gmm(p)
        request = runtime.prepare(self.params(rerun="gmm"))
        attempt = runtime.read_json(request)["gmm_attempt"]
        result = runtime.resolve(request, "gmm-plan", {"process": str(self.processed)})
        self.assertIn("spec", result)
        self.assertEqual(self.store.get("gmm"), saved)
        next_request = runtime.prepare(self.params(rerun="gmm"))
        self.assertNotEqual(attempt, runtime.read_json(next_request)["gmm_attempt"])

    def test_interrupted_gmm_attempt_reuses_plan_and_completed_batches(self) -> None:
        request = runtime.prepare(self.params(run_gmm=True))
        p = runtime.read_json(request)
        paths = {"process": str(self.processed)}
        plan = self.store.commit(
            runtime.stage_key("gmm-plan", p),
            self.source(**{"batch_plan.json": "{}"}),
            runtime.settings("gmm-plan", p),
            runtime.dependencies("gmm-plan", paths),
        )
        paths["gmm-plan"] = str(plan)
        batch = self.store.commit(
            runtime.stage_key("gmm-batch", p, 1),
            self.source(),
            runtime.settings("gmm-batch", p),
            runtime.dependencies("gmm-batch", paths),
        )
        resumed = runtime.prepare(self.params(run_gmm=True))
        self.assertEqual(runtime.read_json(resumed)["gmm_attempt"], p["gmm_attempt"])
        with patch("subprocess.run", side_effect=AssertionError("must reuse")):
            self.assertEqual(
                runtime.resolve(resumed, "gmm-plan", paths)["path"], str(plan)
            )
            self.assertEqual(
                runtime.resolve(resumed, "gmm-batch", paths, 1)["path"], str(batch)
            )
        self.assertIn("spec", runtime.resolve(resumed, "gmm-batch", paths, 2))

    def test_pending_replacement_collects_new_batches_instead_of_old_gmm(self) -> None:
        old = self.save_gmm(self.params(run_gmm=True))
        previous_generation = self.store.record("gmm")["generation"]
        pending = self.store.begin("gmm", rerun=True)
        request = runtime.prepare(self.params(run_gmm=True))
        self.assertEqual(runtime.read_json(request)["gmm_attempt"], pending)
        collection, plan = self.collected_outputs(self.params(run_gmm=True))
        paths = {"process": str(self.processed), "gmm-plan": str(plan)}
        result = runtime.resolve(request, "gmm", paths)
        self.assertIn("spec", result)

        with patch(
            "subprocess.run", side_effect=AssertionError("policy must not execute")
        ):
            completed = runtime.register(Path(result["spec"]), collection)
        self.assertEqual(completed, old)
        self.assertNotEqual(self.store.record("gmm")["generation"], previous_generation)
        self.assertEqual(completed, self.out / "gmm-fit")
        self.assertEqual(self.store.get("gmm"), completed)
        self.assertIsNone(self.store.pending("gmm"))

    def test_changed_gmm_settings_fail_without_execution(self) -> None:
        self.save_gmm(self.params(run_gmm=True))
        request = runtime.prepare(self.params(run_gmm=True, gmm_seed=2026))
        with patch("subprocess.run") as execute:
            with self.assertRaisesRegex(CacheError, "Settings differ"):
                runtime.resolve(request, "gmm-plan", {"process": str(self.processed)})
            execute.assert_not_called()

    def test_merge_rerun_keeps_completed_gmm_and_forces_only_packaging(self) -> None:
        from data_sources.mavedb.scripts.package_gmm_outputs import package_outputs

        p = self.params(run_gmm=True)
        collection, _ = self.collected_outputs(p)
        fitted = self.store.commit(
            "gmm",
            collection,
            runtime.settings("gmm", p),
            runtime.dependencies("gmm", {"process": str(self.processed)}),
        )
        paths = {"process": str(self.processed), "gmm": str(fitted)}
        self.store.commit(
            "merge", self.source(), {}, runtime.dependencies("merge", paths)
        )
        request = runtime.prepare(self.params(rerun="merge"))
        self.assertIsNone(self.store.pending("gmm"))
        self.assertEqual(
            runtime.resolve(request, "gmm-plan", paths)["path"], str(fitted)
        )
        result = runtime.resolve(request, "merge", paths)
        self.assertIn("spec", result)

        packaged = self.root / "repackaged"
        package_outputs(fitted, packaged)
        with patch(
            "subprocess.run", side_effect=AssertionError("policy must not execute")
        ):
            runtime.register(Path(result["spec"]), packaged)
        self.assertEqual(self.store.get("gmm"), fitted)

    def test_damaged_gmm_bundle_stops_without_fitting(self) -> None:
        p = self.params(run_gmm=True)
        fitted = self.save_gmm(p)
        request = runtime.prepare(p)
        (fitted / "completion.json").unlink()
        with patch("subprocess.run") as execute:
            with self.assertRaisesRegex(CacheError, "--rerun gmm"):
                runtime.resolve(request, "gmm-plan", {"process": str(self.processed)})
            execute.assert_not_called()

    def test_gmm_collection_identity_does_not_depend_on_internal_plan_path(
        self,
    ) -> None:
        paths = {"process": str(self.processed)}
        expected = runtime.dependencies("gmm", paths)
        paths["gmm-plan"] = str(self.source(**{"batch_plan.json": "{}"}))
        self.assertEqual(runtime.dependencies("gmm", paths), expected)
        self.assertIn("plan", runtime.dependencies("gmm-batch", paths))

    def test_source_content_changes_at_same_path_require_explicit_rerun(self) -> None:
        for stage, argument in (("ingest", "archive"), ("taxonomy", "taxonomy")):
            with self.subTest(stage=stage):
                original = self.root / f"original-{stage}"
                original.write_text("snapshot one")
                p = self.params(**{argument: str(original)})
                self.store.commit(
                    stage,
                    self.source(),
                    runtime.settings(stage, p),
                    {"source": runtime.file_identity(original)},
                )
                request = runtime.prepare(p | {"rerun": "references"})
                self.assertIn("path", runtime.resolve(request, stage, {}))
                original.write_text("snapshot two")
                with self.assertRaisesRegex(CacheError, f"--rerun {stage}"):
                    runtime.resolve(request, stage, {})

    def test_saved_source_reuses_after_original_source_file_is_removed(self) -> None:
        original = self.root / "original.zip"
        original.write_text("pinned snapshot")
        p = self.params(archive=str(original))
        saved = self.store.commit(
            "ingest",
            self.source(),
            runtime.settings("ingest", p),
            {"source": runtime.file_identity(original)},
        )
        original.unlink()
        request = runtime.prepare(p)
        self.assertEqual(runtime.resolve(request, "ingest", {})["path"], str(saved))

    def test_content_identical_generations_do_not_invalidate_consumers(self) -> None:
        first = self.store.commit("merge", self.source(), {}, {})
        first_generation = self.store.record("merge")["generation"]
        first_identity = runtime.identity(first)
        second = self.store.commit("merge", self.source(), {}, {})
        (second / "output.tsv").touch()
        self.assertEqual(first, second)
        self.assertNotEqual(self.store.record("merge")["generation"], first_generation)
        self.assertEqual(runtime.identity(second), first_identity)

    def test_changed_upstream_stops_publication_and_lists_descendants(self) -> None:
        p = self.params()
        request = runtime.prepare(p)
        paths = {"process": str(self.processed)}
        old_gmm = self.save_gmm(p)
        paths["gmm"] = str(old_gmm)
        merge = self.store.commit(
            "merge", self.source(), {}, runtime.dependencies("merge", paths)
        )
        paths["merge"] = str(merge)
        reports = self.store.commit(
            "reports", self.source(), {}, runtime.dependencies("reports", paths)
        )
        paths["reports"] = str(reports)
        runtime.finish(request, paths)
        published = self.out / "gmm"
        self.assertTrue(published.is_dir())
        self.assertFalse(published.is_symlink())
        previous = (published / "output.tsv").read_bytes()
        summary = (self.out / "pipeline_publication.json").read_bytes()
        (self.processed / "scores.tsv").write_text("changed canonical input")
        with self.assertRaisesRegex(CacheError, "--rerun") as raised:
            runtime.finish(request, paths)
        selectors = str(raised.exception).split("--rerun ", 1)[1].split(",")
        self.assertEqual(set(selectors), {"gmm", "merge", "reports"})
        self.assertEqual((published / "output.tsv").read_bytes(), previous)
        self.assertEqual((self.out / "pipeline_publication.json").read_bytes(), summary)
        self.assertEqual(published, merge)

    def test_default_and_legacy_integrated_tables_adopt_without_regeneration(
        self,
    ) -> None:
        from data_sources.mavedb.scripts.process_mavedb import process_mavedb

        fixture = ASSETS / "processing-smoke"
        raw = self.root / "raw-with-tables"
        shutil.copytree(fixture, raw / "mavedb_dump")
        runtime.write_json(
            raw / "manifest.json",
            {
                "archive_sha256": "1" * 64,
                "source": "fixture://processing-smoke",
                "counts": {"score_files": 4},
            },
        )
        taxonomy = self.root / "taxonomy-with-tables"
        taxonomy.mkdir()
        shutil.copyfile(fixture / "taxcat.dmp", taxonomy / "taxcat.dmp")
        canonical = self.root / "legacy-with-tables"
        process_mavedb(
            raw / "mavedb_dump",
            canonical,
            taxonomy_path=taxonomy / "taxcat.dmp",
            taxonomy_source="fixture://taxonomy",
            ingest_manifest_path=raw / "manifest.json",
        )
        paths = {
            "ingest": str(raw),
            "taxonomy": str(taxonomy),
            "process": str(canonical),
        }
        manifest_path = canonical / "processing_manifest.json"
        manifest = runtime.read_json(manifest_path)
        self.assertTrue(manifest["settings"]["tables"])
        for field in ("tables", "compatibility_tables"):
            with self.subTest(manifest_field=field):
                manifest["settings"] = {"audit": True, field: True}
                runtime.write_json(manifest_path, manifest)
                store = ResultStore(self.root / f"adopted-{field}")
                request = runtime.prepare(self.params(outdir=str(store.root)))
                with patch("subprocess.run", side_effect=AssertionError("must adopt")):
                    resolved = runtime.resolve(request, "tables", paths)
                self.assertIn("path", resolved)
                self.assertNotIn("spec", resolved)
                adopted = Path(resolved["path"])
                self.assertEqual(store.get("tables"), adopted)
                for name in ("singles", "doubles", "wide"):
                    relative = Path("maves") / f"{name}.tsv"
                    self.assertEqual(
                        (adopted / relative).read_bytes(),
                        (canonical / relative).read_bytes(),
                    )
                self.assertIn(
                    "adopted_processing", runtime.read_json(adopted / "completion.json")
                )

    def legacy_source_results(self):
        from data_sources.mavedb.scripts.process_mavedb import process_mavedb

        fixture = ASSETS / "processing-smoke"
        raw = self.root / "legacy-raw"
        shutil.copytree(fixture, raw / "mavedb_dump")
        runtime.write_json(
            raw / "manifest.json",
            {
                "archive_sha256": "1" * 64,
                "source": self.params()["zenodo_url"],
                "counts": {"score_files": 4},
            },
        )
        taxonomy = self.out / "references/taxonomy"
        taxonomy.mkdir(parents=True)
        shutil.copyfile(fixture / "taxcat.dmp", taxonomy / "taxcat.dmp")
        runtime.write_json(
            taxonomy / "manifest.json",
            {
                "schema_version": 1,
                "source": self.params()["taxonomy_url"],
                "path": "taxcat.dmp",
                **runtime.file_identity(taxonomy / "taxcat.dmp"),
            },
        )
        process_mavedb(
            raw / "mavedb_dump",
            self.out / "processed",
            taxonomy_path=taxonomy / "taxcat.dmp",
            taxonomy_source=self.params()["taxonomy_url"],
            ingest_manifest_path=raw / "manifest.json",
            tables=False,
        )
        return raw, taxonomy

    def test_default_command_reuses_imported_taxonomy_after_original_is_deleted(self):
        from data_sources.mavedb.scripts.download_taxonomy import DEFAULT_URL

        original = self.root / "work/old-taxonomy/taxcat.dmp"
        original.parent.mkdir(parents=True)
        original.write_text("original reference")
        identity = runtime.file_identity(original)
        snapshot = self.source(**{"taxcat.dmp": original.read_text()})
        runtime.write_json(
            snapshot / "manifest.json", {"source": str(original), **identity}
        )
        imported_params = self.params(taxonomy=str(original), taxonomy_url=DEFAULT_URL)
        saved = self.store.commit(
            "taxonomy",
            snapshot,
            runtime.settings("taxonomy", imported_params),
            {"source": identity},
        )
        original.unlink()
        request = runtime.prepare(self.params(taxonomy_url=DEFAULT_URL))
        result = runtime.resolve(request, "taxonomy", {})
        self.assertEqual(result["path"], str(saved))
        self.assertNotIn("spec", result)
        custom = runtime.prepare(
            self.params(
                taxonomy_url="https://example.invalid/changed-reference.tar.gz",
                rerun="references",
            )
        )
        with self.assertRaises(CacheError):
            runtime.resolve(custom, "taxonomy", {})
        with self.assertRaisesRegex(CacheError, "renamed to --rerun references"):
            runtime.prepare(self.params(taxonomy_url=DEFAULT_URL, rerun="taxonomy"))
        rerun = runtime.prepare(
            self.params(taxonomy_url=DEFAULT_URL, rerun="references")
        )
        decision = runtime.resolve(rerun, "references", {})
        self.assertIn("spec", decision)
        self.assertEqual(
            runtime.read_json(decision["spec"])["taxonomy_reuse"], str(saved)
        )

    def test_default_command_adopts_published_imported_reference(self):
        from data_sources.mavedb.scripts.download_taxonomy import DEFAULT_URL

        published = self.out / "references/taxonomy"
        published.mkdir(parents=True)
        (published / "taxcat.dmp").write_text("saved reference")
        runtime.write_json(
            published / "manifest.json",
            {
                "source": "/old/work/taxcat.dmp",
                **runtime.file_identity(published / "taxcat.dmp"),
            },
        )
        request = runtime.prepare(self.params(taxonomy_url=DEFAULT_URL))
        result = runtime.resolve(request, "taxonomy", {})
        self.assertIn("path", result)
        self.assertNotIn("spec", result)

    def test_legacy_taxonomy_is_adopted_before_fetching_and_processing(self):
        raw, taxonomy = self.legacy_source_results()
        request = runtime.prepare(self.params())
        decision = runtime.resolve(request, "taxonomy", {})
        self.assertIn(
            "path", decision, "Existing taxonomy must be reused, not fetched again"
        )
        self.assertNotIn("spec", decision)
        result = runtime.resolve(
            request, "process", {"ingest": str(raw), "taxonomy": decision["path"]}
        )
        self.assertIn("path", result)
        self.assertEqual(
            (Path(result["path"]) / "scores.tsv").read_bytes(),
            (self.out / "processed/scores.tsv").read_bytes(),
        )
        self.assertIsNone(self.store.record("gmm"))

    def test_restore_matching_taxonomy_uses_references_stage(self):
        raw, old_taxonomy = self.legacy_source_results()
        original_taxonomy = self.root / "original-reference"
        shutil.copytree(old_taxonomy, original_taxonomy)
        fresh = self.source(**{"taxcat.dmp": "new snapshot"})
        runtime.write_json(
            fresh / "manifest.json",
            {
                "source": self.params()["taxonomy_url"],
                **runtime.file_identity(fresh / "taxcat.dmp"),
            },
        )
        saved = self.store.commit(
            "taxonomy", fresh, runtime.settings("taxonomy", self.params()), {}
        )
        request = runtime.prepare(self.params())
        paths = {"ingest": str(raw), "taxonomy": str(saved)}
        with self.assertRaisesRegex(CacheError, "different taxonomy"):
            runtime.resolve(request, "process", paths)
        # Do not silently roll back an already registered (possibly explicit) reference.
        self.assertEqual(runtime.resolve(request, "taxonomy", {})["path"], str(saved))
        restore = runtime.prepare(
            self.params(
                taxonomy=str(original_taxonomy / "taxcat.dmp"), rerun="references"
            )
        )
        decision = runtime.resolve(restore, "references", {})
        self.assertIn("spec", decision)
        spec = runtime.read_json(decision["spec"])
        self.assertIsNone(spec["taxonomy_reuse"])
        self.assertEqual(
            spec["identities"]["taxonomy_import"],
            runtime.file_identity(original_taxonomy / "taxcat.dmp"),
        )
        self.assertIsNone(self.store.record("gmm"))

    def test_real_ingest_and_processing_are_reusable_and_tables_are_independent(
        self,
    ) -> None:
        from data_sources.mavedb.scripts.generate_tables import (
            generate_tables,
        )
        from data_sources.mavedb.scripts.ingest_mavedb_archive import ingest_archive
        from data_sources.mavedb.scripts.process_mavedb import process_mavedb

        fixture = ASSETS / "processing-smoke"
        archive = self.root / "fixture.zip"
        with zipfile.ZipFile(archive, "w") as zipped:
            for path in fixture.rglob("*"):
                if path.is_file():
                    zipped.write(path, path.relative_to(fixture))
        p = self.params(
            archive=str(archive),
            taxonomy=str(fixture / "taxcat.dmp"),
        )
        request = runtime.prepare(p)
        paths = {}
        for stage in ("ingest", "taxonomy", "process", "tables"):
            resolved = runtime.resolve(request, stage, paths)
            self.assertIn("spec", resolved)
            output = self.root / f"task-{stage}"
            if stage == "ingest":
                output = ingest_archive(archive, output, str(archive))
            elif stage == "taxonomy":
                output.mkdir()
                shutil.copyfile(fixture / "taxcat.dmp", output / "taxcat.dmp")
                runtime.write_json(
                    output / "manifest.json",
                    {
                        "source": str(fixture / "taxcat.dmp"),
                        **runtime.file_identity(output / "taxcat.dmp"),
                    },
                )
            elif stage == "process":
                process_mavedb(
                    Path(paths["ingest"]) / "mavedb_dump",
                    output,
                    taxonomy_path=Path(paths["taxonomy"]) / "taxcat.dmp",
                    taxonomy_source=str(fixture / "taxcat.dmp"),
                    ingest_manifest_path=Path(paths["ingest"]) / "manifest.json",
                    compatibility_tables=False,
                )
            else:
                generate_tables(
                    Path(paths["ingest"]) / "mavedb_dump",
                    Path(paths["process"]),
                    Path(paths["taxonomy"]) / "taxcat.dmp",
                    output,
                )
            with patch(
                "subprocess.run", side_effect=AssertionError("policy must not execute")
            ):
                paths[stage] = str(runtime.register(Path(resolved["spec"]), output))
        for name in ("singles", "doubles", "wide"):
            self.assertTrue((Path(paths["tables"]) / "maves" / f"{name}.tsv").is_file())
        manifest = Path(paths["process"]) / "processing_manifest.json"
        original = runtime.file_identity(manifest)
        resumed = runtime.prepare(p)
        with patch("subprocess.run", side_effect=AssertionError("must reuse")):
            for stage in ("ingest", "taxonomy", "process", "tables"):
                self.assertEqual(
                    runtime.resolve(resumed, stage, paths)["path"], paths[stage]
                )
        self.assertEqual(runtime.file_identity(manifest), original)

    def test_register_rejects_incomplete_outputs_without_promoting_stage(self) -> None:
        taxonomy = self.root / "source-taxonomy"
        taxonomy.write_text("known source")
        p = self.params(taxonomy=str(taxonomy))
        request = runtime.prepare(p)
        resolved = runtime.resolve(request, "taxonomy", {})
        incomplete = self.source(**{"taxcat.dmp": "partial"})
        with self.assertRaises((CacheError, OSError)):
            runtime.register(
                Path(resolved["spec"]),
                incomplete,
                required=("taxcat.dmp", "manifest.json"),
            )
        self.assertIsNone(self.store.record("taxonomy"))

    def test_register_rejects_required_paths_outside_output_directory(self) -> None:
        taxonomy = self.root / "source-taxonomy"
        taxonomy.write_text("known source")
        request = runtime.prepare(self.params(taxonomy=str(taxonomy)))
        resolved = runtime.resolve(request, "taxonomy", {})
        output = self.source(**{"taxcat.dmp": "known source"})
        for required in ("../source-taxonomy", str(taxonomy), "."):
            with self.subTest(required=required):
                with self.assertRaisesRegex(CacheError, "required regular output"):
                    runtime.register(
                        Path(resolved["spec"]), output, required=(required,)
                    )
        self.assertIsNone(self.store.record("taxonomy"))

    def test_register_rechecks_inputs_before_promoting_completed_outputs(self) -> None:
        taxonomy = self.root / "source-taxonomy"
        taxonomy.write_text("known source")
        p = self.params(taxonomy=str(taxonomy))
        request = runtime.prepare(p)
        resolved = runtime.resolve(request, "taxonomy", {})
        completed = self.source(**{"taxcat.dmp": taxonomy.read_text()})
        runtime.write_json(
            completed / "manifest.json",
            {
                "source": str(taxonomy),
                **runtime.file_identity(completed / "taxcat.dmp"),
            },
        )
        taxonomy.write_text("changed while stage was running")
        with self.assertRaisesRegex(CacheError, "Inputs changed"):
            runtime.register(Path(resolved["spec"]), completed)
        self.assertIsNone(self.store.record("taxonomy"))


if __name__ == "__main__":
    unittest.main()
