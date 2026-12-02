"""Unified reference-stage inputs, reuse, and repair policy."""

from __future__ import annotations

import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

from data_sources.mavedb.scripts import pipeline_runtime as runtime
from data_sources.mavedb.scripts._pipeline_cache import CacheError, ResultStore

CLINVAR_HEADER = (
    "uniprotAccessions\tclinicalSignificances\taminoAcidPosition\t"
    "referenceAminoAcid\talternateAminoAcid\n"
)
GWAS_HEADER = (
    "studyId\tbeta\tpValueMantissa\tpValueExponent\tuniprotAccessions\t"
    "aminoAcidPosition\treferenceAminoAcid\talternateAminoAcid\n"
)


class ReferencesRuntimeTests(unittest.TestCase):
    def setUp(self) -> None:
        self.temporary = tempfile.TemporaryDirectory()
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve()
        self.out = self.root / "published"
        self.store = ResultStore(self.out)
        self.taxonomy = self.root / "taxcat.dmp"
        self.taxonomy.write_text("taxonomy snapshot\n")
        self.clinvar = self.root / "clinvar.tsv"
        self.clinvar.write_text(CLINVAR_HEADER)
        self.gwas = self.root / "gwas.tsv"
        self.gwas.write_text(GWAS_HEADER)

    def params(self, **overrides) -> dict:
        return {
            "outdir": str(self.out),
            "python": "python",
            "archive": None,
            "zenodo_url": "https://example.invalid/archive.zip",
            "archive_sha256": None,
            "download_dir": None,
            "taxonomy": None,
            "taxonomy_url": runtime.DEFAULT_TAXONOMY_URL,
            "reference_sources_manifest": None,
            "references_cache_dir": str(self.root / "reference-cache"),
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

    def imported_bundle(self, taxonomy_source: str | None = None) -> Path:
        bundle = self.root / f"bundle-{len(list(self.root.glob('bundle-*')))}"
        taxonomy = bundle / "taxonomy"
        variants = bundle / "variants"
        taxonomy.mkdir(parents=True)
        variants.mkdir(parents=True)
        shutil.copyfile(self.taxonomy, taxonomy / "taxcat.dmp")
        tax_identity = runtime.file_identity(taxonomy / "taxcat.dmp")
        runtime.write_json(
            taxonomy / "manifest.json",
            {
                "schema_version": 1,
                "source": taxonomy_source or str(self.taxonomy),
                "path": "taxcat.dmp",
                **tax_identity,
            },
        )
        shutil.copyfile(self.clinvar, variants / "mave_clinvar_variants.tsv")
        shutil.copyfile(self.gwas, variants / "mave_gwas_variants.tsv")
        clinvar_identity = runtime.file_identity(variants / "mave_clinvar_variants.tsv")
        gwas_identity = runtime.file_identity(variants / "mave_gwas_variants.tsv")
        runtime.write_json(
            variants / "manifest.json",
            {
                "schema_version": 1,
                "imported": True,
                "source": "paired validation TSV inputs",
                "stages": ["clinvar", "gwas"],
                "results": {
                    "clinvar": {
                        "file": "mave_clinvar_variants.tsv",
                        "rows": 0,
                        **clinvar_identity,
                    },
                    "gwas": {
                        "file": "mave_gwas_variants.tsv",
                        "rows": 0,
                        **gwas_identity,
                    },
                },
            },
        )
        runtime.write_json(
            bundle / "manifest.json",
            {
                "schema_version": 1,
                "taxonomy": {
                    "path": "taxonomy/taxcat.dmp",
                    "source": taxonomy_source or str(self.taxonomy),
                    "identity": tax_identity,
                    "manifest_identity": runtime.file_identity(
                        taxonomy / "manifest.json"
                    ),
                },
                "sources": None,
                "variants": {
                    "path": "variants",
                    "imported": True,
                    "manifest_identity": runtime.file_identity(
                        variants / "manifest.json"
                    ),
                    "clinvar": clinvar_identity,
                    "gwas": gwas_identity,
                },
            },
        )
        return bundle

    def register_imported_references(self, **overrides) -> tuple[Path, Path]:
        params = self.params(
            taxonomy=str(self.taxonomy),
            validation_clinvar=str(self.clinvar),
            validation_gwas=str(self.gwas),
            **overrides,
        )
        request = runtime.prepare(params)
        decision = runtime.resolve(request, "references", {})
        self.assertIn("spec", decision)
        saved = runtime.register(
            Path(decision["spec"]),
            self.imported_bundle(),
            required=(
                "manifest.json",
                "taxonomy/taxcat.dmp",
                "taxonomy/manifest.json",
                "variants/manifest.json",
                "variants/mave_clinvar_variants.tsv",
                "variants/mave_gwas_variants.tsv",
            ),
        )
        return saved, request

    def test_source_mode_enables_references_and_validation_imports_are_optional(self):
        request = runtime.prepare(self.params())
        payload = runtime.read_json(request)
        self.assertEqual(
            set(payload["enabled"]), {"ingest", "references", "process", "tables"}
        )
        self.assertIsNotNone(self.store.pending("references"))

        with self.assertRaisesRegex(CacheError, "must be supplied together"):
            runtime.prepare(
                self.params(run_validation=True, validation_clinvar=str(self.clinvar))
            )
        self.assertIsNone(self.store.pending("gmm"))

    def test_paired_imports_are_checked_and_registered_as_reference_inputs(self):
        params = self.params(
            taxonomy=str(self.taxonomy),
            validation_clinvar=str(self.clinvar),
            validation_gwas=str(self.gwas),
        )
        request = runtime.prepare(params)
        decision = runtime.resolve(request, "references", {})
        spec = runtime.read_json(decision["spec"])
        self.assertEqual(
            spec["identities"]["taxonomy_import"], runtime.file_identity(self.taxonomy)
        )
        self.assertEqual(
            spec["identities"]["variants_import"],
            {
                "clinvar": runtime.file_identity(self.clinvar),
                "gwas": runtime.file_identity(self.gwas),
            },
        )
        saved = runtime.register(Path(decision["spec"]), self.imported_bundle())
        self.assertEqual(saved, self.out / "references")
        self.assertIsNone(self.store.record("taxonomy"))
        self.assertEqual(self.store.record("references")["inputs"], spec["identities"])
        self.assertIsNone(self.store.pending("references"))

        resumed = runtime.prepare(self.params())
        self.assertIsNone(self.store.pending("references"))
        reused = runtime.resolve(resumed, "references", {})
        self.assertEqual(reused["path"], str(saved))
        self.assertNotIn("spec", reused)
        self.assertIsNone(self.store.pending("references"))

    def test_interrupted_reference_replacement_resumes_pending_attempt(self):
        saved, _ = self.register_imported_references()
        original_taxonomy = (saved / "taxonomy/taxcat.dmp").read_bytes()
        original_clinvar = (saved / "variants/mave_clinvar_variants.tsv").read_bytes()
        params = self.params(
            taxonomy=str(self.taxonomy),
            validation_clinvar=str(self.clinvar),
            validation_gwas=str(self.gwas),
            rerun="references",
        )
        first_request = runtime.prepare(params)
        first_payload = runtime.read_json(first_request)
        first_decision = runtime.resolve(first_request, "references", {})
        first_spec = runtime.read_json(first_decision["spec"])
        attempt = first_payload["references_attempt"]

        with self.assertRaisesRegex(CacheError, "produced no result directory"):
            runtime.register(Path(first_decision["spec"]), self.root / "not-a-bundle")
        self.assertEqual(self.store.pending("references"), attempt)
        self.assertEqual(self.store.get("references"), saved)
        self.assertEqual(
            (saved / "taxonomy/taxcat.dmp").read_bytes(), original_taxonomy
        )
        self.assertEqual(
            (saved / "variants/mave_clinvar_variants.tsv").read_bytes(),
            original_clinvar,
        )

        retry_request = runtime.prepare(
            self.params(
                taxonomy=str(self.taxonomy),
                validation_clinvar=str(self.clinvar),
                validation_gwas=str(self.gwas),
            )
        )
        retry_payload = runtime.read_json(retry_request)
        self.assertEqual(retry_payload["references_attempt"], attempt)
        retry_decision = runtime.resolve(retry_request, "references", {})
        self.assertIn("spec", retry_decision)
        retry_spec = runtime.read_json(retry_decision["spec"])
        self.assertEqual(
            retry_spec["references_component_cache"],
            first_spec["references_component_cache"],
        )
        repaired = runtime.register(
            Path(retry_decision["spec"]), self.imported_bundle()
        )
        self.assertEqual(repaired, saved)
        self.assertIsNone(self.store.pending("references"))

        cached_request = runtime.prepare(self.params())
        self.assertIsNone(self.store.pending("references"))
        cached = runtime.resolve(cached_request, "references", {})
        self.assertEqual(cached["path"], str(saved))
        self.assertIsNone(self.store.pending("references"))

    def test_refresh_replacement_resumes_only_when_refresh_is_repeated(self):
        self.register_imported_references()
        first_request = runtime.prepare(
            self.params(refresh_references=True, rerun="references")
        )
        first_payload = runtime.read_json(first_request)
        attempt = first_payload["references_attempt"]
        decision = runtime.resolve(first_request, "references", {})
        with self.assertRaisesRegex(CacheError, "produced no result directory"):
            runtime.register(Path(decision["spec"]), self.root / "not-a-bundle")

        retry_request = runtime.prepare(self.params(refresh_references=True))
        retry_payload = runtime.read_json(retry_request)
        self.assertEqual(retry_payload["references_attempt"], attempt)
        retry = runtime.resolve(retry_request, "references", {})
        self.assertIn("spec", retry)
        runtime.register(Path(retry["spec"]), self.imported_bundle())
        self.assertIsNone(self.store.pending("references"))

        with self.assertRaisesRegex(CacheError, "requires explicit --rerun references"):
            runtime.prepare(self.params(refresh_references=True))

    def test_explicit_rerun_replaces_pending_attempt_after_inputs_change(self):
        self.register_imported_references()
        first_request = runtime.prepare(
            self.params(
                taxonomy=str(self.taxonomy),
                validation_clinvar=str(self.clinvar),
                validation_gwas=str(self.gwas),
                rerun="references",
            )
        )
        first_attempt = runtime.read_json(first_request)["references_attempt"]
        decision = runtime.resolve(first_request, "references", {})
        with self.assertRaisesRegex(CacheError, "produced no result directory"):
            runtime.register(Path(decision["spec"]), self.root / "not-a-bundle")

        self.clinvar.write_text(CLINVAR_HEADER + "uniprot\tPathogenic\t1\tA\tV\n")
        replacement = runtime.prepare(
            self.params(
                taxonomy=str(self.taxonomy),
                validation_clinvar=str(self.clinvar),
                validation_gwas=str(self.gwas),
                rerun="references",
            )
        )
        replacement_attempt = runtime.read_json(replacement)["references_attempt"]
        self.assertNotEqual(replacement_attempt, first_attempt)
        self.assertEqual(self.store.pending("references"), replacement_attempt)

    def test_changed_variant_pair_only_requires_validation_rerun(self):
        saved, _ = self.register_imported_references()
        processed = self.root / "processed"
        processed.mkdir()
        (processed / "scores.tsv").write_text("id\tscore\nitem\t1\n")
        (processed / "metadata.tsv").write_text("dataset_id\tvalue\nitem\t1\n")
        merge = self.root / "merge"
        merge.mkdir()
        (merge / "merged.tsv").write_text("value\n1\n")
        validation_output = self.root / "validation-result"
        validation_output.mkdir()
        (validation_output / "result.tsv").write_text("value\n1\n")
        paths = {
            "process": str(processed),
            "merge": str(merge),
            "references": str(saved),
        }
        self.store.commit(
            "validation",
            validation_output,
            runtime.settings("validation", self.params()),
            runtime.dependencies("validation", paths),
        )

        changed_clinvar = self.root / "changed-clinvar.tsv"
        changed_clinvar.write_text(CLINVAR_HEADER + "uniprot\tPathogenic\t1\tA\tV\n")
        with self.assertRaisesRegex(CacheError, "references,validation"):
            runtime.prepare(
                self.params(
                    validation_clinvar=str(changed_clinvar),
                    validation_gwas=str(self.gwas),
                    rerun="references",
                )
            )
        self.assertIsNone(self.store.pending("gmm"))

        request = runtime.prepare(
            self.params(
                validation_clinvar=str(changed_clinvar),
                validation_gwas=str(self.gwas),
                rerun="references,validation",
            )
        )
        self.assertEqual(
            set(runtime.read_json(request)["selected"]), {"references", "validation"}
        )

    def test_explicit_pair_can_repair_corrupted_registered_variants(self):
        saved, _ = self.register_imported_references()
        corrupted = saved / "variants/mave_clinvar_variants.tsv"
        original = corrupted.read_bytes()
        previous_record = self.store.record("references")
        corrupted.write_text("damaged\n")
        params = self.params(
            taxonomy=str(self.taxonomy),
            validation_clinvar=str(self.clinvar),
            validation_gwas=str(self.gwas),
            rerun="references",
        )
        request = runtime.prepare(params)
        decision = runtime.resolve(request, "references", {})
        self.assertIn("spec", decision)

        with self.assertRaises(CacheError):
            runtime.register(Path(decision["spec"]), self.root / "not-a-bundle")
        self.assertEqual(corrupted.read_text(), "damaged\n")
        self.assertEqual(self.store.record("references"), previous_record)

        repaired = runtime.register(Path(decision["spec"]), self.imported_bundle())
        self.assertEqual(
            (repaired / "variants/mave_clinvar_variants.tsv").read_bytes(), original
        )
        self.assertEqual(self.store.get("references"), repaired)

    def test_implementation_change_does_not_force_gmm_or_process_reruns(self):
        saved, _ = self.register_imported_references()
        processed = self.root / "processed"
        processed.mkdir()
        (processed / "scores.tsv").write_text("id\tscore\nitem\t1\n")
        (processed / "metadata.tsv").write_text("dataset_id\tvalue\nitem\t1\n")
        process_result = self.store.commit(
            "process",
            processed,
            {},
            runtime.dependencies("process", {"references": str(saved)}),
        )
        gmm_source = self.root / "gmm-source"
        gmm_source.mkdir()
        (gmm_source / "batch_plan.json").write_text("{}\n")
        (gmm_source / "completion.json").write_text("{}\n")
        gmm_result = self.store.commit(
            "gmm",
            gmm_source,
            runtime.settings("gmm", self.params()),
            runtime.dependencies("gmm", {"process": str(process_result)}),
        )
        process_generation = self.store.record("process")["generation"]
        gmm_generation = self.store.record("gmm")["generation"]

        with patch.object(
            runtime,
            "implementation_identities",
            return_value={"changed": {"sha256": "0"}},
        ):
            request = runtime.prepare(self.params(run_gmm=True, rerun="references"))
        self.assertEqual(self.store.record("process")["generation"], process_generation)
        self.assertEqual(self.store.record("gmm")["generation"], gmm_generation)
        self.assertEqual(self.store.get("gmm"), gmm_result)

    def test_explicit_pair_can_repair_a_corrupt_references_completion_manifest(self):
        saved, _ = self.register_imported_references()
        (saved / "pipeline_manifest.json").write_text("corrupt completion record\n")
        request = runtime.prepare(
            self.params(
                taxonomy=str(self.taxonomy),
                validation_clinvar=str(self.clinvar),
                validation_gwas=str(self.gwas),
                rerun="references",
            )
        )
        decision = runtime.resolve(request, "references", {})
        self.assertIn("spec", decision)
        repaired = runtime.register(Path(decision["spec"]), self.imported_bundle())
        self.assertEqual(self.store.get("references"), repaired)

    def test_legacy_taxonomy_is_reused_and_public_selector_is_renamed(self):
        old = self.root / "legacy-taxonomy"
        old.mkdir()
        shutil.copyfile(self.taxonomy, old / "taxcat.dmp")
        runtime.write_json(
            old / "manifest.json",
            {
                "schema_version": 1,
                "source": str(self.taxonomy),
                "path": "taxcat.dmp",
                **runtime.file_identity(old / "taxcat.dmp"),
            },
        )
        self.store.commit("taxonomy", old, {}, {})
        request = runtime.prepare(self.params())
        decision = runtime.resolve(request, "references", {})
        spec = runtime.read_json(decision["spec"])
        self.assertEqual(spec["taxonomy_reuse"], str(self.out / "references/taxonomy"))
        with self.assertRaisesRegex(CacheError, "renamed to --rerun references"):
            runtime.prepare(self.params(rerun="taxonomy"))


if __name__ == "__main__":
    unittest.main()
