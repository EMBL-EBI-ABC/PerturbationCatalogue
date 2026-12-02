"""Small-fixture checks for assembling and checkpointing references."""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import pytest

from data_sources.mavedb.scripts import package_reference_outputs as package


def _taxonomy(directory: Path) -> Path:
    directory.mkdir(parents=True)
    taxcat = directory / "taxcat.dmp"
    taxcat.write_text("1\t|root\t|\n", encoding="utf-8")
    package._write_json(
        directory / "manifest.json",
        {
            "schema_version": 1,
            "source": "fixture",
            "path": "taxcat.dmp",
            **package.file_identity(taxcat),
        },
    )
    return directory


def _variants(directory: Path, *, imported: bool = False) -> Path:
    inputs = directory.with_name(f"{directory.name}-inputs")
    inputs.mkdir(parents=True)
    clinvar = inputs / package.CLINVAR_FILE
    clinvar.write_text(
        "uniprotAccessions\tclinicalSignificances\taminoAcidPosition\t"
        "referenceAminoAcid\talternateAminoAcid\nP1\tpathogenic\t3\tA\tG\n",
        encoding="utf-8",
    )
    gwas = inputs / package.GWAS_FILE
    gwas.write_text(
        "studyId\tbeta\tpValueMantissa\tpValueExponent\tuniprotAccessions\t"
        "aminoAcidPosition\treferenceAminoAcid\talternateAminoAcid\n"
        "study1\t0.2\t1\t-9\tP1\t3\tA\tG\n",
        encoding="utf-8",
    )
    package.import_variants(clinvar, gwas, directory)
    manifest = json.loads((directory / "manifest.json").read_text(encoding="utf-8"))
    manifest["imported"] = imported
    if not imported:
        manifest.pop("source", None)
        manifest.pop("inputs", None)
        manifest["source_manifest"] = {
            "path": "../sources/manifest.json",
            "bytes": 1,
            "sha256": "0" * 64,
        }
        manifest["source_manifest_schema_version"] = package.SOURCE_SCHEMA_VERSION
    package._write_json(directory / "manifest.json", manifest)
    shutil.rmtree(inputs)
    return directory


def _materialized_inputs(inputs: dict[str, Path], destination: Path) -> Path:
    manifest = package._validate_source_manifest(inputs["manifest"])
    source_root = inputs["manifest"].parent
    destination.mkdir(parents=True)
    for name in package.REQUIRED_SOURCES:
        record = manifest["sources"][name]
        descriptors = record.get("files", [record])
        for descriptor in descriptors:
            relative = descriptor["path"]
            source = source_root / relative
            target = destination / relative
            target.parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(source, target)
    path = destination / "manifest.json"
    package._write_json(path, manifest)
    return path


def _assemble_inputs(
    tmp_path: Path, inputs: dict[str, Path], *, imported: bool = False
):
    taxonomy = _taxonomy(tmp_path / "taxonomy")
    variants = _variants(tmp_path / "variants", imported=imported)
    return taxonomy, variants


@pytest.mark.parametrize("mode", ["generated", "retained"])
def test_generated_and_retained_modes_publish_selected_files_and_portable_manifest(
    inputs: dict[str, Path], tmp_path: Path, mode: str
) -> None:
    taxonomy, variants = _assemble_inputs(tmp_path, inputs)
    for component in (taxonomy, variants):
        (component / "pipeline_manifest.json").write_text("old registry\n")
        (component / ".pipeline-result.json").write_text("old result\n")

    output = tmp_path / "references"
    package.assemble(taxonomy, variants, output, mode, inputs["manifest"])

    source_manifest = output / "sources" / "manifest.json"
    manifest = package._validate_source_manifest(source_manifest)
    assert set(manifest["sources"]) == set(package.REQUIRED_SOURCES)
    assert "homology" not in manifest
    assert not (output / "sources" / "drug_molecule").exists()
    assert not (output / "sources" / "pockets.tsv").exists()
    descriptor = json.loads(
        (output / "variants" / "manifest.json").read_text(encoding="utf-8")
    )["source_manifest"]
    assert descriptor == {
        "path": "../sources/manifest.json",
        **package.file_identity(source_manifest),
    }
    assert not (output / "taxonomy" / "pipeline_manifest.json").exists()
    assert not (output / "taxonomy" / ".pipeline-result.json").exists()
    assert not (output / "variants" / "pipeline_manifest.json").exists()
    assert not (output / "variants" / ".pipeline-result.json").exists()


def test_external_mode_records_locator_and_raw_bundle_root(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    taxonomy, variants = _assemble_inputs(tmp_path, inputs)
    output = tmp_path / "references"
    package.assemble(
        taxonomy,
        variants,
        output,
        "external",
        inputs["manifest"],
        source_manifest_locator=inputs["manifest"],
    )

    external_path = output / "sources" / "external.json"
    external = json.loads(external_path.read_text(encoding="utf-8"))
    assert external["schema_version"] == 1
    assert external["raw_schema_version"] == package.SOURCE_SCHEMA_VERSION
    assert external["source_manifest"] == {
        "path": str(inputs["manifest"].resolve()),
        **package.file_identity(inputs["manifest"]),
    }
    assert external["source_root"] == str(inputs["manifest"].parent.resolve())
    assert set(external["sources"]) == set(package.REQUIRED_SOURCES)
    variant_source = json.loads(
        (output / "variants" / "manifest.json").read_text(encoding="utf-8")
    )["source_manifest"]
    assert variant_source == external["source_manifest"]


def test_external_source_inside_replaced_output_is_materialized_and_normalized(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    taxonomy, variants = _assemble_inputs(tmp_path, inputs)
    output = tmp_path / "references"
    old_sources = output / "sources"
    source_manifest = _materialized_inputs(inputs, old_sources)
    (old_sources / "unused.cache").write_text("not declared\n")
    (output / "previous.txt").write_text("previous complete bundle\n")

    package.assemble(
        taxonomy,
        variants,
        output,
        "external",
        source_manifest,
        replaceable_roots=[output],
        source_manifest_locator=source_manifest,
    )

    published_manifest = output / "sources" / "manifest.json"
    assert published_manifest.is_file()
    published = json.loads((output / "manifest.json").read_text(encoding="utf-8"))[
        "sources"
    ]
    assert published["manifest"] == "sources/manifest.json"
    assert published["origin_source_manifest"]["path"] == str(source_manifest.resolve())
    assert "source_manifest" not in published
    assert not (output / "sources" / "external.json").exists()
    assert not (output / "sources" / "downloads.json").exists()
    assert not (output / "sources" / "unused.cache").exists()
    assert set(package._validate_source_manifest(published_manifest)["sources"]) == set(
        package.REQUIRED_SOURCES
    )
    variant_source = json.loads(
        (output / "variants" / "manifest.json").read_text(encoding="utf-8")
    )["source_manifest"]
    assert variant_source == {
        "path": "../sources/manifest.json",
        **package.file_identity(published_manifest),
    }


def test_imported_variants_assembly_does_not_claim_raw_sources(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    taxonomy, variants = _assemble_inputs(tmp_path, inputs, imported=True)
    output = tmp_path / "references"
    package.assemble(taxonomy, variants, output, "imported", None)

    manifest = json.loads((output / "manifest.json").read_text(encoding="utf-8"))
    assert manifest["sources"] is None
    assert manifest["variants"]["imported"] is True
    assert not (output / "sources").exists()


def test_source_tamper_is_rejected_before_packaging(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    taxonomy, variants = _assemble_inputs(tmp_path, inputs)
    raw = json.loads(inputs["manifest"].read_text(encoding="utf-8"))
    coding = (
        inputs["manifest"].parent
        / raw["sources"]["coding_variants"]["files"][0]["path"]
    )
    coding.write_bytes(coding.read_bytes() + b"tampered")
    output = tmp_path / "references"

    with pytest.raises(ValueError, match="changed since"):
        package.assemble(taxonomy, variants, output, "generated", inputs["manifest"])

    assert not output.exists()


def test_checkpoint_restores_only_hash_verified_source_and_variant_bundles(
    inputs: dict[str, Path], tmp_path: Path
) -> None:
    source_bundle = tmp_path / "source-copy"
    _materialized_inputs(inputs, source_bundle)
    variants = _variants(tmp_path / "variants", imported=True)
    cache = tmp_path / "attempt"
    spec = tmp_path / "spec.json"
    spec.write_text(json.dumps({"settings": {}, "identities": {}}))

    package.checkpoint("save", "sources", cache, spec, source_bundle)
    package.checkpoint("save", "variants", cache, spec, variants)
    restored_sources = tmp_path / "restored-sources"
    restored_variants = tmp_path / "restored-variants"
    assert package.checkpoint("restore", "sources", cache, spec, restored_sources)
    assert package.checkpoint("restore", "variants", cache, spec, restored_variants)

    source_manifest = json.loads(
        (cache / "sources" / "manifest.json").read_text(encoding="utf-8")
    )
    source_file = cache / "sources" / source_manifest["sources"]["id_map"]["path"]
    source_file.write_text("tampered map\n", encoding="utf-8")
    with pytest.raises(ValueError, match="changed since"):
        package.checkpoint("restore", "sources", cache, spec, tmp_path / "bad-source")

    variant_file = cache / "variants" / package.GWAS_FILE
    variant_file.write_text(variant_file.read_text(encoding="utf-8") + "drift\n")
    with pytest.raises(ValueError, match="differs from its manifest"):
        package.checkpoint(
            "restore", "variants", cache, spec, tmp_path / "bad-variants"
        )


def test_component_checkpoint_identity_changes_only_for_its_inputs_and_code(
    tmp_path: Path,
) -> None:
    request_path = tmp_path / "request.json"
    spec_path = tmp_path / "references.json"
    spec = {
        "settings": {},
        "request": str(request_path),
        "identities": {
            "taxonomy_import": {"bytes": 1, "sha256": "a" * 64},
            "implementation": {
                "data_sources/mavedb/scripts/download_taxonomy.py": {"sha256": "1"},
                "data_sources/mavedb/scripts/download_reference_data.py": {
                    "sha256": "2"
                },
                "data_sources/mavedb/scripts/process_variant_data.py": {"sha256": "3"},
                "data_sources/mavedb/scripts/package_reference_outputs.py": {
                    "sha256": "8"
                },
                "data_sources/mavedb/analysis/_variant_data.py": {"sha256": "4"},
                "data_sources/mavedb/pipeline/modules/taxonomy.nf": {"sha256": "5"},
                "data_sources/mavedb/pipeline/modules/references_download.nf": {
                    "sha256": "6"
                },
                "data_sources/mavedb/pipeline/modules/references_prepare.nf": {
                    "sha256": "7"
                },
            },
        },
    }

    def component_ids(request: dict, current: dict | None = None) -> dict[str, str]:
        request_path.write_text(json.dumps(request), encoding="utf-8")
        spec_path.write_text(json.dumps(current or spec), encoding="utf-8")
        return {
            kind: package._checkpoint_identity(spec_path, kind)
            for kind in ("taxonomy", "sources", "variants")
        }

    request = {
        "taxonomy_url": "https://example.test/taxonomy.tar.gz",
        "coding_variants_url": "https://example.test/coding/",
        "evidence_url": "https://example.test/evidence/",
        "credible_sets_url": "https://example.test/credible/",
        "refresh_references": False,
    }
    baseline = component_ids(request)

    taxonomy_input = json.loads(json.dumps(spec))
    taxonomy_input["identities"]["taxonomy_import"]["sha256"] = "b" * 64
    changed_taxonomy = component_ids(request, taxonomy_input)
    assert changed_taxonomy["taxonomy"] != baseline["taxonomy"]
    assert changed_taxonomy["sources"] == baseline["sources"]
    assert changed_taxonomy["variants"] == baseline["variants"]

    source_request = request | {"coding_variants_url": "https://example.test/new/"}
    changed_source = component_ids(source_request)
    assert changed_source["taxonomy"] == baseline["taxonomy"]
    assert changed_source["sources"] != baseline["sources"]
    assert changed_source["variants"] != baseline["variants"]

    variant_code = json.loads(json.dumps(spec))
    variant_code["identities"]["implementation"][
        "data_sources/mavedb/scripts/process_variant_data.py"
    ]["sha256"] = "8"
    changed_variant_code = component_ids(request, variant_code)
    assert changed_variant_code["taxonomy"] == baseline["taxonomy"]
    assert changed_variant_code["sources"] == baseline["sources"]
    assert changed_variant_code["variants"] != baseline["variants"]

    source_code = json.loads(json.dumps(spec))
    source_code["identities"]["implementation"][
        "data_sources/mavedb/scripts/download_reference_data.py"
    ]["sha256"] = "9"
    changed_source_code = component_ids(request, source_code)
    assert changed_source_code["taxonomy"] == baseline["taxonomy"]
    assert changed_source_code["sources"] != baseline["sources"]
    assert changed_source_code["variants"] != baseline["variants"]

    import_spec = json.loads(json.dumps(spec))
    import_spec["identities"]["variants_import"] = {
        "clinvar": {"bytes": 1, "sha256": "a" * 64},
        "gwas": {"bytes": 1, "sha256": "b" * 64},
    }
    import_baseline = component_ids(request, import_spec)
    helper_code = json.loads(json.dumps(import_spec))
    helper_code["identities"]["implementation"][
        "data_sources/mavedb/scripts/package_reference_outputs.py"
    ]["sha256"] = "9"
    changed_helper_code = component_ids(request, helper_code)
    assert changed_helper_code["taxonomy"] != import_baseline["taxonomy"]
    assert changed_helper_code["sources"] == import_baseline["sources"]
    assert changed_helper_code["variants"] != import_baseline["variants"]

    external_sources = json.loads(json.dumps(spec))
    external_sources["identities"]["source_manifest"] = {
        "schema_version": 3,
        "sources": {"coding_variants": {"bytes": 1, "sha256": "a" * 64}},
    }
    external_base = component_ids(request, external_sources)
    external_sources["identities"]["source_manifest"]["sources"]["coding_variants"][
        "sha256"
    ] = ("b" * 64)
    external_changed = component_ids(request, external_sources)
    assert external_changed["taxonomy"] == external_base["taxonomy"]
    assert external_changed["sources"] == external_base["sources"]
    assert external_changed["variants"] != external_base["variants"]


def test_failed_reference_promotion_preserves_previous_bundle(
    inputs: dict[str, Path], tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    taxonomy, variants = _assemble_inputs(tmp_path, inputs)
    output = tmp_path / "references"
    output.mkdir()
    (output / "previous.txt").write_text("previous complete bundle\n")
    original_rename = Path.rename

    def fail_new_bundle(source: Path, destination: Path) -> Path:
        if source.name == "references" and Path(destination) == output:
            raise OSError("fixture publication failure")
        return original_rename(source, destination)

    monkeypatch.setattr(Path, "rename", fail_new_bundle)
    with pytest.raises(OSError, match="fixture publication failure"):
        package.assemble(taxonomy, variants, output, "generated", inputs["manifest"])

    assert (output / "previous.txt").read_text() == "previous complete bundle\n"
