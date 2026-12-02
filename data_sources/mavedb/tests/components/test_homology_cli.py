"""Integration coverage for canonical metadata and native homology inputs."""

from __future__ import annotations

import json
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from data_sources.mavedb.analysis import _reference_io
from data_sources.mavedb.analysis._reference_sources import SOURCE_SCHEMA_VERSION
from data_sources.mavedb.analysis import mave_homology as homology_cli
from data_sources.mavedb.analysis._homology_inputs import load_inputs, read_metadata

CLI = Path(__file__).resolve().parents[2] / "analysis" / "mave_homology.py"


def _write(path: Path, frame: pd.DataFrame) -> Path:
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=False, na_rep="NA")
    return path


@pytest.fixture
def analysis_inputs(tmp_path: Path) -> dict[str, Path]:
    records, metadata_rows = [], []
    for urn, protein, name, values in (
        ("urn:mavedb:a1", "P1", "GENEA", [0.2, 0.6, 1.0, 1.5]),
        ("urn:mavedb:a2", "P1", "GENEA", [0.3, 0.8, 1.1, 1.4]),
        ("urn:mavedb:b", "P2", "GENEB", [0.25, 0.5, 1.05, 1.6]),
    ):
        metadata_rows.append(
            {
                "dataset_id": urn,
                "experiment_id": f"{urn}:experiment",
                "experiment_set_id": f"{urn}:study",
                "identifier_uniprot": protein,
                "target_name": name,
                "organism": "Homo sapiens" if protein == "P1" else "Mus musculus",
                "primary_analysis": "maves",
                "meta_study": False,
                "offset_uniprot": 0,
            }
        )
        for position, weight in enumerate(values, 1):
            wild_type = "S" if protein == "P2" and position == 2 else "A"
            records.append(
                {
                    "score_urn": urn,
                    "hgvs_pro": (
                        f"p.{'Ser' if wild_type == 'S' else 'Ala'}{position}Gly"
                    ),
                    "w": weight,
                    "top_model": True,
                    "model": "neut",
                }
            )
    metadata = pd.DataFrame(metadata_rows)
    metadata_path = _write(tmp_path / "metadata.tsv", metadata)
    scores = pd.DataFrame(records)
    nonselected = scores.assign(top_model=False, model="del", w=100)
    score_path = _write(
        tmp_path / "native" / "score0.tsv",
        pd.concat([scores, nonselected], ignore_index=True),
    )
    params_path = _write(
        tmp_path / "native" / "fitted_params0.tsv",
        pd.DataFrame(
            {
                "score_urn": metadata.dataset_id,
                "sigma_neut": 0.1,
                "top_model": True,
                "model": "neut",
            }
        ),
    )
    native = score_path.parent
    homology = _write(
        tmp_path / "references" / "homology.tsv",
        pd.DataFrame(
            [
                {
                    "taxonomy_level": "Mammalia",
                    "target_id": "E1",
                    "source_id": "E2",
                    "target_species": "homo_sapiens",
                    "source_species": "mus_musculus",
                    "type": "ortholog_one2one",
                    "target_align_seq": "AAAA",
                    "source_align_seq": "ASAA",
                    "target_perc_pos": 75,
                    "target_perc_id": 75,
                },
                {
                    "taxonomy_level": "Mammalia",
                    "target_id": "E2",
                    "source_id": "E1",
                    "target_species": "mus_musculus",
                    "source_species": "homo_sapiens",
                    "type": "ortholog_one2one",
                    "target_align_seq": "ASAA",
                    "source_align_seq": "AAAA",
                    "target_perc_pos": 75,
                    "target_perc_id": 75,
                },
            ]
        ),
    )
    mapping = _write(
        tmp_path / "references" / "mavedb_uniprot_to_ensembl.tsv",
        pd.DataFrame({"From": ["P1", "P2"], "To": ["E1.1", "E2.2"]}),
    )
    clinvar = _write(
        tmp_path / "clinvar.tsv",
        pd.DataFrame(
            {
                "uniprotAccessions": ["P1"] * 4,
                "clinicalSignificances": [
                    "pathogenic",
                    "likely pathogenic",
                    "benign",
                    "likely benign",
                ],
                "aminoAcidPosition": [1, 2, 3, 4],
                "referenceAminoAcid": ["A"] * 4,
                "alternateAminoAcid": ["G"] * 4,
            }
        ),
    )
    bundled_metadata = tmp_path / "references" / "metadata.tsv"
    shutil.copyfile(metadata_path, bundled_metadata)
    manifest = tmp_path / "references" / "manifest.json"

    def record(path):
        return _reference_io.file_record(path) | {
            "path": path.relative_to(manifest.parent).as_posix()
        }

    manifest.write_text(
        json.dumps(
            {
                "schema_version": SOURCE_SCHEMA_VERSION,
                "sources": {
                    "metadata": record(bundled_metadata),
                    "homology": record(homology),
                    "id_map": record(mapping),
                },
            },
            indent=2,
        )
        + "\n"
    )
    return {
        "native": native,
        "metadata": bundled_metadata,
        "homology": homology,
        "mapping": mapping,
        "clinvar": clinvar,
        "manifest": manifest,
    }


def _arguments(source: dict[str, Path], out: Path) -> tuple[str, ...]:
    return (
        "--gmm-dir",
        str(source["native"]),
        "--sources",
        str(source["manifest"]),
        "--clinvar",
        str(source["clinvar"]),
        "--out",
        str(out),
        "--no-plots",
    )


def _run(tmp_path: Path, *args: str) -> subprocess.CompletedProcess:
    return subprocess.run(
        [sys.executable, str(CLI), *map(str, args)],
        cwd=tmp_path,
        capture_output=True,
        text=True,
        timeout=90,
        check=False,
    )


def test_cli_uses_canonical_bundle_and_native_gmm_from_another_directory(
    tmp_path: Path, analysis_inputs: dict[str, Path]
) -> None:
    source = analysis_inputs
    output = tmp_path / "homology-out"
    result = _run(tmp_path, *_arguments(source, output))
    assert result.returncode == 0, result.stderr
    correlations = pd.read_csv(output / "correlations.tsv", sep="\t")
    assert len(correlations) == 6
    assert correlations.shared_variants.eq(4).all()
    assert set(correlations.gene_relationship) == {
        "Identical",
        "Ortholog (one to one)",
    }
    assert not correlations.score_urn1.eq(correlations.score_urn2).any()
    clinvar = pd.read_csv(output / "clinvar_homologs.tsv", sep="\t")
    assert set(clinvar.same_wt) == {"Same WT", "Diff. WT"}
    manifest = json.loads((output / "manifest.json").read_text())
    assert manifest["source_manifest"] == str(source["manifest"].resolve())
    assert manifest["input_coverage"]["eligible_metadata_score_sets"] == 3


def test_single_fit_reports_coverage_and_empty_results(
    tmp_path: Path, analysis_inputs: dict[str, Path]
) -> None:
    source = analysis_inputs
    for filename in ("score0.tsv", "fitted_params0.tsv"):
        path = source["native"] / filename
        frame = pd.read_csv(path, sep="\t")
        _write(path, frame.loc[frame.score_urn.eq("urn:mavedb:a1")])
    out = tmp_path / "single_fit"
    result = _run(tmp_path, *_arguments(source, out))
    assert result.returncode == 0, result.stderr
    assert "Loaded 1 fitted score set" in result.stderr
    assert "3 eligible metadata score sets" in result.stderr
    assert "at least two fitted score sets" in result.stderr
    assert "no ClinVar variants for the mapped homolog proteins" in result.stderr
    assert "Empty DataFrame" not in result.stderr
    manifest = json.loads((out / "manifest.json").read_text())
    assert manifest["input_coverage"] == {
        "eligible_metadata_score_sets": 3,
        "fitted_score_sets": 1,
        "fitted_score_urns": ["urn:mavedb:a1"],
    }
    assert manifest["tables"]["correlations"] == 0
    assert manifest["tables"]["clinvar_summary"] == 0


def test_content_cache_and_invalid_input_preserve_previous_outputs(
    tmp_path: Path, analysis_inputs: dict[str, Path]
) -> None:
    source = analysis_inputs
    out = tmp_path / "out"
    arguments = _arguments(source, out)
    result = _run(tmp_path, *arguments)
    assert result.returncode == 0, result.stderr
    assert not json.loads((out / "manifest.json").read_text())[
        "correlations_from_cache"
    ]
    result = _run(tmp_path, *arguments)
    assert result.returncode == 0, result.stderr
    assert json.loads((out / "manifest.json").read_text())["correlations_from_cache"]
    score_path = source["native"] / "score0.tsv"
    score_frame = pd.read_csv(score_path, sep="\t")
    score_frame.loc[0, "w"] = 0.9
    _write(score_path, score_frame)
    result = _run(tmp_path, *arguments)
    assert result.returncode == 0, result.stderr
    assert not json.loads((out / "manifest.json").read_text())[
        "correlations_from_cache"
    ]
    previous = (out / "correlations.tsv").read_bytes()
    source["clinvar"].write_text("wrong\tcolumns\n1\t2\n")
    result = _run(tmp_path, *arguments)
    assert result.returncode != 0
    assert (out / "correlations.tsv").read_bytes() == previous


def test_native_offsets_batches_and_selected_model_consistency(
    analysis_inputs: dict[str, Path],
) -> None:
    source = analysis_inputs
    metadata = pd.read_csv(source["metadata"], sep="\t")
    metadata["offset_uniprot"] = 10
    _write(source["metadata"], metadata)
    inputs = load_inputs(metadata=source["metadata"], gmm_dir=source["native"])
    assert len(inputs.scores) == 12
    assert inputs.scores.position.min() == 11
    assert np.isfinite(inputs.scores.w).all()
    assert inputs.scores.w.max() < 2
    for prefix in ("score", "fitted_params"):
        path = source["native"] / f"{prefix}0.tsv"
        (source["native"] / f"{prefix}1.tsv").write_bytes(path.read_bytes())
    with pytest.raises(ValueError, match="Overlapping"):
        load_inputs(metadata=source["metadata"], gmm_dir=source["native"])


def test_canonical_meta_studies_and_ambiguous_identifiers_are_excluded(
    analysis_inputs: dict[str, Path],
) -> None:
    source = analysis_inputs
    metadata = pd.read_csv(source["metadata"], sep="\t")
    metadata.loc[0, "meta_study"] = True
    metadata.loc[1, "identifier_uniprot"] = '["P1", "P2"]'
    metadata.loc[1, "target_name"] = '["A", "B"]'
    _write(source["metadata"], metadata)
    inputs = load_inputs(metadata=source["metadata"], gmm_dir=source["native"])
    assert "urn:mavedb:a1" not in set(inputs.scores.score_urn)
    assert (
        inputs.meta.set_index("score_urn").loc["urn:mavedb:a2", "identifier_uniprot"]
        is pd.NA
    )


def test_only_canonical_metadata_is_accepted(
    tmp_path: Path, analysis_inputs: dict[str, Path]
) -> None:
    legacy_path = tmp_path / "meta.tsv"
    pd.DataFrame({"score_urn": ["urn:old"], "meta_study": [False]}).to_csv(
        legacy_path, sep="\t", index=False
    )
    with pytest.raises(ValueError, match="dataset_id"):
        read_metadata(legacy_path)
    assert "--reference-root" not in homology_cli._parser().format_help()


def test_cli_skip_clinvar_removes_stale_managed_files_but_keeps_notes(
    tmp_path: Path, analysis_inputs: dict[str, Path]
) -> None:
    source = analysis_inputs
    out = tmp_path / "out"
    (out / "figures").mkdir(parents=True)
    (out / "clinvar_roc.tsv").write_text("stale\n")
    (out / "figures" / "pearson_bars.pdf").write_text("stale\n")
    (out / "notes.txt").write_text("keep\n")
    arguments = (
        "--gmm-dir",
        str(source["native"]),
        "--sources",
        str(source["manifest"]),
        "--out",
        str(out),
        "--skip-clinvar",
        "--no-plots",
    )
    result = _run(tmp_path, *arguments)
    assert result.returncode == 0, result.stderr
    assert not (out / "clinvar_roc.tsv").exists()
    assert not (out / "figures" / "pearson_bars.pdf").exists()
    assert (out / "notes.txt").read_text() == "keep\n"


@pytest.mark.parametrize("source_name", ["homology", "id_map", "metadata"])
def test_default_manifest_sources_are_verified(
    analysis_inputs: dict[str, Path], source_name: str
) -> None:
    source = analysis_inputs
    path = source["mapping"] if source_name == "id_map" else source[source_name]
    contents = path.read_text()
    if source_name == "metadata":
        changed = contents.replace("GENEA", "GENEC", 1)
    elif source_name == "homology":
        changed = contents.replace("E1", "E3", 1)
    else:
        changed = contents.replace("E1.1", "E1.2", 1)
    assert changed != contents
    path.write_text(changed)

    args = homology_cli._parser().parse_args(
        [
            "--gmm-dir",
            str(source["native"]),
            "--sources",
            str(source["manifest"]),
            "--skip-clinvar",
        ]
    )
    with pytest.raises(ValueError, match="changed since the bundle was downloaded"):
        homology_cli._resolve_paths(args)


def test_explicit_metadata_path_overrides_manifest_metadata(
    analysis_inputs: dict[str, Path], tmp_path: Path
) -> None:
    source = analysis_inputs
    alternate = tmp_path / "alternate_metadata.tsv"
    alternate.write_bytes(source["metadata"].read_bytes())
    args = homology_cli._parser().parse_args(
        [
            "--gmm-dir",
            str(source["native"]),
            "--sources",
            str(source["manifest"]),
            "--metadata",
            str(alternate),
            "--skip-clinvar",
        ]
    )
    homology_cli._resolve_paths(args)
    assert args.metadata == alternate
