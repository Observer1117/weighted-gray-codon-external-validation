#!/usr/bin/env python3
"""Build and verify deterministic Article II v1.0.0 artifacts."""

from __future__ import annotations

import hashlib
import json
from pathlib import Path
import shutil
import zipfile


ROOT = Path(__file__).resolve().parents[1]
OUTPUT = ROOT / "output"
PDF_OUTPUT = OUTPUT / "pdf"
PDF_NAME = "External_Validation_Weighted_Gray_Codon_Metric_Article_II_v1_0_0.pdf"
ZIP_NAME = (
    "External_Validation_Weighted_Gray_Codon_Metric_"
    "Article_II_v1_0_0_source_bundle.zip"
)
BUNDLE_ROOT = "External_Validation_Weighted_Gray_Codon_Metric_Article_II_v1_0_0"
FIXED_ZIP_TIME = (2026, 8, 1, 0, 0, 0)

EXCLUDED_DIRECTORIES = {
    ".git",
    "__pycache__",
    "output",
}
EXCLUDED_SUFFIXES = {
    ".aux",
    ".bbl",
    ".blg",
    ".fdb_latexmk",
    ".fls",
    ".log",
    ".out",
    ".part",
    ".pyc",
    ".toc",
}
EXCLUDED_FILES = {
    "manifest.json",
}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for block in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def release_files() -> list[Path]:
    files: list[Path] = []
    for path in ROOT.rglob("*"):
        if not path.is_file():
            continue
        relative = path.relative_to(ROOT)
        if any(part in EXCLUDED_DIRECTORIES for part in relative.parts):
            continue
        if path.name in EXCLUDED_FILES or path.suffix in EXCLUDED_SUFFIXES:
            continue
        files.append(path)
    return sorted(files, key=lambda item: item.relative_to(ROOT).as_posix())


def write_manifest(files: list[Path]) -> Path:
    records = [
        {
            "path": path.relative_to(ROOT).as_posix(),
            "bytes": path.stat().st_size,
            "sha256": sha256(path),
        }
        for path in files
    ]
    manifest = {
        "manifest_version": 1,
        "release": "1.0.0",
        "release_date": "2026-08-01",
        "status": "preprint; not peer reviewed",
        "title": (
            "External validation of a weighted Gray-code codon metric across "
            "saturation-genome-editing assays: a negative grouped benchmark"
        ),
        "decision": {
            "incremental_prediction_claim_supported": False,
            "predeclared_gates_passed": 1,
            "predeclared_gates_required": 5,
        },
        "files": records,
    }
    target = ROOT / "manifest.json"
    temporary = target.with_suffix(".json.part")
    temporary.write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )
    temporary.replace(target)
    return target


def copy_reader_pdf() -> Path:
    source = ROOT / "manuscript" / "article.pdf"
    if not source.is_file():
        raise FileNotFoundError("Compile manuscript/article.pdf before release.")
    PDF_OUTPUT.mkdir(parents=True, exist_ok=True)
    target = PDF_OUTPUT / PDF_NAME
    temporary = target.with_suffix(".pdf.part")
    shutil.copyfile(source, temporary)
    temporary.replace(target)
    if sha256(source) != sha256(target):
        raise RuntimeError("Reader PDF copy failed SHA-256 verification.")
    return target


def zip_info(name: str) -> zipfile.ZipInfo:
    info = zipfile.ZipInfo(name, date_time=FIXED_ZIP_TIME)
    info.compress_type = zipfile.ZIP_DEFLATED
    info.external_attr = 0o100644 << 16
    info.create_system = 3
    return info


def build_bundle(files: list[Path], manifest: Path) -> Path:
    OUTPUT.mkdir(parents=True, exist_ok=True)
    target = OUTPUT / ZIP_NAME
    temporary = target.with_suffix(".zip.part")
    members = [*files, manifest]
    with zipfile.ZipFile(
        temporary,
        mode="w",
        compression=zipfile.ZIP_DEFLATED,
        compresslevel=9,
    ) as archive:
        for path in sorted(members, key=lambda item: item.relative_to(ROOT).as_posix()):
            relative = path.relative_to(ROOT).as_posix()
            member_name = f"{BUNDLE_ROOT}/{relative}"
            archive.writestr(zip_info(member_name), path.read_bytes())
    temporary.replace(target)

    with zipfile.ZipFile(target) as archive:
        corrupt = archive.testzip()
        if corrupt is not None:
            raise RuntimeError(f"Corrupt ZIP member: {corrupt}")
        expected = {
            f"{BUNDLE_ROOT}/{path.relative_to(ROOT).as_posix()}"
            for path in members
        }
        if set(archive.namelist()) != expected:
            raise RuntimeError("ZIP membership differs from release inventory.")
    return target


def main() -> None:
    reader_pdf = copy_reader_pdf()
    files = release_files()
    manifest = write_manifest(files)
    bundle = build_bundle(files, manifest)
    print(f"reader_pdf={reader_pdf}")
    print(f"reader_pdf_sha256={sha256(reader_pdf)}")
    print(f"bundle={bundle}")
    print(f"bundle_sha256={sha256(bundle)}")
    print(f"bundle_files={len(files) + 1}")


if __name__ == "__main__":
    main()
