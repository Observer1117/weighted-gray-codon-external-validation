#!/usr/bin/env python3
"""Download and hash the frozen public inputs for Article II.

Public MaveDB reads require no authentication. Transcript CDS sequences are
fetched from the accession provider declared in the registry. The script saves
the exact score and metadata response bytes, then records SHA-256 digests.
"""

from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import time
from urllib.error import HTTPError, URLError
from urllib.parse import quote
from urllib.request import Request, urlopen


ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "data" / "dataset_registry.json"
RAW = ROOT / "data" / "raw"
REFERENCE = ROOT / "data" / "reference"
USER_AGENT = "weighted-gray-codon-external-validation/0.1 (research use)"


def sha256_bytes(payload: bytes) -> str:
    return hashlib.sha256(payload).hexdigest()


def fetch(url: str, *, accept: str | None = None, attempts: int = 4) -> bytes:
    headers = {"User-Agent": USER_AGENT}
    if accept:
        headers["Accept"] = accept
    error: Exception | None = None
    for attempt in range(attempts):
        try:
            request = Request(url, headers=headers)
            with urlopen(request, timeout=120) as response:
                if response.status != 200:
                    raise RuntimeError(f"HTTP {response.status} for {url}")
                return response.read()
        except (HTTPError, URLError, TimeoutError, RuntimeError) as exc:
            error = exc
            if attempt + 1 < attempts:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"failed to fetch {url}: {error}")


def write_bytes(path: Path, payload: bytes, *, refresh: bool) -> None:
    if path.exists() and not refresh:
        return
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_suffix(path.suffix + ".part")
    temporary.write_bytes(payload)
    temporary.replace(path)


def parse_fasta_cds(payload: bytes) -> str:
    text = payload.decode("utf-8")
    sequence = "".join(
        line.strip() for line in text.splitlines() if line and not line.startswith(">")
    ).upper()
    if not sequence or any(base not in "ACGT" for base in sequence):
        raise ValueError("CDS response is empty or contains non-ACGT symbols")
    return sequence


def transcript_url(accession: str, source: str) -> tuple[str, str | None]:
    if source == "Ensembl REST CDS":
        stable_id = accession.split(".")[0]
        return (
            f"https://rest.ensembl.org/sequence/id/{stable_id}?type=cds",
            "text/plain",
        )
    if source == "NCBI E-utilities CDS":
        return (
            "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi"
            f"?db=nuccore&id={quote(accession)}&rettype=fasta_cds_na&retmode=text",
            "text/plain",
        )
    raise ValueError(f"unsupported transcript source: {source}")


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--refresh",
        action="store_true",
        help="replace existing frozen downloads instead of reusing them",
    )
    args = parser.parse_args()

    registry = json.loads(REGISTRY.read_text(encoding="utf-8"))
    base_url = registry["base_url"].rstrip("/")
    RAW.mkdir(parents=True, exist_ok=True)
    REFERENCE.mkdir(parents=True, exist_ok=True)

    records: list[dict] = []
    transcript_sequences: dict[str, str] = {}

    for assay in registry["assays"]:
        assay_id = assay["assay_id"]
        urn = assay["urn"]
        encoded_urn = quote(urn, safe=":")
        metadata_url = f"{base_url}/score-sets/{encoded_urn}"
        scores_url = f"{metadata_url}/scores"
        metadata_path = RAW / f"{assay_id}.metadata.json"
        scores_path = RAW / f"{assay_id}.scores.csv"

        if args.refresh or not metadata_path.exists():
            write_bytes(metadata_path, fetch(metadata_url, accept="application/json"), refresh=True)
        if args.refresh or not scores_path.exists():
            write_bytes(scores_path, fetch(scores_url, accept="text/csv"), refresh=True)

        metadata_payload = metadata_path.read_bytes()
        scores_payload = scores_path.read_bytes()
        metadata = json.loads(metadata_payload)
        if metadata.get("urn") != urn:
            raise ValueError(f"{assay_id}: metadata URN mismatch")
        if int(metadata.get("numVariants", -1)) < 0:
            raise ValueError(f"{assay_id}: invalid numVariants")

        accession = assay["transcript"]
        if accession not in transcript_sequences:
            url, accept = transcript_url(accession, assay["transcript_source"])
            payload = fetch(url, accept=accept)
            sequence = parse_fasta_cds(payload)
            transcript_sequences[accession] = sequence
            raw_transcript_path = REFERENCE / f"{accession}.source.fasta"
            write_bytes(raw_transcript_path, payload, refresh=args.refresh)
        else:
            url, _ = transcript_url(accession, assay["transcript_source"])
            sequence = transcript_sequences[accession]
            raw_transcript_path = REFERENCE / f"{accession}.source.fasta"

        records.append(
            {
                "assay_id": assay_id,
                "gene": assay["gene"],
                "urn": urn,
                "title": metadata.get("title"),
                "published_date": metadata.get("publishedDate"),
                "publication_doi": assay["publication_doi"],
                "license": (metadata.get("license") or {}).get("shortName"),
                "num_variants_metadata": metadata.get("numVariants"),
                "metadata_file": str(metadata_path.relative_to(ROOT)),
                "metadata_sha256": sha256_bytes(metadata_payload),
                "scores_file": str(scores_path.relative_to(ROOT)),
                "scores_sha256": sha256_bytes(scores_payload),
                "transcript": accession,
                "transcript_source": assay["transcript_source"],
                "transcript_url": url,
                "transcript_source_file": str(raw_transcript_path.relative_to(ROOT)),
                "transcript_source_sha256": sha256_bytes(raw_transcript_path.read_bytes()),
                "cds_length": len(sequence),
                "cds_sha256": sha256_bytes(sequence.encode("ascii")),
            }
        )

    # Frozen standard substitution matrices from the NCBI BLAST distribution.
    matrix_urls = {
        "BLOSUM62": "https://ftp.ncbi.nih.gov/blast/matrices/BLOSUM62",
        "PAM250": "https://ftp.ncbi.nih.gov/blast/matrices/PAM250",
    }
    matrix_records = []
    for name, url in matrix_urls.items():
        path = REFERENCE / name
        if args.refresh or not path.exists():
            write_bytes(path, fetch(url, accept="text/plain"), refresh=True)
        payload = path.read_bytes()
        matrix_records.append(
            {
                "name": name,
                "url": url,
                "file": str(path.relative_to(ROOT)),
                "sha256": sha256_bytes(payload),
            }
        )

    fasta_lines = []
    for accession, sequence in sorted(transcript_sequences.items()):
        fasta_lines.extend([f">{accession} frozen_CDS", sequence])
    (REFERENCE / "transcripts_cds.fasta").write_text(
        "\n".join(fasta_lines) + "\n", encoding="ascii"
    )

    manifest = {
        "retrieved_at_utc": datetime.now(timezone.utc).isoformat(),
        "registry_sha256": sha256_bytes(REGISTRY.read_bytes()),
        "assays": records,
        "matrices": matrix_records,
    }
    (ROOT / "data" / "frozen_input_manifest.json").write_text(
        json.dumps(manifest, indent=2, sort_keys=True) + "\n", encoding="utf-8"
    )
    print(json.dumps(manifest, indent=2))


if __name__ == "__main__":
    main()
