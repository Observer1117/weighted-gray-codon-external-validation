"""Exact reconstruction and transparent biological baselines."""

from __future__ import annotations

import json
import math
from pathlib import Path
import re
from typing import Mapping


ROOT = Path(__file__).resolve().parents[1]
AA20 = tuple("ACDEFGHIKLMNPQRSTVWY")
PURINES = frozenset(("A", "G"))
PYRIMIDINES = frozenset(("C", "T"))
EXPONENT = {"A": 0, "C": 1, "T": 2, "G": 3}
POSITION_WEIGHTS = (4, 2, 1)
SIMPLE_C_HGVS = re.compile(
    r"^(?:(?P<accession>[^:]+):)?c\.(?P<position>[1-9][0-9]*)"
    r"(?P<reference>[ACGT])>(?P<alternate>[ACGT])$"
)


def load_standard_code(
    path: Path = ROOT / "data" / "reference" / "standard_genetic_code.json",
) -> dict[str, str]:
    payload = json.loads(path.read_text(encoding="utf-8"))
    order = payload["codon_order"]
    codons = [
        "".join(parts)
        for parts in zip(order["base1"], order["base2"], order["base3"], strict=True)
    ]
    aas = payload["aas"]
    if len(codons) != 64 or len(aas) != 64:
        raise ValueError("standard genetic code must contain 64 codons")
    return dict(zip(codons, aas, strict=True))


STANDARD_CODE = load_standard_code()


def load_fasta(path: Path) -> dict[str, str]:
    records: dict[str, list[str]] = {}
    name: str | None = None
    for raw in path.read_text(encoding="ascii").splitlines():
        line = raw.strip()
        if not line:
            continue
        if line.startswith(">"):
            name = line[1:].split()[0]
            if name in records:
                raise ValueError(f"duplicate FASTA identifier {name}")
            records[name] = []
        elif name is None:
            raise ValueError("FASTA sequence before first header")
        else:
            records[name].append(line.upper())
    result = {key: "".join(parts) for key, parts in records.items()}
    for key, sequence in result.items():
        if any(base not in "ACGT" for base in sequence):
            raise ValueError(f"{key}: non-ACGT symbol in CDS")
    return result


def translate_cds(cds: str) -> str:
    if len(cds) % 3:
        raise ValueError("CDS length is not divisible by three")
    return "".join(STANDARD_CODE[cds[i : i + 3]] for i in range(0, len(cds), 3))


def parse_simple_c_hgvs(text: str) -> dict[str, str | int] | None:
    match = SIMPLE_C_HGVS.fullmatch(text.strip())
    if match is None:
        return None
    result: dict[str, str | int] = match.groupdict()
    result["position"] = int(result["position"])
    return result


def gray_pair(k: int) -> tuple[int, int]:
    q = (k % 4) ^ ((k % 4) >> 1)
    return ((q >> 1) & 1, q & 1)


def phase_sq_exact(reference: str, alternate: str) -> int:
    left = gray_pair(EXPONENT[reference])
    right = gray_pair(EXPONENT[alternate])
    return 2 * sum(a != b for a, b in zip(left, right, strict=True))


def class_difference(reference: str, alternate: str) -> int:
    return int(
        (reference in PURINES and alternate in PYRIMIDINES)
        or (reference in PYRIMIDINES and alternate in PURINES)
    )


def codon_metric(reference: str, alternate: str, codon_position: int) -> int:
    if codon_position not in (1, 2, 3):
        raise ValueError("codon position must be 1, 2, or 3")
    return POSITION_WEIGHTS[codon_position - 1] * (
        phase_sq_exact(reference, alternate)
        + class_difference(reference, alternate)
    )


def is_transition(reference: str, alternate: str) -> bool:
    return frozenset((reference, alternate)) in (
        frozenset(("A", "G")),
        frozenset(("C", "T")),
    )


def parse_ncbi_matrix(path: Path) -> dict[tuple[str, str], float]:
    lines = [
        line.strip()
        for line in path.read_text(encoding="ascii").splitlines()
        if line.strip() and not line.lstrip().startswith("#")
    ]
    header = lines[0].split()
    result: dict[tuple[str, str], float] = {}
    for line in lines[1:]:
        fields = line.split()
        row = fields[0]
        values = fields[1:]
        if len(values) != len(header):
            raise ValueError(f"invalid matrix row in {path}: {line}")
        for column, value in zip(header, values, strict=True):
            if row in AA20 and column in AA20:
                result[(row, column)] = float(value)
    expected = len(AA20) ** 2
    if len(result) != expected:
        raise ValueError(f"{path.name}: expected {expected} standard entries")
    return result


# Grantham (1974), Table 1: composition, polarity, molecular volume.
GRANTHAM_PROPERTIES: Mapping[str, tuple[float, float, float]] = {
    "A": (0.00, 8.1, 31.0),
    "R": (0.65, 10.5, 124.0),
    "N": (1.33, 11.6, 56.0),
    "D": (1.38, 13.0, 54.0),
    "C": (2.75, 5.5, 55.0),
    "Q": (0.89, 10.5, 85.0),
    "E": (0.92, 12.3, 83.0),
    "G": (0.74, 9.0, 3.0),
    "H": (0.58, 10.4, 96.0),
    "I": (0.00, 5.2, 111.0),
    "L": (0.00, 4.9, 111.0),
    "K": (0.33, 11.3, 119.0),
    "M": (0.00, 5.7, 105.0),
    "F": (0.00, 5.2, 132.0),
    "P": (0.39, 8.0, 32.5),
    "S": (1.42, 9.2, 32.0),
    "T": (0.71, 8.6, 61.0),
    "W": (0.13, 5.4, 170.0),
    "Y": (0.20, 6.2, 136.0),
    "V": (0.00, 5.9, 84.0),
}


def grantham_exact(reference_aa: str, alternate_aa: str) -> float:
    """Continuous Grantham equation using the published Table 1 properties."""
    left = GRANTHAM_PROPERTIES[reference_aa]
    right = GRANTHAM_PROPERTIES[alternate_aa]
    alpha, beta, gamma, rho = 1.833, 0.1018, 0.000399, 50.723
    return rho * math.sqrt(
        alpha * (left[0] - right[0]) ** 2
        + beta * (left[1] - right[1]) ** 2
        + gamma * (left[2] - right[2]) ** 2
    )


def local_window(protein: str, position: int, radius: int = 5) -> str:
    """Return a fixed-width one-letter window around a one-indexed site."""
    if position < 1 or position > len(protein):
        raise ValueError("protein position outside sequence")
    chars = []
    zero = position - 1
    for index in range(zero - radius, zero + radius + 1):
        chars.append(protein[index] if 0 <= index < len(protein) else "-")
    return "".join(chars)
