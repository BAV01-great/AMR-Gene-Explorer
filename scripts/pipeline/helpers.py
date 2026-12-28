
"""File, metadata, and path utilities."""

from __future__ import annotations

import csv
import hashlib
import os
import re
from pathlib import Path

from .config import (
    BASE,
    RAW,
    OLD_METADATA,
    SPECIES,
    SPECIES_FOLDER_LOOKUP,
)


def safe_filename_part(value):
    value = str(value or "").strip()
    return (
        re.sub(r"[^A-Za-z0-9]+", "_", value).strip("_")
        or "unknown"
    )


def relative_or_absolute(path):
    path = Path(path).resolve()
    try:
        return path.relative_to(BASE).as_posix()
    except ValueError:
        return str(path)


def resolve_path(value):
    path = Path(str(value)).expanduser()
    if not path.is_absolute():
        path = BASE / path
    return path.resolve()


def sha256_file(path):
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_csv(path, columns, rows):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    temporary = path.with_name(path.name + ".tmp")

    try:
        with open(temporary, "w", newline="", encoding="utf-8") as handle:
            writer = csv.DictWriter(
                handle,
                fieldnames=columns,
                extrasaction="ignore",
            )
            writer.writeheader()
            writer.writerows(rows)

        os.replace(temporary, path)

    finally:
        if temporary.exists():
            temporary.unlink()


def normalise_identifier(value):
    return "".join(
        character
        for character in str(value).casefold()
        if character.isalnum()
    )


def normalise_path(value):
    try:
        return str(Path(value).expanduser().resolve()).casefold()
    except (OSError, RuntimeError, ValueError):
        return str(value).casefold()


def clean_species(value):
    return str(value or "").strip() or "UNKNOWN"


def make_input_id(number, filename):
    return (
        f"INPUT_{number:04d}_"
        f"{safe_filename_part(Path(filename).stem)}"
    )


def species_folder_name(species):
    species = clean_species(species)

    if species == "UNKNOWN":
        return "Other_species/UNKNOWN"

    if species in SPECIES:
        return SPECIES[species]["folder"]

    return "Other_species/" + safe_filename_part(species)


def load_previous_metadata():
    records = {}

    if not OLD_METADATA.is_file():
        return records

    try:
        with open(
            OLD_METADATA,
            newline="",
            encoding="utf-8-sig",
        ) as handle:
            for row in csv.DictReader(handle):
                for field in ("fasta_path", "source_path"):
                    value = row.get(field, "")
                    if value:
                        records[
                            ("path", normalise_path(resolve_path(value)))
                        ] = row

                accession = row.get("accession", "")
                filename = row.get("fasta_filename", "")

                if accession:
                    records[
                        ("accession", accession.casefold())
                    ] = row

                if filename:
                    records[
                        ("filename", filename.casefold())
                    ] = row

    except (OSError, csv.Error) as error:
        print(f"WARNING: Previous metadata could not be read: {error}")

    return records


def find_previous_metadata(path, previous):
    match = previous.get(("path", normalise_path(path)))
    if match:
        return match

    accession_match = re.search(
        r"GCF_\d+\.\d+|GCA_\d+\.\d+",
        path.stem,
        re.IGNORECASE,
    )

    if accession_match:
        match = previous.get(
            ("accession", accession_match.group(0).casefold())
        )
        if match:
            return match

    return previous.get(("filename", path.name.casefold()), {})


def infer_species_from_raw_folder(path):
    try:
        relative = path.resolve().relative_to(RAW.resolve())
    except ValueError:
        return ""

    if not relative.parts:
        return ""

    folder = re.sub(
        r"[^a-z0-9]",
        "",
        relative.parts[0].casefold(),
    )

    return SPECIES_FOLDER_LOOKUP.get(folder, "")