
from Bio import SeqIO
from io import StringIO

# Sample DNA sequences
fasta_data = """>sequence_1
AATTGGCC
>sequence_2
ATGCNN
>sequence_3
ATGCRY
>sequence_4
ATGCSW
>sequence_5
ATGC123
"""

VALID_BASES = set("ACGTRYSWKMBDHVN")
AMBIGUOUS_BASES = set("RYSWKMBDHVN")
UNAMBIGUOUS_BASES = set("ACGT")


def validate_sequence(sequence):

    sequence = str(sequence).upper()

    invalid_bases = sorted(set(sequence) - VALID_BASES)

    ambiguous_bases = sorted(
        set(sequence) & AMBIGUOUS_BASES
    )

    acgt_bases = [
        base for base in sequence
        if base in UNAMBIGUOUS_BASES
    ]

    gc_count = sum(
        base in "GC" for base in acgt_bases
    )

    gc_percent = (
        round(gc_count / len(acgt_bases) * 100, 2)
        if acgt_bases else None
    )

    reasons = []

    if invalid_bases:
        status = "REJECTED"
        reasons.append(
            f"Invalid nucleotide symbols: {', '.join(invalid_bases)}"
        )

    elif ambiguous_bases:
        status = "ACCEPTED_FLAGGED"
        reasons.append(
            f"Ambiguous nucleotide symbols detected: "
            f"{', '.join(ambiguous_bases)}"
        )
        reasons.append(
            "Ambiguous symbols were excluded from GC calculation."
        )

    else:
        status = "ACCEPTED"
        reasons.append("No ambiguous or invalid symbols detected.")

    return {
        "length": len(sequence),
        "ambiguous_count": sum(
            base in AMBIGUOUS_BASES for base in sequence
        ),
        "ambiguous_bases": ambiguous_bases,
        "invalid_bases": invalid_bases,
        "gc_percent": gc_percent,
        "status": status,
        "reasons": reasons
    }


def main():

    records = SeqIO.parse(
        StringIO(fasta_data), "fasta"
    )

    for record in records:

        result = validate_sequence(record.seq)

        print("\n" + "=" * 45)
        print(f"Sequence ID: {record.id}")
        print(f"Length: {result['length']}")
        print(f"Ambiguous count: {result['ambiguous_count']}")
        print(f"Ambiguous symbols: {result['ambiguous_bases']}")
        print(f"Invalid symbols: {result['invalid_bases']}")
        print(f"GC percentage: {result['gc_percent']}")
        print(f"Status: {result['status']}")

        print("Reason:")
        for reason in result["reasons"]:
            print(f"- {reason}")


if __name__ == "__main__":
    main()
