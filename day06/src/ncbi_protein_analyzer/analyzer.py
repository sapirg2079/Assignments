
from __future__ import annotations

from dataclasses import dataclass
from Bio.Seq import Seq
from Bio.SeqRecord import SeqRecord
from Bio.SeqUtils.ProtParam import ProteinAnalysis


STANDARD_AAS: tuple[str, ...] = tuple("ACDEFGHIKLMNPQRSTVWY")
AMBIGUOUS_CHARS: tuple[str, ...] = ("X", "B", "Z", "J", "U", "O", "*")
_STANDARD_SET = set(STANDARD_AAS)
_AMBIGUOUS_SET = set(AMBIGUOUS_CHARS)


@dataclass
class ProteinProperties:
    record_id: str
    description: str
    sequence: str
    length: int
    molecular_weight_da: float | None
    molecular_weight_kda: float | None
    isoelectric_point: float | None
    gravy: float | None
    is_approximate: bool
    ambiguous_count: int
    ambiguous_breakdown: dict[str, int]
    aa_counts: dict[str, int]
    aa_percentages: dict[str, float]


def analyze_sequence(
    seq_input: str | Seq | SeqRecord,
    record_id: str = "protein",
    description: str = "",
) -> ProteinProperties:
    if isinstance(seq_input, SeqRecord):
        rec_id = seq_input.id or record_id
        desc = seq_input.description or description
        raw_seq = str(seq_input.seq)
    elif isinstance(seq_input, Seq):
        rec_id = record_id
        desc = description
        raw_seq = str(seq_input)
    else:
        rec_id = record_id
        desc = description
        raw_seq = str(seq_input)

    clean_raw = raw_seq.strip().upper().replace(" ", "").replace("\n", "")
    length = len(clean_raw)

    ambiguous_breakdown: dict[str, int] = {ch: 0 for ch in AMBIGUOUS_CHARS}
    ambiguous_count = 0
    standard_chars: list[str] = []

    for ch in clean_raw:
        if ch in _STANDARD_SET:
            standard_chars.append(ch)
        else:
            ambiguous_count += 1
            if ch in _AMBIGUOUS_SET:
                ambiguous_breakdown[ch] += 1

    is_approximate = ambiguous_count > 0
    filtered_seq = "".join(standard_chars)

    aa_counts: dict[str, int] = {aa: filtered_seq.count(aa) for aa in STANDARD_AAS}
    aa_percentages: dict[str, float] = {}

    if not filtered_seq:
        return ProteinProperties(
            record_id=rec_id,
            description=desc,
            sequence=clean_raw,
            length=length,
            molecular_weight_da=None,
            molecular_weight_kda=None,
            isoelectric_point=None,
            gravy=None,
            is_approximate=is_approximate,
            ambiguous_count=ambiguous_count,
            ambiguous_breakdown=ambiguous_breakdown,
            aa_counts=aa_counts,
            aa_percentages={aa: 0.0 for aa in STANDARD_AAS},
        )

    pa = ProteinAnalysis(filtered_seq)
    mw_da = float(pa.molecular_weight())
    mw_kda = mw_da / 1000.0
    pi = float(pa.isoelectric_point())
    gravy = float(pa.gravy())

    raw_perc = pa.amino_acids_percent
    for aa in STANDARD_AAS:
        aa_percentages[aa] = round(float(raw_perc.get(aa, 0.0)) * 100.0, 2)

    return ProteinProperties(
        record_id=rec_id,
        description=desc,
        sequence=clean_raw,
        length=length,
        molecular_weight_da=round(mw_da, 2),
        molecular_weight_kda=round(mw_kda, 3),
        isoelectric_point=round(pi, 2),
        gravy=round(gravy, 3),
        is_approximate=is_approximate,
        ambiguous_count=ambiguous_count,
        ambiguous_breakdown=ambiguous_breakdown,
        aa_counts=aa_counts,
        aa_percentages=aa_percentages,
    )


def analyze_records(records: list[SeqRecord]) -> list[ProteinProperties]:
    return [analyze_sequence(rec) for rec in records]