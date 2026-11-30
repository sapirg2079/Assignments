
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import shutil
import subprocess
import tempfile

from Bio import Align, SeqIO
from Bio.Align import substitution_matrices
from Bio.SeqRecord import SeqRecord
from Bio.Seq import Seq

from .config import AppConfig


@dataclass
class SequenceGroup:
    group_id: str
    representative_id: str
    sequence: str
    member_ids: list[str]


@dataclass
class AlignmentOutput:
    method_used: str
    groups: list[SequenceGroup]
    labels: list[str]
    identity_matrix: list[list[float]]
    aligned_records: list[SeqRecord]
    warnings: list[str]


def group_exact_duplicates(records: list[SeqRecord]) -> list[SequenceGroup]:
    by_seq: dict[str, list[SeqRecord]] = {}
    order: list[str] = []

    for rec in records:
        seq_str = str(rec.seq).strip().upper().replace(" ", "")
        if not seq_str:
            continue
        if seq_str not in by_seq:
            by_seq[seq_str] = []
            order.append(seq_str)
        by_seq[seq_str].append(rec)

    groups: list[SequenceGroup] = []
    for idx, seq_str in enumerate(order, start=1):
        members = by_seq[seq_str]
        rep = members[0]
        member_ids = [m.id or f"rec_{i+1}" for i, m in enumerate(members)]
        groups.append(
            SequenceGroup(
                group_id=f"grp_{idx}",
                representative_id=rep.id or f"seq_{idx}",
                sequence=seq_str,
                member_ids=member_ids,
            )
        )
    return groups


def _find_tool(configured_path: str, binary_names: list[str]) -> str | None:
    if configured_path:
        p = Path(configured_path)
        if p.exists() and p.is_file():
            return str(p)
        resolved = shutil.which(configured_path)
        if resolved:
            return resolved

    for name in binary_names:
        found = shutil.which(name)
        if found:
            return found

    return None


def _pairwise_identity_from_aligned(seq_a: str, seq_b: str) -> float:
    matches = 0
    comparable = 0
    for ca, cb in zip(seq_a, seq_b):
        if ca == "-" or cb == "-":
            continue
        comparable += 1
        if ca == cb:
            matches += 1
    if comparable == 0:
        return 0.0
    return round((matches / comparable) * 100.0, 2)


def _run_external_msa(
    tool_path: str,
    tool_label: str,
    groups: list[SequenceGroup],
) -> tuple[list[SeqRecord], list[list[float]]]:
    with tempfile.TemporaryDirectory() as tmp_dir:
        tmp_path = Path(tmp_dir)
        in_fasta = tmp_path / "input.fasta"
        out_fasta = tmp_path / "aligned.fasta"

        rep_records = [
            SeqRecord(id=g.representative_id, description="", seq=Seq(g.sequence))  # type: ignore[arg-type]
            for g in groups
        ]
        SeqIO.write(rep_records, in_fasta, "fasta")

        tool_lower = Path(tool_path).name.lower()
        if "clustalo" in tool_lower:
            cmd = [
                tool_path,
                "-i",
                str(in_fasta),
                "-o",
                str(out_fasta),
                "--outfmt=fasta",
                "--force",
            ]
        else:
            # Supports both MUSCLE v3 (-in / -out) and MUSCLE v5 (-align / -output)
            cmd = [tool_path, "-align", str(in_fasta), "-output", str(out_fasta)]
            proc = subprocess.run(cmd, capture_output=True, text=True)
            if proc.returncode != 0 or not out_fasta.exists():
                cmd = [tool_path, "-in", str(in_fasta), "-out", str(out_fasta)]
                proc = subprocess.run(cmd, capture_output=True, text=True, check=True)
            aligned_list = list(SeqIO.parse(out_fasta, "fasta"))
            return aligned_list, _matrix_from_msa(aligned_list)

        subprocess.run(cmd, capture_output=True, text=True, check=True)
        aligned_list = list(SeqIO.parse(out_fasta, "fasta"))
        return aligned_list, _matrix_from_msa(aligned_list)


def _matrix_from_msa(aligned_records: list[SeqRecord]) -> list[list[float]]:
    n = len(aligned_records)
    seqs = [str(r.seq).upper() for r in aligned_records]
    matrix: list[list[float]] = [[0.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(n):
            if i == j:
                matrix[i][j] = 100.0
            else:
                matrix[i][j] = _pairwise_identity_from_aligned(seqs[i], seqs[j])
    return matrix


def _run_pairwise_blosum62(groups: list[SequenceGroup]) -> list[list[float]]:
    n = len(groups)
    seqs = [g.sequence for g in groups]
    matrix: list[list[float]] = [[0.0] * n for _ in range(n)]

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
    aligner.open_gap_score = -10.0
    aligner.extend_gap_score = -1.0

    for i in range(n):
        matrix[i][i] = 100.0
        for j in range(i + 1, n):
            alignment = next(iter(aligner.align(seqs[i], seqs[j])))
            aligned_a = str(alignment[0]).upper()
            aligned_b = str(alignment[1]).upper()
            identity = _pairwise_identity_from_aligned(aligned_a, aligned_b)
            matrix[i][j] = identity
            matrix[j][i] = identity

    return matrix


def compare_sequences(
    records: list[SeqRecord],
    config: AppConfig | None = None,
) -> AlignmentOutput:
    groups = group_exact_duplicates(records)
    warnings: list[str] = []

    if not groups:
        return AlignmentOutput(
            method_used="none",
            groups=[],
            labels=[],
            identity_matrix=[],
            aligned_records=[],
            warnings=["No non-empty sequences provided for comparison."],
        )

    labels = [
        f"{g.representative_id} (x{len(g.member_ids)})" if len(g.member_ids) > 1 else g.representative_id
        for g in groups
    ]

    if len(groups) == 1:
        single_rec = SeqRecord(
            id=groups[0].representative_id,
            description="",
            seq=groups[0].sequence,  # type: ignore[arg-type]
        )
        return AlignmentOutput(
            method_used="single_unique_sequence",
            groups=groups,
            labels=labels,
            identity_matrix=[[100.0]],
            aligned_records=[single_rec],
            warnings=["All selected sequences were identical; single unique sequence retained."],
        )

    clustalo_cfg = config.clustalo_path if config else ""
    muscle_cfg = config.muscle_path if config else ""

    clustalo_bin = _find_tool(clustalo_cfg, ["clustalo"])
    muscle_bin = _find_tool(muscle_cfg, ["muscle", "muscle3", "muscle5"])

    if clustalo_bin:
        try:
            aligned_recs, mat = _run_external_msa(clustalo_bin, "Clustal Omega", groups)
            return AlignmentOutput(
                method_used=f"Clustal Omega ({clustalo_bin})",
                groups=groups,
                labels=labels,
                identity_matrix=mat,
                aligned_records=aligned_recs,
                warnings=warnings,
            )
        except Exception as exc:
            warnings.append(f"Clustal Omega failed ({exc}); falling back to PairwiseAligner (BLOSUM62).")

    if muscle_bin:
        try:
            aligned_recs, mat = _run_external_msa(muscle_bin, "MUSCLE", groups)
            return AlignmentOutput(
                method_used=f"MUSCLE ({muscle_bin})",
                groups=groups,
                labels=labels,
                identity_matrix=mat,
                aligned_records=aligned_recs,
                warnings=warnings,
            )
        except Exception as exc:
            warnings.append(f"MUSCLE failed ({exc}); falling back to PairwiseAligner (BLOSUM62).")

    mat = _run_pairwise_blosum62(groups)
    fallback_recs = [
        SeqRecord(id=g.representative_id, description="", seq=Seq(g.sequence))  # type: ignore[arg-type]
        for g in groups
    ]
    return AlignmentOutput(
        method_used="PairwiseAligner (BLOSUM62)",
        groups=groups,
        labels=labels,
        identity_matrix=mat,
        aligned_records=fallback_recs,
        warnings=warnings,
    )
   