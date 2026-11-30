
from __future__ import annotations

from dataclasses import dataclass
from io import StringIO
import json
import time
from typing import Callable

from Bio import Entrez, SeqIO
from Bio.SeqRecord import SeqRecord

from .config import AppConfig


@dataclass
class ProteinSearchResult:
    uid: str
    accession: str
    title: str
    organism: str
    length: int


def configure_entrez(config: AppConfig) -> None:
    Entrez.email = config.email
    Entrez.tool = "NCBIProteinAnalyzer"
    if config.api_key:
        Entrez.api_key = config.api_key


def _build_query(
    query: str,
    organism: str = "",
    refseq_only: bool = False,
    min_length: int | None = None,
    max_length: int | None = None,
) -> str:
    parts: list[str] = []

    clean_query = query.strip()
    if clean_query:
        parts.append(f"({clean_query})")

    clean_org = organism.strip()
    if clean_org:
        parts.append(f'"{clean_org}"[Organism]')

    if refseq_only:
        parts.append("srcdb_refseq[PROP]")

    if min_length is not None or max_length is not None:
        low = min_length if min_length is not None else 0
        high = max_length if max_length is not None else 999999999
        parts.append(f"{low}:{high}[Sequence Length]")

    if not parts:
        raise ValueError("Please enter a search query or at least one filter.")

    return " AND ".join(parts)


def search_proteins(
    config: AppConfig,
    query: str,
    organism: str = "",
    refseq_only: bool = False,
    min_length: int | None = None,
    max_length: int | None = None,
    retmax: int = 100,
) -> list[ProteinSearchResult]:
    configure_entrez(config)
    term = _build_query(
        query=query,
        organism=organism,
        refseq_only=refseq_only,
        min_length=min_length,
        max_length=max_length,
    )

    with Entrez.esearch(db="protein", term=term, retmax=retmax) as handle:
        search_data = Entrez.read(handle)

    id_list = list(search_data.get("IdList") or [])
    if not id_list:
        return []

    if config.request_delay > 0:
        time.sleep(config.request_delay)

    with Entrez.esummary(
        db="protein", id=",".join(id_list), retmode="json"
    ) as handle:
        summary_raw = handle.read()

    summary_text = (
        summary_raw.decode("utf-8")
        if isinstance(summary_raw, bytes)
        else str(summary_raw)
    )
    summary_json = json.loads(summary_text)
    result_block = summary_json.get("result") or {}

    records: list[ProteinSearchResult] = []
    for uid in id_list:
        item = result_block.get(str(uid))
        if not isinstance(item, dict):
            continue

        accession = str(item.get("accessionversion") or item.get("caption") or uid)
        title = str(item.get("title") or "")
        organism_name = str(item.get("organism") or "")
        length = int(item.get("slen") or 0)

        if min_length is not None and length < min_length:
            continue
        if max_length is not None and length > max_length:
            continue

        records.append(
            ProteinSearchResult(
                uid=str(uid),
                accession=accession,
                title=title,
                organism=organism_name,
                length=length,
            )
        )

    return records


def fetch_fasta_records(
    config: AppConfig,
    ids: list[str],
    progress_callback: Callable[[int, int], None] | None = None,
) -> list[SeqRecord]:
    if not ids:
        return []

    configure_entrez(config)
    all_records: list[SeqRecord] = []
    total_batches = (len(ids) + config.batch_size - 1) // config.batch_size

    for batch_idx in range(total_batches):
        start = batch_idx * config.batch_size
        end = start + config.batch_size
        batch_ids = ids[start:end]

        with Entrez.efetch(
            db="protein",
            id=",".join(batch_ids),
            rettype="fasta",
            retmode="text",
        ) as handle:
            fasta_text = handle.read()

        text_str = (
            fasta_text.decode("utf-8")
            if isinstance(fasta_text, bytes)
            else str(fasta_text)
        )
        parsed = list(SeqIO.parse(StringIO(text_str), "fasta"))
        all_records.extend(parsed)

        if progress_callback is not None:
            progress_callback(batch_idx + 1, total_batches)

        if batch_idx < total_batches - 1 and config.request_delay > 0:
            time.sleep(config.request_delay)

    return all_records