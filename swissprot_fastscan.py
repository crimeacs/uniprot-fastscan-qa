#!/usr/bin/env python3
# Copyright (c) 2026 European Molecular Biology Laboratory
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#    http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

"""Alignment-free UniProtKB/Swiss-Prot functional annotation rescue and pre-filter.

Complements UniFIRE's InterPro-dependent rule engines (UniRule, ARBA, PIRSR) by
transferring verified annotations from non-fragment, functionally characterized
reviewed UniProtKB/Swiss-Prot entries sharing >= ``min_identity`` (default 1.0,
i.e. 100.0% full-length ungapped identity) with query FASTA sequences.

Uses ``fastscan`` (2,048-bit SIMD k-mer shingling ``cross_bytes``) when installed
for near-exact ``min_identity < 1.0`` candidate generation, with a deterministic
pure-Python fallback so tests run without native extensions.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
from dataclasses import dataclass
from pathlib import Path
from typing import Dict, Iterable, Iterator, List, Optional, Sequence, Set, Tuple
from xml.sax.saxutils import escape as xml_escape

try:
    import fastscan as _fastscan
except ImportError:
    _fastscan = None

_FLAG_RE = re.compile(r"\b([A-Z]{2})=(.+?)(?=\s+[A-Z]{2}=|$)")
_EC_RE = re.compile(r"\(EC\s+([0-9]+\.[0-9-]+\.[0-9-]+\.[0-9n-]+)\)")
_ORF_RE = re.compile(r"^(?:uncharacterized\s+)?protein\s+c\d+orf\d+\b", re.IGNORECASE)

_UNINFORMATIVE_PREFIXES = (
    "uncharacterized protein",
    "putative uncharacterized protein",
    "hypothetical protein",
    "predicted protein",
    "unnamed protein product",
    "unknown protein",
    "upf0",
)


@dataclass(frozen=True)
class FastaRecord:
    raw_header: str
    protein_id: str
    entry_name: str
    full_name: str
    ec_numbers: Tuple[str, ...]
    gene_name: str
    organism: str
    tax_id: str
    pe_level: int
    is_fragment: bool
    sequence: str


@dataclass(frozen=True)
class SwissProtMatch:
    query_id: str
    donor: FastaRecord
    identity: float
    identical_residues: int
    alignment_length: int


def is_informative_name(name: str) -> bool:
    cleaned = name.strip()
    if not cleaned:
        return False
    low = cleaned.lower()
    if any(low.startswith(prefix) for prefix in _UNINFORMATIVE_PREFIXES):
        return False
    if _ORF_RE.match(cleaned):
        return False
    return True


def parse_fasta_header(header: str) -> Tuple[str, str, str, Tuple[str, ...], str, str, str, int, bool]:
    text = header[1:].strip() if header.startswith(">") else header.strip()
    parts = text.split("|")
    if len(parts) >= 3 and parts[0] in ("sp", "tr"):
        protein_id = parts[1].strip()
        rest = "|".join(parts[2:]).strip()
        first_space = rest.find(" ")
        if first_space == -1:
            entry_name = rest
            meta = ""
        else:
            entry_name = rest[:first_space].strip()
            meta = rest[first_space + 1 :].strip()
    elif len(parts) == 2:
        protein_id = parts[0].strip()
        rest = parts[1].strip()
        first_space = rest.find(" ")
        if first_space == -1:
            entry_name = rest
            meta = ""
        else:
            entry_name = rest[:first_space].strip()
            meta = rest[first_space + 1 :].strip()
    else:
        tokens = text.split(None, 1)
        protein_id = tokens[0] if tokens else ""
        entry_name = protein_id
        meta = tokens[1].strip() if len(tokens) > 1 else ""

    flags: Dict[str, str] = {}
    first_flag_pos: Optional[int] = None
    for match in _FLAG_RE.finditer(meta):
        if first_flag_pos is None:
            first_flag_pos = match.start()
        flags[match.group(1)] = match.group(2).strip()

    desc = meta[:first_flag_pos].strip() if first_flag_pos is not None else meta.strip()
    is_fragment = "(fragment)" in desc.lower() or "(fragments)" in desc.lower()
    desc = re.sub(r"\s*\(Fragments?\)\s*", " ", desc, flags=re.IGNORECASE).strip()

    ec_numbers = tuple(_EC_RE.findall(desc))
    full_name = _EC_RE.sub("", desc).strip()
    full_name = re.sub(r"\s{2,}", " ", full_name)

    gene_raw = flags.get("GN", "")
    gene_name = re.split(r"[,\s;]+", gene_raw)[0].strip() if gene_raw else ""
    organism = flags.get("OS", "")
    tax_raw = flags.get("OX", "")
    tax_id = re.split(r"[,\s]+", tax_raw)[0].strip() if tax_raw else ""
    try:
        pe_level = int(flags.get("PE", "5").split()[0])
    except ValueError:
        pe_level = 5

    return protein_id, entry_name, full_name, ec_numbers, gene_name, organism, tax_id, pe_level, is_fragment


def iter_fasta(path: Path) -> Iterator[FastaRecord]:
    opener = gzip.open if str(path).endswith(".gz") else open
    header: Optional[str] = None
    chunks: List[str] = []
    with opener(path, "rt", encoding="utf-8", errors="replace") as handle:
        for raw_line in handle:
            line = raw_line.strip()
            if not line:
                continue
            if line.startswith(">"):
                if header is not None:
                    seq = "".join(chunks).upper()
                    pid, ename, fname, ecs, gname, org, tax, pe, frag = parse_fasta_header(header)
                    yield FastaRecord(header, pid, ename, fname, ecs, gname, org, tax, pe, frag, seq)
                header = line
                chunks = []
            else:
                chunks.append(line)
        if header is not None:
            seq = "".join(chunks).upper()
            pid, ename, fname, ecs, gname, org, tax, pe, frag = parse_fasta_header(header)
            yield FastaRecord(header, pid, ename, fname, ecs, gname, org, tax, pe, frag, seq)


def _donor_rank(rec: FastaRecord) -> Tuple[int, int, int, str]:
    return (rec.pe_level, 0 if rec.gene_name else 1, 0 if rec.tax_id == "9606" else 1, rec.protein_id)


def _char_5gram_sketch(seq: str) -> bytes:
    spaced = " ".join(seq[i : i + 5] for i in range(max(1, len(seq) - 4)))
    return bytes(_fastscan.oph_sketch(spaced, ngram=1))


def match_queries_against_swissprot(
    queries: Sequence[FastaRecord],
    swissprot_records: Iterable[FastaRecord],
    min_identity: float = 1.0,
    threads: int = 0,
) -> List[SwissProtMatch]:
    if not (0.90 <= min_identity <= 1.0):
        raise ValueError(f"min_identity must be between 0.90 and 1.0, got {min_identity}")

    exact_index: Dict[str, FastaRecord] = {}
    by_length: Dict[int, List[FastaRecord]] = {}

    for rec in swissprot_records:
        if rec.is_fragment or len(rec.sequence) < 15 or not is_informative_name(rec.full_name):
            continue
        existing = exact_index.get(rec.sequence)
        if existing is None or _donor_rank(rec) < _donor_rank(existing):
            exact_index[rec.sequence] = rec
        if min_identity < 1.0:
            by_length.setdefault(len(rec.sequence), []).append(rec)

    matches: List[SwissProtMatch] = []
    unresolved: List[FastaRecord] = []

    for q in queries:
        if not q.sequence:
            continue
        donor = exact_index.get(q.sequence)
        if donor is not None:
            matches.append(SwissProtMatch(q.protein_id, donor, 1.0, len(q.sequence), len(q.sequence)))
        elif min_identity < 1.0:
            unresolved.append(q)

    if unresolved and min_identity < 1.0:
        unique_donors = sorted(exact_index.values(), key=_donor_rank)
        if _fastscan is not None and len(unresolved) * len(unique_donors) >= 50_000:
            # Estimate lower-bound 5-aa Jaccard threshold from residue identity: J >= (1 - 5*(1 - id))
            kmer_j = max(0.55, 1.0 - 5.5 * (1.0 - min_identity))
            donor_buf = bytearray()
            for d in unique_donors:
                donor_buf.extend(_char_5gram_sketch(d.sequence))
            query_buf = bytearray()
            for q in unresolved:
                query_buf.extend(_char_5gram_sketch(q.sequence))
            raw_hits = _fastscan.cross_bytes(bytes(query_buf), bytes(donor_buf), similarity=kmer_j, threads=threads)
            cand_by_q: Dict[int, List[int]] = {}
            for qi, di, _ in raw_hits:
                cand_by_q.setdefault(int(qi), []).append(int(di))
            for qi, q in enumerate(unresolved):
                best: Optional[Tuple[float, Tuple[int, int, str], int, FastaRecord]] = None
                qlen = len(q.sequence)
                for di in cand_by_q.get(qi, ()):
                    d = unique_donors[di]
                    if len(d.sequence) != qlen:
                        continue
                    same = sum(1 for a, b in zip(q.sequence, d.sequence) if a == b)
                    ident = same / qlen
                    if ident + 1e-12 >= min_identity:
                        cand_key = (-ident, _donor_rank(d), same, d)
                        if best is None or cand_key[:2] < best[:2]:
                            best = cand_key
                if best is not None:
                    matches.append(SwissProtMatch(q.protein_id, best[3], -best[0], best[2], qlen))
        else:
            # Exact deterministic fallback grouped by sequence length + anchor 5-mers
            for q in unresolved:
                qlen = len(q.sequence)
                same_len = by_length.get(qlen, ())
                if not same_len:
                    continue
                max_mismatches = int((1.0 - min_identity) * qlen + 1e-9)
                # Pigeonhole principle: splitting into (max_mismatches + 1) blocks guarantees >=1 exact block
                num_blocks = min(max_mismatches + 1, max(1, qlen // 5))
                block_w = max(1, qlen // num_blocks)
                anchors = {(b, q.sequence[b * block_w : (b + 1) * block_w]) for b in range(num_blocks)}
                best_f: Optional[Tuple[float, Tuple[int, int, str], int, FastaRecord]] = None
                for d in same_len:
                    if not any(d.sequence[b * block_w : (b + 1) * block_w] == seg for b, seg in anchors):
                        continue
                    same = sum(1 for a, b in zip(q.sequence, d.sequence) if a == b)
                    ident = same / qlen
                    if ident + 1e-12 >= min_identity:
                        cand_key = (-ident, _donor_rank(d), same, d)
                        if best_f is None or cand_key[:2] < best_f[:2]:
                            best_f = cand_key
                if best_f is not None:
                    matches.append(SwissProtMatch(q.protein_id, best_f[3], -best_f[0], best_f[2], qlen))

    return matches


def annotations_for_match(m: SwissProtMatch) -> List[Tuple[str, str, str, str]]:
    """Returns ``(evidence, protein_id, annotation_type, value)`` tuples matching UniFIRE's schema."""
    evidence = f"SwissProt:{m.donor.protein_id}"
    rows = [(evidence, m.query_id, "protein.recommendedName.fullName", m.donor.full_name)]
    for ec in m.donor.ec_numbers:
        rows.append((evidence, m.query_id, "protein.recommendedName.ecNumber", ec))
    if m.donor.gene_name:
        rows.append((evidence, m.query_id, "gene.name.primary", m.donor.gene_name))
    pct = m.identity * 100.0
    rows.append(
        (
            evidence,
            m.query_id,
            "comment.similarity",
            f"{pct:.2f}% full-length sequence identity ({m.identical_residues}/{m.alignment_length} aa) "
            f"to reviewed UniProtKB/Swiss-Prot sp|{m.donor.protein_id}|{m.donor.entry_name}",
        )
    )
    return rows


def write_predictions(matches: Sequence[SwissProtMatch], output_path: Path, output_format: str) -> int:
    fmt = output_format.upper()
    if fmt not in ("TSV", "XML"):
        raise ValueError(f"Unsupported output format: {output_format}")

    facts: List[Tuple[str, str, str, str]] = []
    for m in matches:
        facts.extend(annotations_for_match(m))

    output_path.parent.mkdir(parents=True, exist_ok=True)
    if fmt == "TSV":
        with open(output_path, "w", encoding="utf-8") as out:
            out.write("Evidence\tProteinId\tAnnotationType\tValue\tStart\tEnd\n")
            for ev, pid, atype, val in facts:
                clean_val = val.replace("\t", " ").replace("\n", " ")
                out.write(f"{ev}\t{pid}\t{atype}\t{clean_val}\t\t\n")
    else:
        with open(output_path, "w", encoding="utf-8") as out:
            out.write('<?xml version="1.0" ?>\n')
            out.write(
                '<facts xmlns="http://uniprot.org/urml/facts" '
                'xmlns:xsi="http://www.w3.org/2001/XMLSchema-instance">\n'
            )
            for ev, pid, atype, val in facts:
                out.write('  <fact xsi:type="ProteinAnnotation">\n')
                out.write(f"    <protein>{xml_escape(pid)}</protein>\n")
                out.write(f"    <evidence>{xml_escape(ev)}</evidence>\n")
                out.write(f"    <type>{xml_escape(atype)}</type>\n")
                out.write(f"    <value>{xml_escape(val)}</value>\n")
                out.write("  </fact>\n")
            out.write("</facts>\n")
    return len(facts)


def write_unmatched_fasta(queries: Sequence[FastaRecord], matched_ids: Set[str], out_fasta: Path) -> int:
    out_fasta.parent.mkdir(parents=True, exist_ok=True)
    kept = 0
    with open(out_fasta, "w", encoding="utf-8") as out:
        for q in queries:
            if q.protein_id in matched_ids:
                continue
            kept += 1
            header = q.raw_header if q.raw_header.startswith(">") else f">{q.raw_header}"
            out.write(f"{header}\n")
            for i in range(0, len(q.sequence), 60):
                out.write(f"{q.sequence[i : i + 60]}\n")
    return kept


def audit_swissprot_release(swissprot_fasta: Path) -> List[Dict[str, object]]:
    """Release-freeze QA: finds reviewed 'Uncharacterized' Swiss-Prot entries 100% identical to named entries."""
    records = [r for r in iter_fasta(swissprot_fasta) if not r.is_fragment and len(r.sequence) >= 15]
    informative: Dict[str, FastaRecord] = {}
    for rec in records:
        if is_informative_name(rec.full_name):
            cur = informative.get(rec.sequence)
            if cur is None or _donor_rank(rec) < _donor_rank(cur):
                informative[rec.sequence] = rec

    findings: List[Dict[str, object]] = []
    for rec in records:
        if not is_informative_name(rec.full_name) and rec.sequence in informative:
            donor = informative[rec.sequence]
            findings.append(
                {
                    "issue": "STRANDED_UNCHARACTERIZED_SWISSPROT",
                    "stranded_accession": rec.protein_id,
                    "stranded_entry": rec.entry_name,
                    "stranded_name": rec.full_name,
                    "stranded_organism": rec.organism,
                    "donor_accession": donor.protein_id,
                    "donor_entry": donor.entry_name,
                    "recommended_name": donor.full_name,
                    "recommended_gene": donor.gene_name,
                    "donor_pe": donor.pe_level,
                    "length_aa": len(rec.sequence),
                }
            )
    return findings


def main(argv: Optional[Sequence[str]] = None) -> int:
    parser = argparse.ArgumentParser(description="Swiss-Prot alignment-free annotation rescue & pre-filter")
    parser.add_argument("-i", "--input", help="Input query multi-FASTA file")
    parser.add_argument("-s", "--swissprot", required=True, help="Reviewed uniprot_sprot.fasta(.gz) reference")
    parser.add_argument("-o", "--output", required=True, help="Output predictions file (TSV or XML)")
    parser.add_argument("-f", "--format", default="TSV", choices=["TSV", "XML"], help="Output format (TSV or XML)")
    parser.add_argument("--min-identity", type=float, default=1.0, help="Minimum full-length residue identity (0.90..1.0)")
    parser.add_argument("--unmatched-fasta", help="Optional path to write unmatched query FASTA records")
    parser.add_argument("--stats-json", help="Optional path to write run summary JSON")
    parser.add_argument("--threads", type=int, default=0, help="Worker threads for fastscan")
    parser.add_argument("--self-audit", action="store_true", help="Run Swiss-Prot release-freeze self-consistency QA")
    args = parser.parse_args(argv)

    sprot_path = Path(args.swissprot)
    if args.self_audit:
        findings = audit_swissprot_release(sprot_path)
        out_path = Path(args.output)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        with open(out_path, "w", encoding="utf-8") as out:
            cols = [
                "issue",
                "stranded_accession",
                "stranded_entry",
                "stranded_name",
                "stranded_organism",
                "donor_accession",
                "donor_entry",
                "recommended_name",
                "recommended_gene",
                "donor_pe",
                "length_aa",
            ]
            out.write("\t".join(cols) + "\n")
            for row in findings:
                out.write("\t".join(str(row[c]) for c in cols) + "\n")
        return 0

    if not args.input:
        parser.error("--input is required unless --self-audit is set")

    queries = list(iter_fasta(Path(args.input)))
    matches = match_queries_against_swissprot(
        queries,
        iter_fasta(sprot_path),
        min_identity=args.min_identity,
        threads=args.threads,
    )
    fact_count = write_predictions(matches, Path(args.output), args.format)
    matched_ids = {m.query_id for m in matches}
    unmatched_count = len(queries) - len(matched_ids)

    if args.unmatched_fasta:
        unmatched_count = write_unmatched_fasta(queries, matched_ids, Path(args.unmatched_fasta))

    if args.stats_json:
        Path(args.stats_json).write_text(
            json.dumps(
                {
                    "queries_total": len(queries),
                    "queries_matched": len(matched_ids),
                    "queries_unmatched": unmatched_count,
                    "annotations_emitted": fact_count,
                    "min_identity": args.min_identity,
                    "fastscan_accelerated": _fastscan is not None,
                },
                indent=2,
            )
            + "\n",
            encoding="utf-8",
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
