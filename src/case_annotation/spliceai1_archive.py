"""An echtvar archive of Illumina's precomputed scores of SpliceAI 1.3: what builds and checks it (docs/annotation.md).

Illumina publishes the scores of the original SpliceAI as two VCFs: one of every substitution of one base within a
gene, and one of every insertion of one base and every deletion of one to four bases. A record is of one allele in one
gene, and its INFO field holds `SpliceAI=ALLELE|SYMBOL|DS_AG|DS_AL|DS_DG|DS_DL|DP_AG|DP_AL|DP_DG|DP_DL`: four scores of
two decimals and, for each score, the distance from POS to the splice site that the score is of. The files name the
chromosomes without `chr`.

`echtvar encode` reads a VCF with one record per allele and one INFO field per value, so `to_vcf` writes one
chromosome's records of both files as that VCF, and the encode configuration is a file of this package (`config`).
`check` compares what `echtvar anno` returns from the archive with the records that the archive was built from.

The conversion leaves out two kinds of record, and counts them:

- A record whose REF is not the reference's sequence at its position. echtvar matches an allele by position, REF and
  ALT, and a normalised VCF has no allele with such a REF.
- A record of an insertion or a deletion that is not left-aligned. The indel file holds the same change at every
  position where it can be written, and those records can differ in their scores. The tables write an allele
  left-aligned, so the archive holds the scores of the left-aligned record.
"""

from __future__ import annotations

import heapq
import importlib.resources
import itertools
import json
import pathlib
import re
from collections.abc import Iterable, Iterator, Mapping
from typing import Any, Literal, TextIO

import pysam

NAME = 'spliceai1'
# The sentence under which Illumina offers the precomputed scores. The encode configuration holds it in every field's
# description, which echtvar embeds in the archive and writes into the header of a VCF that it annotates.
NOTICE = (
    'These annotations are free for academic and not-for-profit use; other use requires a commercial license from '
    'Illumina, Inc.'
)
# The stand-in of an integer field with which echtvar writes a missing value (`.`) for an allele that the archive
# lacks: htslib's missing integer. Any other stand-in is a number, which a distance could be.
INT_MISSING = -(2**31)

Kind = Literal['snv', 'indel']
# The four kinds of score by the abbreviation that the files use, in the files' order, each with its name in a column.
KINDS: Mapping[str, str] = {
    'AG': 'acceptor_gain',
    'AL': 'acceptor_loss',
    'DG': 'donor_gain',
    'DL': 'donor_loss',
}
# The files give the splice site of a score within this many bases of the allele.
MAX_DISTANCE = 50
# The highest of the four scores, which the files do not hold as a value of its own.
_MAX = 'DS_MAX'
# What was read, left out and written of one file's records of a chromosome.
COUNTS = ('records', 'ref_not_reference', 'not_left_aligned', 'alleles')

_POSITION = re.compile(r'[1-9][0-9]*')
_BASES = re.compile(r'[ACGT]+')
_SCORE = r'\|(-?[01]\.[0-9]{2})'
_DISTANCE = r'\|(-?[0-9]{1,2})'
_ENTRY = re.compile(rf'SpliceAI=([ACGT]+)\|[^\s|;=,]+{_SCORE * 4}{_DISTANCE * 4}')


def config_text() -> str:
    """The encode configuration as `echtvar encode` takes it, which is a file of this package."""
    return importlib.resources.files('case_annotation').joinpath('echtvar', f'{NAME}.json').read_text('utf-8')


def config() -> dict[str, dict[str, Any]]:
    """The fields of the encode configuration, by the INFO field of the converted VCF that each encodes."""
    return {field['field']: field for field in json.loads(config_text())}


def _is_score(field: str) -> bool:
    return field.startswith('DS_')


def _shape(kind: Kind, ref: str, alt: str) -> str | None:
    """Why the alleles are not what a file of this kind holds, or None if they are.

    The SNV file holds substitutions of one base. The indel file holds insertions of one base and deletions of one to
    four, each written with the base before it.
    """
    if not _BASES.fullmatch(ref) or not _BASES.fullmatch(alt):
        return 'not two sequences of A, C, G and T'
    if kind == 'snv':
        return None if len(ref) == 1 and len(alt) == 1 and ref != alt else 'not a substitution of one base'
    if ref[0] != alt[0]:
        return 'not written with the base before the change'
    if (len(ref), len(alt)) == (1, 2) or (len(alt) == 1 and 2 <= len(ref) <= 5):
        return None
    return 'not an insertion of one base or a deletion of one to four'


def alleles(
    kind: Kind, chromosome: str, lines: Iterable[str], sequence: str, counts: dict[str, int]
) -> Iterator[tuple[int, str]]:
    """The alleles of one chromosome of one file, each as its position and its record of the converted VCF.

    `lines` are the file's records of the chromosome, in the file's order, `chromosome` is its name in the reference,
    such as chr1, and `sequence` its bases in capitals. The records of one allele, one for each gene that the allele
    lies in, are read together wherever they stand among the records of their position, and give one record: of each
    kind the highest score with its distance, of two equal scores the one with the greater signed distance, and the
    highest score of all. `-0.00`, which the indel file writes for some scores, is 0.00.

    A record whose REF is not the reference's sequence is left out. So is an insertion or a deletion whose alleles end
    with the same base: it is not left-aligned, and the file holds the left-aligned record of the same change. `counts`
    is filled with what was read, left out and written (COUNTS).

    Raises:
        ValueError: if a record is not what the files hold, the positions are not in order, or a REF ends after the
            last base of the sequence.
    """
    counts.update(dict.fromkeys(COUNTS, 0))
    named = chromosome.removeprefix('chr')
    held: dict[tuple[str, str], list[tuple[float, int]]] = {}
    position = 0

    def flush() -> Iterator[tuple[int, str]]:
        for (ref, alt), best in held.items():
            counts['alleles'] += 1
            values = [f'{_MAX}={max(score for score, _ in best):.2f}']
            for short, (score, distance) in zip(KINDS, best, strict=True):
                values += [f'DS_{short}={score:.2f}', f'DP_{short}={distance}']
            yield position, f'{chromosome}\t{position}\t.\t{ref}\t{alt}\t.\t.\t{";".join(values)}\n'
        held.clear()

    for line in lines:
        counts['records'] += 1
        cells = line.rstrip('\n').split('\t')
        where = f'record {counts["records"]} of the {kind} file on {chromosome}'
        if len(cells) != 8 or cells[0] != named or not _POSITION.fullmatch(cells[1]):
            raise ValueError(f'{where}: not a record of {named} with a position and eight columns: {line!r}')
        _, pos, _, ref, alt, _, _, info = cells
        if int(pos) < position:
            raise ValueError(f'{where}: position {pos} comes after {position}')
        if int(pos) > position:
            yield from flush()
            position = int(pos)
        if problem := _shape(kind, ref, alt):
            raise ValueError(f'{where}: {ref}>{alt} is {problem}')
        entry = _ENTRY.fullmatch(info)
        if entry is None:
            raise ValueError(f'{where}: INFO is not one SpliceAI entry of four two-decimal scores: {info!r}')
        if entry.group(1) != alt:
            raise ValueError(f'{where}: the entry is of the allele {entry.group(1)}, and ALT is {alt}')
        scores = [float(entry.group(i)) for i in range(2, 6)]
        distances = [int(entry.group(i)) for i in range(6, 10)]
        if any(score < 0 or score > 1 for score in scores) or any(abs(d) > MAX_DISTANCE for d in distances):
            raise ValueError(f'{where}: a score outside 0 to 1 or a distance beyond {MAX_DISTANCE} bases: {info!r}')
        if position - 1 + len(ref) > len(sequence):
            raise ValueError(f'{where}: {ref} at {pos} ends after the {len(sequence)} bases of the reference')
        if sequence[position - 1 : position - 1 + len(ref)] != ref:
            counts['ref_not_reference'] += 1
            continue
        if kind == 'indel' and ref[-1] == alt[-1]:
            counts['not_left_aligned'] += 1
            continue
        # abs() turns the -0.0 of `-0.00` into 0.0, which would otherwise be written with its sign.
        pairs = [(abs(score), distance) for score, distance in zip(scores, distances, strict=True)]
        best = held.get((ref, alt))
        # A pair is compared as a whole, so of two equal scores the one with the greater signed distance stays, as in
        # the tables' SpliceAI 2.0 columns (annotation_tables).
        held[ref, alt] = pairs if best is None else [max(one, other) for one, other in zip(best, pairs, strict=True)]
    yield from flush()


def header(contigs: Mapping[str, int]) -> str:
    """The header of the converted VCF: the contigs given, and each field of the configuration with its description."""
    lines = ['##fileformat=VCFv4.2', "##source=Illumina's precomputed scores of SpliceAI 1.3"]
    lines += [f'##contig=<ID={name},length={length}>' for name, length in contigs.items()]
    for name, field in config().items():
        kind = 'Float' if _is_score(name) else 'Integer'
        lines.append(f'##INFO=<ID={name},Number=1,Type={kind},Description="{field["description"]}">')
    lines.append('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
    return '\n'.join(lines) + '\n'


def to_vcf(
    chromosome: str,
    sources: Mapping[Kind, Iterable[str]],
    sequence: str,
    contigs: Mapping[str, int],
    out: TextIO,
) -> dict[str, dict[str, int]]:
    """Writes one chromosome's alleles of the files as the VCF that `echtvar encode` reads; returns the counts.

    `sources` gives each file's records of the chromosome by the file's kind, and the alleles of all files are written
    in the order of their positions. Every record holds every field of the configuration, so that a value that echtvar
    returns as missing says that the archive lacks the allele. The header declares the contigs given, which are those
    of every file that one archive is encoded from, since echtvar takes them from the first file.

    Raises:
        ValueError: as `alleles` does, and if the chromosome is none of the contigs or the files give it no allele.
    """
    if chromosome not in contigs:
        raise ValueError(f'{chromosome} is none of {", ".join(contigs)}')
    counts: dict[str, dict[str, int]] = {kind: {} for kind in sources}
    streams = [alleles(kind, chromosome, lines, sequence, counts[kind]) for kind, lines in sources.items()]
    merged = heapq.merge(*streams, key=lambda allele: allele[0])
    # The first allele is read before anything is written, so that records that are refused at once write nothing.
    first = next(merged, None)
    if first is None:
        raise ValueError(f'{chromosome}: the files give no allele to write')
    out.write(header(contigs))
    out.writelines(record for _, record in itertools.chain((first,), merged))
    return counts


def indexed_lines(vcf: pathlib.Path, chromosome: str) -> Iterator[str]:
    """One chromosome's records of a bgzipped VCF of the scores with a tabix index beside it, as text.

    `chromosome` is the reference's name, such as chr1, which the files write without `chr`.

    Raises:
        ValueError: if the file has no record on the chromosome.
    """
    named = chromosome.removeprefix('chr')
    with pysam.TabixFile(str(vcf)) as records:
        if named not in records.contigs:
            raise ValueError(f'{vcf}: no record on {named}; it has records on {", ".join(records.contigs)}')
        yield from records.fetch(named)


def read_sequence(reference: pathlib.Path, chromosome: str) -> str:
    """One chromosome's bases of an indexed reference, in capitals.

    Raises:
        ValueError: if the reference has no `.fai` beside it, or its index lacks the chromosome.
    """
    if not pathlib.Path(f'{reference}.fai').is_file():
        raise ValueError(f'{reference}: no .fai beside it')
    with pysam.FastaFile(str(reference)) as fasta:
        if chromosome not in fasta.references:
            raise ValueError(f'{reference}: no {chromosome}')
        return fasta.fetch(chromosome).upper()


def check(converted: pathlib.Path, annotated: pathlib.Path) -> int:
    """Compares records of the converted VCF with what `echtvar anno` returned for them; returns the records compared.

    `converted` holds records as `to_vcf` writes them, and `annotated` the same alleles in the same order, without
    those fields, after echtvar annotated them with the archive. A score that the archive returns is rounded to two
    decimals, as the tables round it, because echtvar stores it cut down to a thousandth.

    Raises:
        ValueError: if the alleles differ, or the archive returned no value or another value than a record's for a
            field.
    """
    fields = config()
    problems: list[str] = []
    compared = 0
    with pysam.VariantFile(str(converted)) as written, pysam.VariantFile(str(annotated)) as returned:
        for name, field in fields.items():
            if name not in written.header.info:
                raise ValueError(f'{converted}: no INFO field {name}, which the conversion writes')
            if field['alias'] not in returned.header.info:
                raise ValueError(f'{annotated}: no INFO field {field["alias"]}, which the archive adds')
        for record, answer in itertools.zip_longest(written, returned):
            if record is None or answer is None:
                more = annotated if record is None else converted
                raise ValueError(f'{more} holds alleles after the {compared} that both files hold')
            allele = f'{record.chrom}-{record.pos}-{record.ref}-{"/".join(record.alts or ())}'
            if (answer.chrom, answer.pos, answer.ref, answer.alts) != (
                record.chrom,
                record.pos,
                record.ref,
                record.alts,
            ):
                raise ValueError(f'{annotated}: record {compared + 1} is not {allele}, the record at its place')
            for name, field in fields.items():
                value: Any = record.info.get(name)
                back: Any = answer.info.get(field['alias'])
                if isinstance(back, tuple):
                    (back,) = back
                if value is None:
                    raise ValueError(f'{converted}: {allele} has no {name}, which the conversion writes')
                if back is None:
                    problems.append(f'{allele}: no {field["alias"]}, and {name} is {value}')
                elif (round(back, 2) != round(value, 2)) if _is_score(name) else (back != value):
                    problems.append(f'{allele}: {field["alias"]} is {back!r}, and {name} is {value!r}')
            compared += 1
            if len(problems) >= 5:
                break
    if problems:
        raise ValueError(f'{annotated}: the archive does not return the converted records: {"; ".join(problems)}')
    if not compared:
        raise ValueError(f'{converted}: no record to compare')
    return compared
