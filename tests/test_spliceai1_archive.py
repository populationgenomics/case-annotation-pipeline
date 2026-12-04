"""What builds and checks an echtvar archive of SpliceAI 1.3's scores, on invented records in the files' layout."""

from __future__ import annotations

import io
import json
import pathlib
import struct
from collections.abc import Mapping, Sequence
from typing import Any

import pysam
import pytest

from case_annotation import alphagenome_archives, cli, echtvar_values, spliceai1_archive

# An invented chromosome: a run of three T from position 3, so that an insertion or a deletion of a T can be written
# at positions 2 to 5, and left-aligned at 2 alone.
_SEQUENCE = 'GATTTCAGGCATCAAGTCCA'
_CONTIGS = {'chr1': len(_SEQUENCE), 'chr2': 30}
_ZERO = '0.00|0.00|0.00|0.00|1|2|3|4'


def _snv(pos: int, alt: str, values: str = _ZERO, gene: str = 'GENEA', ref: str | None = None) -> str:
    """A record of the SNV file: REF is the invented chromosome's base unless one is given."""
    ref = _SEQUENCE[pos - 1] if ref is None else ref
    return f'1\t{pos}\t.\t{ref}\t{alt}\t.\t.\tSpliceAI={alt}|{gene}|{values}\n'


def _indel(pos: int, ref: str, alt: str, values: str = _ZERO, gene: str = 'GENEA') -> str:
    return f'1\t{pos}\t.\t{ref}\t{alt}\t.\t.\tSpliceAI={alt}|{gene}|{values}\n'


def _convert(
    snv: Sequence[str] = (), indel: Sequence[str] = (), chromosome: str = 'chr1'
) -> tuple[str, dict[str, dict[str, int]]]:
    out = io.StringIO()
    counts = spliceai1_archive.to_vcf(chromosome, {'snv': snv, 'indel': indel}, _SEQUENCE, _CONTIGS, out)
    return out.getvalue(), counts


def _records(text: str) -> list[str]:
    return [line for line in text.splitlines() if not line.startswith('#')]


def _info(text: str) -> dict[str, str]:
    """Each allele's INFO column, as text, by variant id."""
    cells = [line.split('\t') for line in _records(text)]
    return {f'{c[0]}-{c[1]}-{c[3]}-{c[4]}': c[7] for c in cells}


def _float32(value: float) -> float:
    return struct.unpack('f', struct.pack('f', value))[0]


# ---- the configuration ----


def test_the_configuration_stores_each_score_with_its_distance() -> None:
    encoded = json.loads(spliceai1_archive.config_text())
    kinds = list(spliceai1_archive.KINDS)
    assert [field['field'] for field in encoded] == [
        'DS_MAX',
        *(f'{prefix}_{kind}' for kind in kinds for prefix in ('DS', 'DP')),
    ]
    for field in encoded:
        if field['field'].startswith('DS_'):
            # Only a missing float is no score: any number as the stand-in could be one.
            assert (field['multiplier'], field['missing_value']) == (1000, alphagenome_archives.FLOAT_MISSING)
        else:
            # A distance can be negative, which echtvar stores only with zigzag, and only a missing integer is none.
            assert (field['zigzag'], field['missing_value']) == (True, spliceai1_archive.INT_MISSING)
            assert 'multiplier' not in field
        # echtvar reads the field's type from the VCF.
        assert 'ftype' not in field
        assert field['description'].endswith(spliceai1_archive.NOTICE)
    # A field's alias is the name of its column in the tables.
    source = echtvar_values.SPLICEAI1
    assert {field['alias']: field['field'] for field in encoded} == {
        column: found.field for column, found in source.columns.items()
    }


def test_no_field_shares_an_alias_with_a_field_of_another_archive() -> None:
    # One `echtvar anno` call reads every archive, and a later archive's field would replace one of the same alias.
    aliases = [field['alias'] for field in spliceai1_archive.config().values()] + [
        field['alias']
        for table in alphagenome_archives.TABLES.values()
        for field in alphagenome_archives.config(table).values()
    ]
    assert len(set(aliases)) == len(aliases)


def _returned(score: float, multiplier: int) -> float:
    """What echtvar returns for a score: its product with the multiplier, cut to a whole number, over the multiplier.

    echtvar computes both in 32-bit floats. The product of two 32-bit floats is exact as a 64-bit float, so rounding
    it to 32 bits gives the 32-bit product.
    """
    stored = int(_float32(_float32(score) * multiplier))
    return _float32(stored / multiplier)


def test_the_multiplier_gives_every_score_of_two_decimals_back() -> None:
    multiplier = spliceai1_archive.config()['DS_MAX']['multiplier']
    scores = [hundredths / 100 for hundredths in range(101)]
    assert [round(_returned(score, multiplier), 2) for score in scores] == scores
    # A multiplier of 100, the steps of the scores themselves, returns some scores one step lower.
    assert [round(_returned(score, 100), 2) for score in scores] != scores


# ---- the conversion ----


def test_each_allele_becomes_a_record_with_every_field(tmp_path: pathlib.Path) -> None:
    text, counts = _convert(
        snv=[_snv(1, 'A', '0.70|0.00|0.05|0.01|-3|12|50|-50'), _snv(1, 'C')],
        indel=[_indel(2, 'AT', 'A', '0.10|0.20|0.30|0.40|-1|-2|-3|-4')],
    )
    path = tmp_path / 'converted.vcf'
    path.write_text(text)
    with pysam.VariantFile(str(path)) as vcf:
        records = {f'{r.chrom}-{r.pos}-{r.ref}-{"/".join(r.alts or ())}': dict(r.info) for r in vcf}
        header = vcf.header
        fields = spliceai1_archive.config()
        assert {name: (header.info[name].number, header.info[name].type) for name in header.info} == {
            name: (1, 'Float' if name.startswith('DS_') else 'Integer') for name in fields
        }
        assert all(str(header.info[name].description).endswith(spliceai1_archive.NOTICE) for name in fields)
        assert {name: contig.length for name, contig in header.contigs.items()} == _CONTIGS
    # The files name the chromosome 1, and the VCF as the reference does.
    assert list(records) == ['chr1-1-G-A', 'chr1-1-G-C', 'chr1-2-AT-A']
    assert [set(info) for info in records.values()] == [set(fields)] * 3
    assert records['chr1-1-G-A'] == {
        'DS_MAX': pytest.approx(0.7),
        'DS_AG': pytest.approx(0.7),
        'DP_AG': -3,
        'DS_AL': 0.0,
        'DP_AL': 12,
        'DS_DG': pytest.approx(0.05),
        'DP_DG': 50,
        'DS_DL': pytest.approx(0.01),
        'DP_DL': -50,
    }
    assert records['chr1-2-AT-A']['DS_MAX'] == pytest.approx(0.4)
    assert counts == {
        'snv': {'records': 2, 'ref_not_reference': 0, 'not_left_aligned': 0, 'alleles': 2},
        'indel': {'records': 1, 'ref_not_reference': 0, 'not_left_aligned': 0, 'alleles': 1},
    }


def test_a_score_is_written_with_two_decimals_and_a_score_of_zero_as_a_value() -> None:
    info = _info(_convert(snv=[_snv(1, 'A', '1.00|0.00|0.50|0.07|0|0|-50|50')])[0])
    assert info == {
        'chr1-1-G-A': 'DS_MAX=1.00;DS_AG=1.00;DP_AG=0;DS_AL=0.00;DP_AL=0;DS_DG=0.50;DP_DG=-50;DS_DL=0.07;DP_DL=50'
    }


def test_a_negative_zero_is_written_as_zero() -> None:
    info = _info(_convert(indel=[_indel(2, 'AT', 'A', '-0.00|0.02|-0.00|-0.00|5|6|7|8')])[0])
    assert info == {
        'chr1-2-AT-A': 'DS_MAX=0.02;DS_AG=0.00;DP_AG=5;DS_AL=0.02;DP_AL=6;DS_DG=0.00;DP_DG=7;DS_DL=0.00;DP_DL=8'
    }


def test_a_record_whose_ref_is_not_the_reference_is_left_out_and_counted() -> None:
    text, counts = _convert(
        snv=[_snv(1, 'A'), _snv(2, 'G', ref='C'), _snv(3, 'G')],
        # The first deletion's REF differs from the reference in its last base. The last one ends at the last base.
        indel=[_indel(6, 'CAC', 'C'), _indel(6, 'CA', 'C'), _indel(len(_SEQUENCE) - 1, 'CA', 'C')],
    )
    assert list(_info(text)) == ['chr1-1-G-A', 'chr1-3-T-G', 'chr1-6-CA-C', 'chr1-19-CA-C']
    assert counts['snv'] == {'records': 3, 'ref_not_reference': 1, 'not_left_aligned': 0, 'alleles': 2}
    assert counts['indel'] == {'records': 3, 'ref_not_reference': 1, 'not_left_aligned': 0, 'alleles': 2}


def test_only_the_left_aligned_record_of_an_insertion_or_a_deletion_is_kept() -> None:
    # One deleted T and one inserted T, each at every place of the run of T where it can be written, with other scores
    # at each place. An inserted C after the run can be written at one place alone.
    deleted = [
        _indel(pos, _SEQUENCE[pos - 1] + 'T', _SEQUENCE[pos - 1], f'0.0{pos}|0.00|0.00|0.00|1|2|3|4')
        for pos in (2, 3, 4)
    ]
    inserted = [
        _indel(pos, _SEQUENCE[pos - 1], _SEQUENCE[pos - 1] + 'T', f'0.1{pos}|0.00|0.00|0.00|1|2|3|4')
        for pos in (2, 3, 4, 5)
    ]
    by_position = sorted([*deleted, *inserted, _indel(5, 'T', 'TC')], key=lambda record: int(record.split('\t')[1]))
    text, counts = _convert(indel=by_position)
    info = _info(text)
    assert list(info) == ['chr1-2-AT-A', 'chr1-2-A-AT', 'chr1-5-T-TC']
    assert info['chr1-2-AT-A'].startswith('DS_MAX=0.02;')
    assert info['chr1-2-A-AT'].startswith('DS_MAX=0.12;')
    assert counts['indel'] == {'records': 8, 'ref_not_reference': 0, 'not_left_aligned': 5, 'alleles': 3}


def test_an_allele_in_several_genes_has_the_highest_score_of_each_kind_with_its_distance() -> None:
    one = _snv(1, 'A', '0.10|0.40|0.00|0.25|5|-6|7|8', gene='GENEA')
    other = _snv(1, 'A', '0.30|0.20|0.00|0.25|-9|10|-11|12', gene='GENEB')
    third = _snv(1, 'A', '0.05|0.05|0.00|0.25|1|1|30|-40', gene='GENEC')
    # Of two equal scores the greater signed distance stays, whatever the order of the records: 12 and not -40.
    expected = 'DS_MAX=0.40;DS_AG=0.30;DP_AG=-9;DS_AL=0.40;DP_AL=-6;DS_DG=0.00;DP_DG=30;DS_DL=0.25;DP_DL=12'
    for records in ([one, other, third], [third, other, one], [other, third, one]):
        text, counts = _convert(snv=records)
        assert _info(text) == {'chr1-1-G-A': expected}
        assert counts['snv'] == {'records': 3, 'ref_not_reference': 0, 'not_left_aligned': 0, 'alleles': 1}


def test_the_records_of_one_allele_are_read_together_wherever_they_stand_at_their_position() -> None:
    records = [
        _snv(1, 'A', '0.10|0.00|0.00|0.00|1|2|3|4', gene='GENEA'),
        _snv(1, 'C', '0.50|0.00|0.00|0.00|1|2|3|4', gene='GENEA'),
        _snv(1, 'A', '0.20|0.00|0.00|0.00|1|2|3|4', gene='GENEB'),
        # The same alleles at the next position are other alleles.
        _snv(2, 'C', '0.90|0.00|0.00|0.00|1|2|3|4', gene='GENEA'),
    ]
    info = _info(_convert(snv=records)[0])
    assert {allele: fields.split(';')[0] for allele, fields in info.items()} == {
        'chr1-1-G-A': 'DS_MAX=0.20',
        'chr1-1-G-C': 'DS_MAX=0.50',
        'chr1-2-A-C': 'DS_MAX=0.90',
    }


def test_the_alleles_of_both_files_are_written_in_the_order_of_their_positions() -> None:
    text, _counts = _convert(
        snv=[_snv(1, 'A'), _snv(2, 'C'), _snv(6, 'G'), _snv(7, 'C')],
        indel=[_indel(2, 'A', 'AC'), _indel(5, 'T', 'TC'), _indel(8, 'G', 'GA')],
    )
    positions = [int(record.split('\t')[1]) for record in _records(text)]
    assert positions == sorted(positions) == [1, 2, 2, 5, 6, 7, 8]


def _with(record: str, column: int, value: str) -> str:
    cells = record.rstrip('\n').split('\t')
    cells[column] = value
    return '\t'.join(cells) + '\n'


_GOOD = _snv(3, 'G', '0.10|0.20|0.30|0.40|1|2|3|4')
# Records that the files do not hold, each as the file's kind, its records and the message.
RECORDS_REFUSED: Mapping[str, tuple[spliceai1_archive.Kind, list[str], str]] = {
    'a record of seven columns': (
        'snv',
        ['\t'.join(_GOOD.split('\t')[:7]) + '\n'],
        'not a record of 1 with a position',
    ),
    'a record of another chromosome': ('snv', [_with(_GOOD, 0, '2')], 'not a record of 1 with a position'),
    'a chromosome written with chr': ('snv', [_with(_GOOD, 0, 'chr1')], 'not a record of 1 with a position'),
    'a position that is no number': ('snv', [_with(_GOOD, 1, 'three')], 'not a record of 1 with a position'),
    'a position of 0': ('snv', [_with(_GOOD, 1, '0')], 'not a record of 1 with a position'),
    'a position before the last': ('snv', [_snv(3, 'G'), _snv(2, 'G')], 'position 2 comes after 3'),
    'a REF with a base that is none of the four': (
        'snv',
        [_snv(3, 'G', ref='N')],
        'N>G is not two sequences of A, C, G',
    ),
    'an ALT in small letters': ('snv', [_with(_GOOD, 4, 'g')], 'T>g is not two sequences of A, C, G and T'),
    'a substitution of two bases': ('snv', [_indel(3, 'TT', 'GG')], 'TT>GG is not a substitution of one base'),
    'an ALT that is the REF': ('snv', [_snv(3, 'T')], 'T>T is not a substitution of one base'),
    'an insertion in the SNV file': ('snv', [_indel(2, 'A', 'AT')], 'A>AT is not a substitution of one base'),
    'a substitution in the indel file': ('indel', [_snv(3, 'G')], 'T>G is not written with the base before'),
    'an insertion of two bases': ('indel', [_indel(2, 'A', 'ACC')], 'A>ACC is not an insertion of one base or'),
    'a deletion of five bases': ('indel', [_indel(6, 'CAGGCA', 'C')], 'CAGGCA>C is not an insertion of one base or'),
    'a deletion with an insertion': ('indel', [_indel(6, 'CAG', 'CT')], 'CAG>CT is not an insertion of one base or'),
    'a deletion without the base before it': ('indel', [_indel(6, 'CA', 'A')], 'CA>A is not written with the base'),
    'an entry of another allele': (
        'snv',
        [_with(_GOOD, 7, 'SpliceAI=C|GENEA|0.10|0.20|0.30|0.40|1|2|3|4')],
        'the entry is of the allele C, and ALT is G',
    ),
    'two entries on one record': (
        'snv',
        [_with(_GOOD, 7, f'SpliceAI=G|GENEA|{_ZERO},G|GENEB|{_ZERO}')],
        'INFO is not one SpliceAI entry',
    ),
    'a score of three decimals': ('snv', [_snv(3, 'G', '0.105|0.20|0.30|0.40|1|2|3|4')], 'INFO is not one SpliceAI'),
    'a score that is no number': ('snv', [_snv(3, 'G', 'high|0.20|0.30|0.40|1|2|3|4')], 'INFO is not one SpliceAI'),
    'a score that is missing': ('snv', [_snv(3, 'G', '.|0.20|0.30|0.40|1|2|3|4')], 'INFO is not one SpliceAI entry'),
    'an entry of three scores': ('snv', [_snv(3, 'G', '0.20|0.30|0.40|1|2|3|4')], 'INFO is not one SpliceAI entry'),
    'a distance that is no whole number': ('snv', [_snv(3, 'G', '0.10|0.20|0.30|0.40|1.5|2|3|4')], 'INFO is not one'),
    'an entry without a gene': ('snv', [_with(_GOOD, 7, f'SpliceAI=G||{_ZERO}')], 'INFO is not one SpliceAI entry'),
    'another INFO field beside the entry': ('snv', [_with(_GOOD, 7, f'SpliceAI=G|GENEA|{_ZERO};DP=5')], 'INFO is not'),
    'a score above 1': ('snv', [_snv(3, 'G', '1.01|0.20|0.30|0.40|1|2|3|4')], 'a score outside 0 to 1 or a distance'),
    'a score below 0': ('snv', [_snv(3, 'G', '0.10|-0.20|0.30|0.40|1|2|3|4')], 'a score outside 0 to 1 or a distance'),
    'a distance of more than 50 bases': ('snv', [_snv(3, 'G', '0.10|0.20|0.30|0.40|1|2|3|51')], 'a distance beyond 50'),
    'a distance of more than 50 bases back': ('snv', [_snv(3, 'G', '0.10|0.20|0.30|0.40|-51|2|3|4')], 'beyond 50'),
    'a position after the last base of the reference': (
        'snv',
        [_snv(len(_SEQUENCE) + 1, 'C', ref='A')],
        'A at 21 ends after the 20 bases of the reference',
    ),
    'a deletion that ends after the last base of the reference': (
        'indel',
        [_indel(len(_SEQUENCE), 'AT', 'A')],
        'AT at 20 ends after the 20 bases of the reference',
    ),
}


@pytest.mark.parametrize('case', RECORDS_REFUSED)
def test_a_record_that_the_files_do_not_hold_is_refused(case: str) -> None:
    kind, records, message = RECORDS_REFUSED[case]
    out = io.StringIO()
    with pytest.raises(ValueError, match=f'record {len(records)} of the {kind} file on chr1: .*{message}'):
        spliceai1_archive.to_vcf('chr1', {kind: records}, _SEQUENCE, _CONTIGS, out)
    # The first record is read before the header is written.
    assert out.getvalue() == ''


def test_a_record_is_refused_also_where_its_ref_is_not_the_reference() -> None:
    # A record that is left out is still held to the files' layout.
    with pytest.raises(ValueError, match='a score outside 0 to 1'):
        _convert(snv=[_snv(3, 'G', '1.50|0.20|0.30|0.40|1|2|3|4', ref='A')])


def test_a_chromosome_that_gives_no_allele_or_is_no_contig_is_refused() -> None:
    with pytest.raises(ValueError, match='chr1: the files give no allele to write'):
        _convert(snv=[_snv(2, 'G', ref='C')], indel=[_indel(3, 'TT', 'T')])
    with pytest.raises(ValueError, match='chr1: the files give no allele to write'):
        _convert()
    with pytest.raises(ValueError, match='chr3 is none of chr1, chr2'):
        _convert(snv=[_snv(1, 'A')], chromosome='chr3')


# ---- the files ----


def _indexed(tmp_path: pathlib.Path, name: str, records: Sequence[str]) -> pathlib.Path:
    """A VCF of the scores as Illumina publishes it: bgzipped, with a tabix index beside it."""
    path = tmp_path / name
    header = '##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n'
    path.write_text(header + ''.join(records))
    return pathlib.Path(pysam.tabix_index(str(path), preset='vcf', force=True))


def _reference(tmp_path: pathlib.Path) -> pathlib.Path:
    """The invented chromosome in small letters and a second one, with the index beside the FASTA."""
    path = tmp_path / 'reference.fa'
    path.write_text(f'>chr1\n{_SEQUENCE[:12].lower()}\n{_SEQUENCE[12:].lower()}\n>chr2\n{"ACGTA" * 6}\n')
    pysam.faidx(str(path))
    return path


def test_an_indexed_file_gives_the_records_of_one_chromosome(tmp_path: pathlib.Path) -> None:
    other = _snv(4, 'C').replace('1\t', '2\t', 1)
    vcf = _indexed(tmp_path, 'snv.vcf', [_snv(1, 'A'), _snv(3, 'G'), other])
    assert [line + '\n' for line in spliceai1_archive.indexed_lines(vcf, 'chr1')] == [_snv(1, 'A'), _snv(3, 'G')]
    assert [line + '\n' for line in spliceai1_archive.indexed_lines(vcf, 'chr2')] == [other]
    with pytest.raises(ValueError, match='no record on X; it has records on 1, 2'):
        list(spliceai1_archive.indexed_lines(vcf, 'chrX'))


def test_the_sequence_of_a_chromosome_is_read_in_capitals(tmp_path: pathlib.Path) -> None:
    reference = _reference(tmp_path)
    assert spliceai1_archive.read_sequence(reference, 'chr1') == _SEQUENCE
    with pytest.raises(ValueError, match=r'reference\.fa: no chr3'):
        spliceai1_archive.read_sequence(reference, 'chr3')
    pathlib.Path(f'{reference}.fai').unlink()
    with pytest.raises(ValueError, match=r'reference\.fa: no \.fai beside it'):
        spliceai1_archive.read_sequence(reference, 'chr1')
    # The index is not written in passing.
    assert not pathlib.Path(f'{reference}.fai').exists()


# ---- the commands ----

_SNV = (_snv(1, 'A', '0.70|0.00|0.05|0.01|-3|12|50|-50'), _snv(2, 'G', ref='C'), _snv(3, 'G'))
_INDEL = (_indel(2, 'AT', 'A'), _indel(3, 'TT', 'T'))


def test_the_command_converts_one_chromosome_of_the_indexed_files(
    tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]
) -> None:
    counts = tmp_path / 'chr1.counts.json'
    cli.main(
        [
            'spliceai1-vcf',
            '--snv',
            str(_indexed(tmp_path, 'snv.vcf', _SNV)),
            '--indel',
            str(_indexed(tmp_path, 'indel.vcf', _INDEL)),
            '--reference',
            str(_reference(tmp_path)),
            '--chromosome',
            'chr1',
            '--counts',
            str(counts),
        ]
    )
    written = capsys.readouterr().out
    expected, counted = _convert(_SNV, _INDEL)
    assert _records(written) == _records(expected)
    assert list(_info(written)) == ['chr1-1-G-A', 'chr1-2-AT-A', 'chr1-3-T-G']
    # The header declares the primary chromosomes of the reference.
    assert [line for line in written.splitlines() if line.startswith('##contig')] == [
        f'##contig=<ID=chr1,length={len(_SEQUENCE)}>',
        '##contig=<ID=chr2,length=30>',
    ]
    assert json.loads(counts.read_text()) == {'chromosome': 'chr1', **counted}
    assert counted['snv']['ref_not_reference'] == counted['indel']['not_left_aligned'] == 1


def test_the_command_writes_the_configuration(capsys: pytest.CaptureFixture[str]) -> None:
    cli.main(['spliceai1-config'])
    assert capsys.readouterr().out == spliceai1_archive.config_text()


# ---- the check of an archive ----

_CONVERTED = (
    'DS_MAX=0.70;DS_AG=0.70;DP_AG=-3;DS_AL=0.00;DP_AL=12;DS_DG=0.05;DP_DG=50;DS_DL=0.01;DP_DL=-50',
    'DS_MAX=0.02;DS_AG=0.00;DP_AG=1;DS_AL=0.02;DP_AL=2;DS_DG=0.00;DP_DG=3;DS_DL=0.00;DP_DL=4',
)
# What echtvar returns for those records from an archive of them: each score cut to a whole number of thousandths,
# which is the score or one step below it, as a 32-bit float.
_RETURNED = (
    (
        'spliceai1_max=0.699999988;spliceai1_acceptor_gain=0.699999988;spliceai1_acceptor_gain_distance=-3;'
        'spliceai1_acceptor_loss=0;spliceai1_acceptor_loss_distance=12;spliceai1_donor_gain=0.0489999987;'
        'spliceai1_donor_gain_distance=50;spliceai1_donor_loss=0.00899999961;spliceai1_donor_loss_distance=-50'
    ),
    (
        'spliceai1_max=0.0199999996;spliceai1_acceptor_gain=0;spliceai1_acceptor_gain_distance=1;'
        'spliceai1_acceptor_loss=0.0189999994;spliceai1_acceptor_loss_distance=2;spliceai1_donor_gain=0;'
        'spliceai1_donor_gain_distance=3;spliceai1_donor_loss=0;spliceai1_donor_loss_distance=4'
    ),
)
_CHECKED = (('chr1', 1, 'G', 'A'), ('chr1', 2, 'AT', 'A'))


def _vcf(
    path: pathlib.Path,
    info: Sequence[str],
    declared: Mapping[str, str],
    alleles: Sequence[tuple[str, int, str, str]] = _CHECKED,
) -> pathlib.Path:
    lines = ['##fileformat=VCFv4.2', *(f'##contig=<ID={name},length={length}>' for name, length in _CONTIGS.items())]
    lines += [f'##INFO=<ID={name},Number=1,Type={kind},Description="invented">' for name, kind in declared.items()]
    lines.append('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO')
    lines += [f'{c}\t{p}\t.\t{r}\t{a}\t.\t.\t{fields}' for (c, p, r, a), fields in zip(alleles, info, strict=True)]
    path.write_text('\n'.join(lines) + '\n')
    return path


def _kind(field: str) -> str:
    return 'Float' if field.startswith('DS_') else 'Integer'


_WRITTEN = {name: _kind(name) for name in spliceai1_archive.config()}
_ADDED = {field['alias']: _kind(name) for name, field in spliceai1_archive.config().items()}


def _check(
    tmp_path: pathlib.Path,
    converted: Sequence[str] = _CONVERTED,
    returned: Sequence[str] = _RETURNED,
    written: Mapping[str, str] = _WRITTEN,
    added: Mapping[str, str] = _ADDED,
    answered: Sequence[tuple[str, int, str, str]] = _CHECKED,
) -> int:
    return spliceai1_archive.check(
        _vcf(tmp_path / 'converted.vcf', converted, written, _CHECKED[: len(converted)]),
        _vcf(tmp_path / 'annotated.vcf', returned, added, answered[: len(returned)]),
    )


def test_an_archive_that_returns_the_records_passes_the_check(tmp_path: pathlib.Path) -> None:
    assert _check(tmp_path) == 2


def test_the_command_checks_the_converted_records(tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str]) -> None:
    converted = _vcf(tmp_path / 'converted.vcf', _CONVERTED, _WRITTEN)
    annotated = _vcf(tmp_path / 'annotated.vcf', _RETURNED, _ADDED)
    cli.main(['spliceai1-check', '--converted', str(converted), '--annotated', str(annotated)])
    assert capsys.readouterr().out == 'the archive returns the 2 records of spliceai1 that were compared\n'


def _less(names: Mapping[str, str], name: str) -> dict[str, str]:
    return {known: kind for known, kind in names.items() if known != name}


ARCHIVES_FAILING: Mapping[str, tuple[dict[str, Any], str]] = {
    'a score a hundredth lower, as a multiplier of 100 can return it': (
        {'returned': [_RETURNED[0].replace('spliceai1_max=0.699999988', 'spliceai1_max=0.689999998'), _RETURNED[1]]},
        r'chr1-1-G-A: spliceai1_max is 0\.68\d+, and DS_MAX is 0\.69\d+',
    ),
    'a distance of the other sign': (
        {'returned': [_RETURNED[0].replace('gain_distance=-3', 'gain_distance=3'), _RETURNED[1]]},
        'chr1-1-G-A: spliceai1_acceptor_gain_distance is 3, and DP_AG is -3',
    ),
    'an allele that the archive lacks': (
        {'returned': [_RETURNED[0], ';'.join(f'{alias}=.' for alias in _ADDED)]},
        r'chr1-2-AT-A: no spliceai1_max, and DS_MAX is 0\.0\d+',
    ),
    'an allele without one distance': (
        {'returned': [_RETURNED[0], _RETURNED[1].replace('loss_distance=4', 'loss_distance=.')]},
        'chr1-2-AT-A: no spliceai1_donor_loss_distance, and DP_DL is 4',
    ),
    'an annotated VCF without a field of the archive': (
        {'returned': ['.', '.'], 'added': _less(_ADDED, 'spliceai1_donor_gain')},
        'no INFO field spliceai1_donor_gain, which the archive adds',
    ),
    'a converted VCF without a field of the conversion': (
        {'converted': ['.', '.'], 'written': _less(_WRITTEN, 'DP_AL')},
        'no INFO field DP_AL, which the conversion writes',
    ),
    'a converted record without one of its fields': (
        {'converted': [_CONVERTED[0], _CONVERTED[1].replace('DS_AL=0.02;', '')]},
        'chr1-2-AT-A has no DS_AL, which the conversion writes',
    ),
    'another allele at the place of a record': (
        {'answered': [_CHECKED[0], ('chr1', 2, 'A', 'AT')]},
        'record 2 is not chr1-2-AT-A, the record at its place',
    ),
    'fewer annotated records than converted ones': (
        {'returned': _RETURNED[:1]},
        r'converted\.vcf holds alleles after the 1 that both files hold',
    ),
    'more annotated records than converted ones': (
        {'converted': _CONVERTED[:1]},
        r'annotated\.vcf holds alleles after the 1 that both files hold',
    ),
    'no record': ({'converted': [], 'returned': []}, 'no record to compare'),
}


@pytest.mark.parametrize('case', ARCHIVES_FAILING)
def test_an_archive_that_does_not_return_the_records_fails_the_check(tmp_path: pathlib.Path, case: str) -> None:
    changes, message = ARCHIVES_FAILING[case]
    with pytest.raises(ValueError, match=message):
        _check(tmp_path, **changes)
