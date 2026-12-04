"""A family's tables, from an invented trio's VCF and an invented union's tables, joint values and plugins' table."""

from __future__ import annotations

import hashlib
import importlib.metadata
import importlib.resources
import json
import pathlib
import struct
from collections.abc import Collection, Mapping, Sequence
from typing import Any

import duckdb
import invented_roh_upd
import invented_strchive
import invented_sv_annotation
import pyarrow as pa
import pyarrow.parquet as pq
import pydantic
import pysam
import pytest
import structural_vcfs

import case_annotation
from case_annotation import (
    annotation_tables,
    cli,
    echtvar_values,
    family_tables,
    gene_models,
    joined_values,
    pedigree,
    repeat_tables,
    roh_upd,
    spliceai1_archive,
    strchive,
    sv_annotation,
    sv_sites,
    sv_tables,
    transcript_rules,
)

_PED = 'fam-1\tS1\t0\t0\t1\t1\nfam-1\tS2\t0\t0\t2\t1\nfam-1\tS3\tS1\tS2\t2\t2\n'
_CONTIGS = ('chr1', 'chr2', 'chr10', 'chrX', 'chrM', 'chr1_KI270706v1_random')

# Per record: chrom, pos, ref, alt, and each sample's (GT, AD, DP, GQ, PL), father, mother, child. In the VCF's order,
# which is natural chromosome order; a sort by name would put chr10 before chr2 and chrM before chrX.
type Call = tuple[tuple[int | None, ...], tuple[int, int], int, int, tuple[int, ...]]
_REF: Call = ((0, 0), (30, 0), 30, 60, (0, 60, 600))
_HET: Call = ((0, 1), (15, 15), 30, 60, (300, 0, 300))
_RECORDS: list[tuple[str, int, str, str, tuple[Call, Call, Call]]] = [
    # Low quality in the child.
    ('chr1', 5, 'C', 'T', (_REF, _REF, ((0, 1), (4, 2), 6, 10, (10, 0, 40)))),
    # Inherited from the father.
    ('chr2', 100, 'A', 'G', (_HET, _REF, _HET)),
    ('chr10', 7, 'G', 'GA', (_REF, _REF, _HET)),
    # Outside X's pseudo-autosomal regions: the father haploid, the mother and the daughter diploid.
    ('chrX', 5_000_000, 'T', 'C', (((0,), (30, 0), 30, 60, (0, 90)), _REF, _HET)),
    # Homoplasmic in the child.
    (
        'chrM',
        100,
        'A',
        'G',
        (((0,), (30, 0), 30, 60, (0, 90)), ((0,), (30, 0), 30, 60, (0, 90)), ((1,), (0, 30), 30, 60, (90, 0))),
    ),
]
_ALLELES = [annotation_tables.variant_id(c, p, r, a) for c, p, r, a, _ in _RECORDS]


_SAMPLES = ('S1', 'S2', 'S3')


def _assessed(ped: str, samples: Sequence[str]) -> list[roh_upd.Trio]:
    """The children with both parents among the samples, from the lines of a PED file that nothing has checked."""
    lines = [line.split() for line in ped.splitlines()]
    return [
        roh_upd.Trio(child=line[1], mother=line[3], father=line[2])
        for sample in samples
        for line in lines
        if len(line) == 6 and line[1] == sample and line[2] in samples and line[3] in samples
    ]


def _write_vcf(path: pathlib.Path, records: Sequence[tuple[str, int, str, str, tuple[Call, ...]]]) -> None:
    header = pysam.VariantHeader()
    for contig in _CONTIGS:
        header.contigs.add(contig, length=200_000_000)
    header.add_meta('FILTER', items=[('ID', 'LowGQ'), ('Description', 'invented')])
    for key, number, kind in (('GT', '1', 'String'), ('AD', 'R', 'Integer'), ('DP', '1', 'Integer')):
        header.add_meta('FORMAT', items=[('ID', key), ('Number', number), ('Type', kind), ('Description', 'x')])
    for key, number, kind in (
        ('GQ', '1', 'Integer'),
        ('PL', 'G', 'Integer'),
        ('DN', '1', 'String'),
        ('DQ', '1', 'Float'),
    ):
        header.add_meta('FORMAT', items=[('ID', key), ('Number', number), ('Type', kind), ('Description', 'x')])
    for sample in ('S1', 'S2', 'S3'):
        header.add_sample(sample)
    with pysam.VariantFile(str(path), 'wz', header=header) as vcf:
        for chrom, pos, ref, alt, calls in records:
            record = vcf.new_record(contig=chrom, start=pos - 1, alleles=(ref, alt), qual=50.0, filter='PASS')
            for sample, (gt, ad, dp, gq, pl) in zip(('S1', 'S2', 'S3'), calls, strict=True):
                record.samples[sample]['GT'] = gt
                record.samples[sample]['AD'] = ad
                record.samples[sample]['DP'] = dp
                record.samples[sample]['GQ'] = gq
                record.samples[sample]['PL'] = pl
            record.samples['S3']['DN'] = 'DeNovo'
            for parent in ('S1', 'S2'):
                record.samples[parent]['DN'] = '.'
            vcf.write(record)


def _info(*sources: str) -> annotation_tables.AnnotationInfo:
    return annotation_tables.AnnotationInfo(
        annotator='Invented Annotator 1.0',
        json_schema_version=6,
        assembly='GRCh38',
        catalog='209901',
        sources=tuple(sorted(sources)),
        source_versions=(),
        data_sources=(),
        omitted=(),
    )


def _float32(value: float) -> float:
    """The 32-bit float nearest to the value, as Python reads it from a 32-bit column."""
    return struct.unpack('f', struct.pack('f', value))[0]


# The dbSNP ids of the union's alleles, in the alleles' order: two on the first, none on the second, one on the others.
_RSIDS: tuple[list[str] | None, ...] = (['rs1', 'rs2'], None, ['rs3'], ['rs4'], ['rs5'], ['rs6'])
# The invented HGNC ids of the genes of the union's alleles, in the alleles' order: one gene, two, none, then one each.
_HGNC_IDS: tuple[list[int] | None, ...] = ([90001], [90001, 90002], None, [90002], [90001], [90003])
# The invented regulatory features of the union's alleles, in the alleles' order: two on the first and none on the
# others.
_REGULATORY: tuple[list[dict[str, str]] | None, ...] = (
    [{'id': 'R01', 'type': 'enhancer'}, {'id': 'R02', 'type': 'promoter'}],
    *(None,) * 5,
)
# What gnomAD's genomes hold of the first allele of the union beyond the all-sample values: the coverage, and two
# groups of which one has a count. The other alleles have neither.
_COVERAGE = 31
_GROUPS: dict[str, dict[str, float | int]] = {
    'afr': {'af': 0.5, 'ac': 2, 'an': 4, 'hom': 0},
    'male': {'af': 0.25, 'ac': 3, 'an': 12, 'hom': 1},
}
# The invented ClinVar record of another allele at the first allele's position.
_OTHER_ALLELE = {
    'accession': 'VCV9',
    'classification': 'Pathogenic',
    'review_status': 'reviewed by expert panel',
    'stars': 3,
    'conditions': ['an invented condition'],
    'ref_allele': 'G',
    'alt_allele': 'T',
}
# What a predictor says of the one transcript of each allele of the union: a SpliceAI score with its distance, and a
# PromoterAI score with its distance from the transcript's start.
_PREDICTED = {
    'spliceai2_max': 0.4,
    'spliceai2_donor_loss': 0.4,
    'spliceai2_donor_loss_distance': -3,
    'promoterai_score': -0.2,
    'promoterai_tss_distance': 150,
}
# The invented intron offsets of the one transcript of each allele of the union, in the alleles' order, as the first
# and the last position of its HGVS name: a base 25 before an exon, a base 5 after one, a base in an exon, a deletion
# from 50 to 30 before an exon, and one from 50 to 10 before it. The other family's allele is 20 before an exon.
_OFFSETS: tuple[tuple[int | None, int | None], ...] = (
    (-25, -25),
    (5, 5),
    (None, None),
    (-50, -30),
    (-50, -10),
    (-20, -20),
)


def _gene(symbol: str, hgnc_id: int | None) -> dict[str, Any]:
    """An entry of `genes` (annotation_tables.GENE) as the union's table holds it.

    A gene with an HGNC id has a MANE Select transcript, and a gene without one has none.
    """
    mane = None if hgnc_id is None else f'NM-{symbol}.1'
    return {
        'gene_symbol': symbol,
        'ensembl_gene_id': None,
        'hgnc_id': hgnc_id,
        'worst_consequence': 'intron_variant',
        'worst_impact': 'modifier',
        'worst_transcript_id': f'ENST-{symbol}.1',
        'mane_select_transcript_id': mane,
        'mane_select_consequence': mane and 'intron_variant',
        'mane_select_hgvsc': mane and f'{mane}:c.1+5A>G',
        'mane_select_hgvsp': None,
    }


# The genes of the union's alleles, in the alleles' order: those of the HGNC ids, between the second allele's two a
# gene without an id, and for the third allele no list.
_GENES: tuple[list[dict[str, Any]] | None, ...] = (
    [_gene('GENEA', 90001)],
    [_gene('GENEB', 90002), _gene('GENEX', None), _gene('GENEA', 90001)],
    None,
    [_gene('GENEB', 90002)],
    [_gene('GENEA', 90001)],
    [_gene('GENEC', 90003)],
)
# gnomAD's genomes and exomes values of every allele of the union.
_PER_TYPE = {
    f'gnomad_{kind}_{value}': held
    for kind in ('genomes', 'exomes')
    for value, held in (('af', 0.25), ('ac', 5), ('an', 20), ('hom', 1), ('failed_filter', False))
}


def _write_union(
    path: pathlib.Path,
    alleles: Sequence[str],
    info: annotation_tables.AnnotationInfo,
    utr5: Collection[str] = (),
) -> None:
    """Union tables holding the alleles and an allele of another family, each in a gene, with one transcript.

    The transcript is an intron's for every allele but those of `utr5`, whose allele lies in its 5' UTR.
    """
    (path / 'variants').mkdir(parents=True)
    (path / 'transcripts').mkdir()
    variants, transcripts = [], []
    for index, (vid, rsids, hgnc_ids, genes, regulatory, offsets) in enumerate(
        zip([*alleles, 'chr2-500-C-A'], _RSIDS, _HGNC_IDS, _GENES, _REGULATORY, _OFFSETS, strict=True)
    ):
        chrom, pos, ref, alt = vid.split('-')
        first = index == 0
        variants.append(
            {
                'chrom': chrom,
                'pos': int(pos),
                'ref': ref,
                'alt': alt,
                'variant_id': vid,
                'hgnc_ids': hgnc_ids,
                'genes': genes,
                'regulatory_features': regulatory,
                'rsids': rsids,
                'clinvar_accession': 'VCV1',
                'clinvar_other_alleles': [_OTHER_ALLELE] if first else None,
                **_PER_TYPE,
                'gnomad_genomes_coverage': _COVERAGE if first else None,
                'gnomad_genomes_groups': _GROUPS if first else None,
            }
        )
        transcripts.append(
            {
                'chrom': chrom,
                'pos': int(pos),
                'variant_id': vid,
                'transcript_id': 'ENST01.1',
                'source': 'Ensembl',
                'hgnc_id': hgnc_ids[0] if hgnc_ids else None,
                'consequences': ['5_prime_UTR_variant' if vid in utr5 else 'intron_variant'],
                'worst_consequence': '5_prime_UTR_variant' if vid in utr5 else 'intron_variant',
                'is_mane_select': False,
                'is_canonical': True,
                'intron_offset_start': offsets[0],
                'intron_offset_end': offsets[1],
                **_PREDICTED,
            }
        )
    # Out of order across parts, as the workers write them.
    for index, (v, t) in enumerate(((variants[3:], transcripts[3:]), (variants[:3], transcripts[:3]))):
        pq.write_table(
            pa.Table.from_pylist(v, schema=annotation_tables.VARIANTS), path / 'variants' / f'p{index}.parquet'
        )
        pq.write_table(
            pa.Table.from_pylist(t, schema=annotation_tables.TRANSCRIPTS), path / 'transcripts' / f'p{index}.parquet'
        )
    (path / 'annotation.json').write_text(info.model_dump_json())


_JOINT_INFO = echtvar_values.ArchiveInfo(
    archive='invented.zip',
    bytes=1,
    sha256='0' * 64,
    echtvar_version='echtvar 0.0.0',
    fields=(
        echtvar_values.ArchiveField(
            field='AC_joint', alias='AC', ftype='Integer', multiplier=1, missing_value=-1, missing_string='MISSING'
        ),
    ),
)
_GNOMAD_COLUMNS = tuple(echtvar_values.GNOMAD_JOINT.columns)
# The archives that a run need not read: the three of AlphaGenome's scores, then the one of SpliceAI 1.3's.
_SCORE_SOURCES = tuple(s for s in echtvar_values.SOURCES.values() if s is not echtvar_values.REQUIRED)
_SCORE_COLUMNS = tuple(column for source in _SCORE_SOURCES for column in source.columns)


def _score_info(source: echtvar_values.Source) -> echtvar_values.ArchiveInfo:
    """An invented record of the archive of one of AlphaGenome's tables, with the notice where the source has one."""
    record: dict[str, Any] = {
        **_JOINT_INFO.model_dump(),
        'archive': f'{source.name}.invented.zip',
        'fields': (
            echtvar_values.ArchiveField(
                field='invented', alias='invented', ftype='Float', multiplier=10, missing_value=0, missing_string='.'
            ),
        ),
    }
    if source.notice is None:
        return echtvar_values.ArchiveInfo(**record)
    return echtvar_values.NoticedArchiveInfo(**record, terms=source.notice)


def _scores(source: echtvar_values.Source, seed: float) -> dict[str, float]:
    """Invented values of every column of a source for one allele, each its own and of the column's type."""
    values: dict[str, float] = {}
    for index, (name, column) in enumerate(source.columns.items()):
        if column.ftype == 'Integer':
            values[name] = index - 4
        elif column.bits == 64:
            values[name] = round(abs(seed) + index / 100, 2)
        else:
            values[name] = _float32(round(seed + index / 1000, 6))
    return values


# The scores of the union's alleles, by source. Of AlphaGenome's, every archive holds the first allele, the scores
# alone the second, and none holds the others, among them the insertion and the allele on chrM. The archive of
# SpliceAI 1.3's scores holds the first allele and the insertion of one base.
_SCORES: dict[str, dict[str, dict[str, float]]] = (
    {
        source.name: {vid: _scores(source, seed) for vid, seed in ((_ALLELES[0], 0.5), (_ALLELES[1], -1.25))[: 2 - at]}
        for at, source in enumerate(_SCORE_SOURCES[:2])
    }
    | {_SCORE_SOURCES[2].name: {_ALLELES[0]: _scores(_SCORE_SOURCES[2], 0.25)}}
    | {
        echtvar_values.SPLICEAI1.name: {
            _ALLELES[0]: _scores(echtvar_values.SPLICEAI1, 0.0),
            _ALLELES[2]: _scores(echtvar_values.SPLICEAI1, 0.7),
        }
    }
)
# gnomAD's joint values of the union's alleles as (AF, AC, homozygotes, FAF95): the first allele is one gnomAD lacks,
# the second one it counted 0 times, and the other family's allele has values of its own.
_JOINT_OTHER = (0.25, 400_000, 50_000, _float32(0.24))
_JOINT: dict[str, tuple[float, int, int, float] | None] = {
    _ALLELES[0]: None,
    _ALLELES[1]: (0.0, 0, 0, 0.0),
    _ALLELES[2]: (_float32(0.0000015), 2, 0, _float32(0.0000005)),
    _ALLELES[3]: (_float32(0.001), 1600, 2, _float32(0.0009)),
    _ALLELES[4]: None,
    'chr2-500-C-A': _JOINT_OTHER,
}


def _write_joint(
    path: pathlib.Path,
    values: Mapping[str, tuple[float, int, int, float] | None],
    scores: Sequence[echtvar_values.Source] = (),
) -> None:
    """The union's values from the archive of gnomAD's joint release and from those of the sources given."""
    path.mkdir()
    rows = [
        {'variant_id': vid}
        | ({} if joint is None else dict(zip(_GNOMAD_COLUMNS, joint, strict=True)))
        | {column: value for source in scores for column, value in _SCORES[source.name].get(vid, {}).items()}
        for vid, joint in values.items()
    ]
    schema = echtvar_values.schema([echtvar_values.GNOMAD_JOINT, *scores])
    pq.write_table(pa.Table.from_pylist(rows, schema=schema), path / echtvar_values.TABLE_NAME)
    records = {source.name: _score_info(source) if source in scores else None for source in _SCORE_SOURCES}
    info = echtvar_values.Archives.model_validate({'gnomad_joint': _JOINT_INFO, **records})
    (path / echtvar_values.INFO_NAME).write_text(info.model_dump_json())


# The public files that a run can join to the union's alleles, each of which it need not read.
_JOINED_SOURCES = tuple(joined_values.SOURCES.values())
_JOINED_COLUMNS = tuple(column for source in _JOINED_SOURCES for column in source.columns)
# Invented values of the union's alleles from the joined files, by source: gnomAD's mitochondrial sites hold the allele
# on chrM, which MitoTIP scores, a polyadenylation signal holds the first allele, and APARENT2 scores the second, a
# single-base change. The first two alleles lie in a window of gnomAD's genomic constraint, the first two in regions of
# missense constraint, and the second and the fourth have MPC scores. The second allele changes the base of one invented
# branch point, which the catalogue gives an intron, and the base two before another, which it gives none.
_JOINED: dict[str, dict[str, dict[str, Any]]] = {
    'gnomad_mito': {
        _ALLELES[4]: {
            'gnomad_mito_ac_hom': 12,
            'gnomad_mito_ac_het': 3,
            'gnomad_mito_af_hom': _float32(0.0002),
            'gnomad_mito_af_het': _float32(0.00005),
            'gnomad_mito_an': 60_000,
            'gnomad_mito_max_heteroplasmy': _float32(0.998),
            'gnomad_mito_hapmax_af_hom': _float32(0.004),
            'gnomad_mito_hapmax_af_het': _float32(0.001),
            'gnomad_mito_hapmax_hom_haplogroup': 'H',
            'gnomad_mito_hapmax_het_haplogroup': None,
            'gnomad_mito_faf_hapmax_hom': _float32(0.003),
            'gnomad_mito_filters': ['npg'],
            'gnomad_mito_hap_defining': True,
        }
    },
    'mitotip': {_ALLELES[4]: {'mitotip_score': _float32(12.5), 'mitotip_quartile': 'Q3'}},
    'gencode_polya': {_ALLELES[0]: {'gencode_polya_signal': True}},
    'aparent2': {
        _ALLELES[1]: {
            'aparent2_min': _float32(-2.5),
            'aparent2_max': _float32(0.125),
            'aparent2_ref_usage': _float32(0.75),
        }
    },
    'genomic_constraint': {
        _ALLELES[0]: {'genomic_constraint_z': _float32(2.5)},
        _ALLELES[1]: {'genomic_constraint_z': _float32(-0.75)},
    },
    'mcr': {_ALLELES[0]: {'mcr_oe_min': _float32(0.6)}, _ALLELES[1]: {'mcr_oe_min': _float32(0.25)}},
    'mpc': {_ALLELES[1]: {'mpc_max': _float32(2.75)}, _ALLELES[3]: {'mpc_max': _float32(0.5)}},
    'branch_points': {
        _ALLELES[1]: {
            'branch_points': [
                {
                    'name': 'mBP_chr2_100_+_A',
                    'pos': 100,
                    'strand': '+',
                    'hit': [0],
                    'acceptor_offset': -24,
                    'rank': 1,
                    'total': 2,
                    'sources': ['eBP_Invented', 'cBP_Invented'],
                    'consensus': '1:YTNAY',
                    'gene': 'INVENTED1',
                    'transcript_introns': ['ENST01_IVS2', 'ENST09_IVS3'],
                    'intron_type': 'major',
                    'intron_length': 900,
                },
                {
                    'name': 'cBP_chr2_102_+_C',
                    'pos': 102,
                    'strand': '+',
                    'hit': [-2],
                    'acceptor_offset': None,
                    'rank': None,
                    'total': None,
                    'sources': ['cBP_Invented'],
                    'consensus': None,
                    'gene': None,
                    'transcript_introns': None,
                    'intron_type': None,
                    'intron_length': None,
                },
            ]
        }
    },
}
# Invented values of an allele and a transcript from the joined files, by source, with the transcript as the files write
# it: Ensembl's id without its version. The union's rows are of ENST01.1, so the first allele's region, which is of
# another transcript, is on no row. The p-value is below the smallest 32-bit float.
_JOINED_TRANSCRIPTS: dict[str, dict[tuple[str, str], dict[str, Any]]] = {
    'mcr': {
        (_ALLELES[0], 'ENST09'): {
            'mcr_oe': _float32(0.6),
            'mcr_regions': 1,
            'mcr_oe_p': 0.04,
            'mcr_high_coverage': False,
        },
        (_ALLELES[1], 'ENST01'): {
            'mcr_oe': _float32(0.25),
            'mcr_regions': 3,
            'mcr_oe_p': 7e-256,
            'mcr_high_coverage': True,
        },
    },
    'mpc': {(_ALLELES[1], 'ENST01'): {'mpc': _float32(2.75)}, (_ALLELES[3], 'ENST01'): {'mpc': _float32(0.5)}},
}
_JOINED_TRANSCRIPT_COLUMNS = tuple(column for source in _JOINED_SOURCES for column in source.transcript_columns)


def _joined_file(source: joined_values.Source) -> joined_values.JoinedFile:
    """An invented record of a joined file."""
    return joined_values.JoinedFile(source=source.name, file=f'{source.name}.invented', bytes=1, sha256='1' * 64)


def _write_joined(path: pathlib.Path, alleles: Sequence[str], sources: Sequence[joined_values.Source]) -> None:
    """The union's values from the joined files of the sources given, for these alleles."""
    path.mkdir()
    rows = [
        {'variant_id': vid}
        | {
            column: _JOINED[source.name].get(vid, {}).get(column, False if source.flags else None)
            for source in sources
            for column in source.columns
        }
        for vid in alleles
    ]
    pq.write_table(pa.Table.from_pylist(rows, schema=joined_values.schema(sources)), path / joined_values.TABLE_NAME)
    pairs = sorted(
        {pair for source in sources for pair in _JOINED_TRANSCRIPTS.get(source.name, {}) if pair[0] in alleles}
    )
    by_transcript = [
        {'variant_id': vid, 'transcript_id': transcript}
        | {
            column: _JOINED_TRANSCRIPTS[source.name].get((vid, transcript), {}).get(column)
            for source in sources
            for column in source.transcript_columns
        }
        for vid, transcript in pairs
    ]
    pq.write_table(
        pa.Table.from_pylist(by_transcript, schema=joined_values.transcripts_schema(sources)),
        path / joined_values.TRANSCRIPTS_NAME,
    )
    info = joined_values.JoinedFiles(files=tuple(_joined_file(source) for source in sources))
    (path / joined_values.INFO_NAME).write_text(info.model_dump_json())


def _plugins_info(catalogue: transcript_rules.FileRecord | None) -> transcript_rules.TranscriptRulesInfo:
    """An invented record of a run of the transcript rules, which read this catalogue of branch points or none."""
    return transcript_rules.TranscriptRulesInfo(
        utrannotator_commit='0' * 40,
        nmd_plugin_commit='2' * 40,
        vep_release='0.0',
        uorf_evidence=transcript_rules.FileRecord(name='invented-uorfs.txt', bytes=1, sha256='1' * 64),
        gene_models=tuple(
            transcript_rules.GeneModelAnnotated(
                source=source,
                file=transcript_rules.FileRecord(name=gene_models.FILES[source], bytes=1, sha256='3' * 64),
                prepared_from=gene_models.PublicFile(name=f'invented.{source}.gz', bytes=1, sha256='4' * 64, stated=()),
            )
            for source in gene_models.FILES
        ),
        branch_points=catalogue,
    )


# The catalogue of branch points as the invented record of the joined files has it (_joined_file), which a run gives
# to the transcript rules as well.
_CATALOGUE = transcript_rules.FileRecord(name=f'{joined_values.BRANCH_POINTS.name}.invented', bytes=1, sha256='1' * 64)
_PLUGINS_INFO = _plugins_info(_CATALOGUE)


def _uorf(consequence: str, **fields: object) -> dict[str, Any]:
    """One record of UTRannotator as the plugins' table holds it: the fields given, and null in every other."""
    return {field.name: None for field in transcript_rules.UORF} | {'consequence': consequence} | fields


# The rows of the union's table of the transcript rules, each as (variant id, transcript id, source, columns). The
# second allele has two kinds of effect on its transcript of `transcripts`, with two records of one kind, and a row on a
# RefSeq transcript that `transcripts` lacks, and one on a feature of RefSeq's file whose id is no transcript id. The
# third allele ends a reading frame, and the NMD plugin evaluated it without a flag. The other family's allele has a
# row too.
_GAINED = _uorf('uAUG_gained', type='InFrame_oORF', kozak_context='GCCATGG', kozak_strength='Strong', distance_to_cds=9)
_SHIFTED = (
    _uorf('uFrameShift', ref_type='uORF', alt_type='OutOfFrame_oORF', ref_start_distance_to_cds=95, evidence=True),
    _uorf('uFrameShift', ref_type='uORF', alt_type='uORF', ref_start_distance_to_cds=40, evidence=False),
)
_COUNTED = {'utr5_existing_uorfs': 2, 'utr5_existing_oorfs_out_of_frame': 0, 'utr5_existing_oorfs_in_frame': 1}
_PLUGINS: tuple[tuple[str, str, str, dict[str, Any]], ...] = (
    (
        _ALLELES[1],
        'ENST01.1',
        'Ensembl',
        _COUNTED | {'utr5_consequences': ['uAUG_gained', 'uFrameShift'], 'utr5_uorfs': [_GAINED, *_SHIFTED]},
    ),
    (_ALLELES[1], 'NM_77.1', 'RefSeq', _COUNTED | {'utr5_consequences': ['uSTOP_lost'], 'utr5_uorfs': None}),
    (_ALLELES[1], 'rna-INV-GTT27-1', 'RefSeq', dict(_COUNTED)),
    (_ALLELES[2], 'ENST01.1', 'Ensembl', {'nmd_escaping': False}),
    ('chr2-500-C-A', 'ENST01.1', 'Ensembl', _COUNTED | {'utr5_consequences': ['uAUG_lost']}),
)


def _write_plugins(
    path: pathlib.Path,
    rows: Sequence[tuple[str, str, str, Mapping[str, Any]]],
    info: transcript_rules.TranscriptRulesInfo = _PLUGINS_INFO,
) -> None:
    path.mkdir()
    table = [
        {'variant_id': vid, 'transcript_id': transcript, 'source': source} | dict(columns)
        for vid, transcript, source, columns in rows
    ]
    pq.write_table(pa.Table.from_pylist(table, schema=transcript_rules.TABLE), path / transcript_rules.TABLE_NAME)
    (path / transcript_rules.INFO_NAME).write_text(info.model_dump_json())


# The tables of a family's alleles, which every family has.
_ALLELE_TABLES = ('variants', 'transcripts')
# The tables of the runs of homozygosity, which every family has, and of the regions of uniparental disomy, which the
# invented trio has for its child. They come after every other table.
_SEGMENT_TABLES = ('roh', 'upd')
# A family whose sheet row names no VCF of its larger variants.
_NO_STRUCTURAL = family_tables.Structural(sv_vcf=None, cnv_vcf=None, repeat_vcfs=())


def _inputs(
    tmp_path: pathlib.Path,
    records: Sequence[tuple[str, int, str, str, tuple[Call, ...]]] = _RECORDS,
    ped: str = _PED,
    info: annotation_tables.AnnotationInfo | None = None,
    joint: Mapping[str, tuple[float, int, int, float] | None] = _JOINT,
    proband: str | None = 'S3',
    structural: family_tables.Structural | None = None,
    scores: Sequence[echtvar_values.Source] = _SCORE_SOURCES,
    joined: Sequence[joined_values.Source] = _JOINED_SOURCES,
    joined_alleles: Sequence[str] = (*_ALLELES, 'chr2-500-C-A'),
    *,
    runs: Sequence[Mapping[str, Any]] = (),
    regions: Sequence[Mapping[str, Any]] = (),
    samples: Sequence[str] = _SAMPLES,
    assessed: bool = True,
    plugins: Sequence[tuple[str, str, str, Mapping[str, Any]]] = _PLUGINS,
    utr5: Collection[str] = (),
) -> dict[str, Any]:
    _write_vcf(tmp_path / 'family.vcf.gz', records)
    (tmp_path / 'family.ped').write_text(ped)
    # A folder of its own for each call, since a test can write a family's inputs twice.
    segments = tmp_path / f'segments-{len(list(tmp_path.glob("segments-*")))}'
    children = _assessed(ped, samples)
    invented_roh_upd.written(
        segments, samples, children if assessed else (), runs, regions, not_assessed=() if assessed else children
    )
    _write_union(tmp_path / 'union', _ALLELES, info or _info('Ensembl', 'dbSNP', 'clinvar'), utr5)
    _write_joint(tmp_path / 'joint', joint, scores)
    _write_joined(tmp_path / 'joined', joined_alleles, joined)
    # The transcript rules read the catalogue of branch points in a run that joins it, and none in any other.
    _write_plugins(
        tmp_path / 'plugins',
        plugins,
        _PLUGINS_INFO if joined_values.BRANCH_POINTS in joined else _plugins_info(None),
    )
    return {
        'family': 'fam-1',
        'vcf_path': tmp_path / 'family.vcf.gz',
        'ped_path': tmp_path / 'family.ped',
        'annotation': tmp_path / 'union',
        'archive_values': tmp_path / 'joint',
        'joined': tmp_path / 'joined',
        'plugins': tmp_path / 'plugins',
        'output': tmp_path / 'out',
        'proband': proband,
        'structural': structural or _NO_STRUCTURAL,
        'segments': segments,
    }


def _rows(path: pathlib.Path, query: str = 'SELECT * FROM t') -> list[dict[str, Any]]:
    con = duckdb.connect()
    con.read_parquet(str(path)).create_view('t')
    relation = con.sql(query)
    return [dict(zip(relation.columns, r, strict=True)) for r in relation.fetchall()]


def test_a_familys_tables_hold_its_alleles_sorted_in_chromosome_order(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path))
    out = tmp_path / 'out'
    variants = _rows(out / 'variants.parquet')
    assert [v['variant_id'] for v in variants] == _ALLELES  # the other family's allele is left out
    assert (variants[0]['qual'], variants[0]['filters']) == (50.0, ['PASS'])
    assert [t['variant_id'] for t in _rows(out / 'transcripts.parquet')] == _ALLELES
    assert manifest.alleles == len(_ALLELES)
    assert {t.table: t.rows for t in manifest.tables} == {
        'variants': len(_ALLELES),
        'transcripts': len(_ALLELES),
        'roh': 0,
        'upd': 0,
    }
    # The folder holds the tables, the manifest and the notes on the tables, and each table as the manifest records
    # it.
    assert sorted(f.name for f in out.iterdir()) == [
        'manifest.json',
        'roh.parquet',
        'tables.md',
        'transcripts.parquet',
        'upd.parquet',
        'variants.parquet',
    ]
    assert {t.table: (t.path, t.bytes) for t in manifest.tables} == {
        table: (f'{table}.parquet', (out / f'{table}.parquet').stat().st_size)
        for table in (*_ALLELE_TABLES, *_SEGMENT_TABLES)
    }
    on_disk = json.loads((out / 'manifest.json').read_text())
    assert on_disk['family'] == 'fam-1'
    assert {m['sample_id']: m['role'] for m in on_disk['members']} == {'S1': 'father', 'S2': 'mother', 'S3': 'proband'}
    assert on_disk['schema_version'] == family_tables.SCHEMA_VERSION


def test_each_members_column_holds_its_own_call_with_its_likelihoods(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    schema = pq.read_schema(path)
    # The members' columns follow the allele's, at the top level of the table and not inside a struct of their own.
    assert schema.names == [*family_tables.ALLELE.names, 'S1', 'S2', 'S3']
    assert all(schema.field(s).type.equals(family_tables.CALL, check_metadata=False) for s in ('S1', 'S2', 'S3'))
    rows = {c['variant_id']: c for c in _rows(path)}
    for (chrom, pos, ref, alt, calls), sample in (
        (record, sample) for record in _RECORDS for sample in ('S1', 'S2', 'S3')
    ):
        gt, (ad_ref, ad_alt), dp, gq, pl = calls[('S1', 'S2', 'S3').index(sample)]
        call = rows[annotation_tables.variant_id(chrom, pos, ref, alt)][sample]
        values = (call['dp'], call['gq'], call['ad_ref'], call['ad_alt'], call['pl'])
        assert values == (dp, gq, ad_ref, ad_alt, list(pl))
        assert call['gt'] == '/'.join(str(a) for a in gt)
    # pysam writes the haploid call's likelihoods padded with a missing value to the diploid calls' length.
    assert len(rows['chrX-5000000-T-C']['S1']['pl']) == 2
    assert rows['chr10-7-G-GA']['S3']['dn'] == 'DeNovo'
    assert rows['chr10-7-G-GA']['S1']['dn'] is None
    assert rows['chr2-100-A-G']['S1']['allele_balance'] == 0.5


def test_the_call_columns_follow_the_vcfs_sample_order(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path, samples=('S3', 'S1', 'S2'))
    vcf = _text_vcf(tmp_path / 'call.vcf', _GT_AD, ('0/1:5,5', '0/0:9,0', '0/0:9,0'), 'GT:AD', ('S3', 'S1', 'S2'))
    family_tables.assemble(**{**inputs, 'vcf_path': vcf})
    assert pq.read_schema(tmp_path / 'out' / 'variants.parquet').names[-3:] == ['S3', 'S1', 'S2']


def test_the_variants_table_is_written_with_its_declared_schema(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    written = pq.read_schema(tmp_path / 'out' / 'variants.parquet')
    assert written.equals(family_tables.variants_schema(('S1', 'S2', 'S3')), check_metadata=False)
    # The file itself says which columns always have a value: the allele, the flags of a joined file, and each member's
    # column and genotype. Whether the member carries the allele is none of them, because a genotype can leave it open.
    parquet = pq.read_metadata(tmp_path / 'out' / 'variants.parquet').schema
    required = {
        parquet.column(i).path for i in range(len(parquet.names)) if parquet.column(i).max_definition_level == 0
    }
    members = {f'{sample}.gt' for sample in ('S1', 'S2', 'S3')}
    flags = {column for source in _JOINED_SOURCES if source.flags for column in source.columns}
    assert required == {'chrom', 'pos', 'ref', 'alt', 'variant_id'} | flags | members


def test_the_declared_schema_leaves_out_the_columns_a_run_omits(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path, info=_info('Ensembl')))
    written = pq.read_schema(tmp_path / 'out' / 'variants.parquet')
    declared = family_tables.variants_schema(('S1', 'S2', 'S3'), manifest.omitted_columns)
    assert written.equals(declared, check_metadata=False)
    assert set(family_tables.ALLELE.names) - set(written.names) == set(manifest.omitted_columns)


def test_an_alleles_hgnc_ids_are_a_list_of_integers_and_a_lookup_by_one_finds_it(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    out = tmp_path / 'out'
    assert pq.read_schema(out / 'variants.parquet').field('hgnc_ids').type == pa.list_(pa.int32())
    assert pq.read_schema(out / 'transcripts.parquet').field('hgnc_id').type == pa.int32()
    rows = {v['variant_id']: v['hgnc_ids'] for v in _rows(out / 'variants.parquet')}
    # An allele in no gene with an id has no list rather than an empty one.
    assert rows == dict(zip(_ALLELES, _HGNC_IDS[: len(_ALLELES)], strict=True))
    # An id is found on an allele that holds it beside another.
    found = _rows(out / 'variants.parquet', 'SELECT variant_id FROM t WHERE list_contains(hgnc_ids, 90002)')
    assert sorted(f['variant_id'] for f in found) == sorted([_ALLELES[1], _ALLELES[3]])
    by_transcript = _rows(out / 'transcripts.parquet', 'SELECT variant_id FROM t WHERE hgnc_id = 90002')
    assert by_transcript == [{'variant_id': _ALLELES[3]}]


def test_an_alleles_genes_are_a_list_of_structs_and_unnest_gives_a_row_for_each_gene(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    schema = pq.read_schema(path)
    assert schema.field('genes').type == pa.list_(annotation_tables.GENE)
    # What is of one gene or one transcript of an allele is a field of an entry, and no column beside `genes`.
    of_a_gene = {field.name for field in annotation_tables.GENE} - {'worst_consequence', 'worst_impact', 'hgnc_id'}
    assert not of_a_gene & set(schema.names)
    # Each allele has its entries in the union's order, and an allele without genes no list rather than an empty one.
    rows = {v['variant_id']: v['genes'] for v in _rows(path)}
    assert rows == dict(zip(_ALLELES, _GENES[: len(_ALLELES)], strict=True))
    # A count by gene counts an allele under each of its genes, also under one without an HGNC id.
    counted = _rows(
        path,
        'SELECT gene.gene_symbol AS gene_symbol, count(*) AS alleles '
        'FROM (SELECT unnest(genes) AS gene FROM t) GROUP BY 1',
    )
    held = [g['gene_symbol'] for genes in _GENES[: len(_ALLELES)] for g in genes or ()]
    assert {c['gene_symbol']: c['alleles'] for c in counted} == {symbol: held.count(symbol) for symbol in set(held)}
    assert {'GENEA', 'GENEX'} <= set(held)


def test_an_alleles_regulatory_features_are_a_list_of_structs_and_an_allele_without_any_has_none(
    tmp_path: pathlib.Path,
) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    assert pq.read_schema(path).field('regulatory_features').type == pa.list_(annotation_tables.REGULATORY_FEATURE)
    rows = {v['variant_id']: v['regulatory_features'] for v in _rows(path)}
    assert rows == dict(zip(_ALLELES, _REGULATORY[: len(_ALLELES)], strict=True))
    by_type = _rows(
        path,
        "SELECT variant_id FROM t WHERE len(list_filter(regulatory_features, lambda f: f.type = 'promoter')) > 0",
    )
    assert by_type == [{'variant_id': _ALLELES[0]}]


def test_gnomads_groups_are_a_struct_whose_fields_a_query_reads_by_name(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    schema = pq.read_schema(path)
    for kind in ('genomes', 'exomes'):
        declared = annotation_tables.VARIANTS.field(f'gnomad_{kind}_groups').type
        assert schema.field(f'gnomad_{kind}_groups').type == declared
    rows = _rows(
        path,
        """
        SELECT variant_id, gnomad_genomes_coverage AS coverage, gnomad_genomes_groups.male.ac AS male_ac,
               greatest(gnomad_genomes_groups.afr.af, gnomad_genomes_groups.nfe.af) AS highest,
               gnomad_genomes_groups IS NULL AS no_groups, gnomad_exomes_groups IS NULL AS no_exome_groups
        FROM t
        """,
    )
    # A group without values is skipped by `greatest`, and an allele without an entry has no struct at all.
    assert rows[0] == {
        'variant_id': _ALLELES[0],
        'coverage': _COVERAGE,
        'male_ac': 3,
        'highest': 0.5,
        'no_groups': False,
        'no_exome_groups': True,
    }
    assert {(r['coverage'], r['male_ac'], r['highest'], r['no_groups']) for r in rows[1:]} == {(None, None, None, True)}
    held = {r['variant_id']: r['g'] for r in _rows(path, 'SELECT variant_id, gnomad_genomes_groups AS g FROM t')}
    assert {group: values for group, values in held[_ALLELES[0]].items() if values is not None} == _GROUPS


def test_the_clinvar_records_of_other_alleles_are_a_list_of_structs_and_an_allele_without_any_has_none(
    tmp_path: pathlib.Path,
) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    kind = pq.read_schema(path).field('clinvar_other_alleles').type
    assert kind == pa.list_(annotation_tables.CLINVAR_OTHER_ALLELE)
    rows = {v['variant_id']: v['clinvar_other_alleles'] for v in _rows(path)}
    assert set(rows) == set(_ALLELES)
    assert {vid for vid, held in rows.items() if held is not None} == {_ALLELES[0]}
    (entry,) = rows[_ALLELES[0]]
    assert {name: value for name, value in entry.items() if value is not None} == _OTHER_ALLELE
    classified = _rows(
        path,
        """
        SELECT variant_id FROM t
        WHERE len(list_filter(clinvar_other_alleles, lambda r: r.stars >= 2 AND r.classification = 'Pathogenic')) > 0
        """,
    )
    assert classified == [{'variant_id': _ALLELES[0]}]


def test_the_transcripts_table_has_the_columns_and_types_of_the_unions_with_their_values(
    tmp_path: pathlib.Path,
) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'transcripts.parquet'
    # The table is written as DuckDB returns the union's rows, with no declared schema to cast them to.
    assert pq.read_schema(path).equals(family_tables.TABLES['transcripts'].columns, check_metadata=False)
    assert [{name: row[name] for name in _PREDICTED} for row in _rows(path)] == [_PREDICTED] * len(_ALLELES)
    held = [(row['intron_offset_start'], row['intron_offset_end']) for row in _rows(path)]
    assert held == list(_OFFSETS[: len(_ALLELES)])


def test_a_window_before_an_exon_finds_the_alleles_with_an_end_in_it_by_their_intron_offsets(
    tmp_path: pathlib.Path,
) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    in_window = _rows(
        tmp_path / 'out' / 'transcripts.parquet',
        """
        SELECT variant_id FROM t
        WHERE intron_offset_start BETWEEN -44 AND -18 OR intron_offset_end BETWEEN -44 AND -18
        """,
    )
    # The base in the window and the deletion that ends in it. A base after an exon and a base in an exon are outside
    # it, and the deletion that starts before the window and ends after it has neither end in it.
    assert sorted(row['variant_id'] for row in in_window) == sorted([_ALLELES[0], _ALLELES[3]])


def test_a_call_without_likelihoods_has_none(tmp_path: pathlib.Path) -> None:
    formats = _GT_AD + '\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="x">'
    inputs = _inputs(tmp_path)
    vcf = _text_vcf(tmp_path / 'call.vcf', formats, ('0/0:9,0:.', './.:0,0:.', '0/1:5,5:50,0,50'), 'GT:AD:PL')
    family_tables.assemble(**{**inputs, 'vcf_path': vcf})
    rows = _rows(tmp_path / 'out' / 'variants.parquet', 'SELECT S1.pl AS s1, S2.pl AS s2, S3.pl AS s3 FROM t')
    assert rows == [{'s1': None, 's2': None, 's3': [50, 0, 50]}]


def test_each_allele_has_gnomads_joint_values_and_one_gnomad_lacks_has_none(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    schema = pq.read_schema(path)
    assert [(c, str(schema.field(c).type)) for c in _GNOMAD_COLUMNS] == [
        ('gnomad_joint_af', 'float'),
        ('gnomad_joint_ac', 'int32'),
        ('gnomad_joint_hom', 'int32'),
        ('gnomad_joint_faf95_max', 'float'),
    ]
    rows = {v['variant_id']: tuple(v[c] for c in _GNOMAD_COLUMNS) for v in _rows(path)}
    # The family's alleles alone, each with its own values: none for an allele gnomAD lacks, 0 where gnomAD has 0. A
    # frequency is the union's 32-bit float, bit for bit.
    assert rows == {vid: (None, None, None, None) if _JOINT[vid] is None else _JOINT[vid] for vid in _ALLELES}
    assert rows[_ALLELES[3]][0] != 0.001
    assert manifest.gnomad_joint == _JOINT_INFO
    assert json.loads((tmp_path / 'out' / 'manifest.json').read_text())['gnomad_joint']['archive'] == 'invented.zip'
    assert json.loads(schema.metadata[b'gnomad_joint']) == _JOINT_INFO.model_dump(mode='json')
    # Illumina's separate genomes and exomes columns stay, their frequencies as 32-bit floats too, and the joint
    # columns are no dated source's.
    assert {str(schema.field(c).type) for c in ('gnomad_genomes_af', 'gnomad_exomes_af')} == {'float'}
    assert not set(_GNOMAD_COLUMNS) & set(manifest.omitted_columns)


def test_a_transcript_row_has_what_the_plugins_say_of_its_allele_and_transcript(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'transcripts.parquet'
    assert pq.read_schema(path).names[-len(transcript_rules.COLUMNS) :] == transcript_rules.COLUMNS.names
    rows = {row['variant_id']: row for row in pq.read_table(path).to_pylist()}
    assert list(rows) == _ALLELES
    both = rows[_ALLELES[1]]
    assert both['utr5_consequences'] == ['uAUG_gained', 'uFrameShift']
    assert both['utr5_uorfs'] == [_GAINED, *_SHIFTED]
    assert {column: both[column] for column in _COUNTED} == _COUNTED
    assert both['nmd_escaping'] is None
    # A row that only the NMD plugin evaluated.
    ended = rows[_ALLELES[2]]
    assert ended['nmd_escaping'] is False
    assert [ended[column] for column in ('utr5_consequences', 'utr5_uorfs', *_COUNTED)] == [None] * 5
    # A transcript that neither plugin evaluated has no value in any of the columns.
    for allele in (_ALLELES[0], _ALLELES[3], _ALLELES[4]):
        assert [rows[allele][column] for column in transcript_rules.COLUMNS.names] == [None] * len(
            transcript_rules.COLUMNS
        )


def test_an_alleles_row_has_the_kinds_of_effect_over_its_transcripts(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    kinds = {row['variant_id']: row['utr5_consequences'] for row in _rows(tmp_path / 'out' / 'variants.parquet')}
    # The kinds of the transcript that `transcripts` holds, and not those of the plugins' row that it lacks.
    assert kinds == {**dict.fromkeys(_ALLELES), _ALLELES[1]: ['uAUG_gained', 'uFrameShift']}
    found = _rows(
        tmp_path / 'out' / 'variants.parquet',
        "SELECT variant_id FROM t WHERE list_contains(utr5_consequences, 'uFrameShift')",
    )
    assert found == [{'variant_id': _ALLELES[1]}]


def test_the_kinds_of_an_allele_are_those_of_all_its_transcripts_each_once(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    # A second transcript of the second allele in the union's table, with a kind that the first has and one of its own.
    second = pq.read_table(tmp_path / 'union' / 'transcripts' / 'p1.parquet').to_pylist()[1]
    assert second['variant_id'] == _ALLELES[1]
    pq.write_table(
        pa.Table.from_pylist([second | {'transcript_id': 'ENST02.3'}], schema=annotation_tables.TRANSCRIPTS),
        tmp_path / 'union' / 'transcripts' / 'p2.parquet',
    )
    other = (_ALLELES[1], 'ENST02.3', 'Ensembl', _COUNTED | {'utr5_consequences': ['uAUG_gained', 'uAUG_lost']})
    _write_plugins(tmp_path / 'more-plugins', (*_PLUGINS, other))
    family_tables.assemble(**{**inputs, 'plugins': tmp_path / 'more-plugins'})
    rows = {row['variant_id']: row for row in _rows(tmp_path / 'out' / 'variants.parquet')}
    assert rows[_ALLELES[1]]['utr5_consequences'] == ['uAUG_gained', 'uAUG_lost', 'uFrameShift']
    listed = [r['transcript_id'] for r in _rows(tmp_path / 'out' / 'transcripts.parquet')]
    assert listed == ['ENST01.1', 'ENST01.1', 'ENST02.3', 'ENST01.1', 'ENST01.1', 'ENST01.1']


def test_a_search_for_one_kind_of_record_reads_the_entries_of_its_list(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    # A field of an entry is read as u.type, also `type`, which is a word of SQL.
    found = _rows(
        tmp_path / 'out' / 'transcripts.parquet',
        'SELECT variant_id, u.consequence, u.type, u.ref_type, u.distance_to_cds, u.evidence '
        'FROM (SELECT variant_id, unnest(utr5_uorfs) AS u FROM t) '
        "WHERE u.consequence = 'uFrameShift' AND u.evidence",
    )
    assert found == [
        {
            'variant_id': _ALLELES[1],
            'consequence': 'uFrameShift',
            'type': None,
            'ref_type': 'uORF',
            'distance_to_cds': None,
            'evidence': True,
        }
    ]


def _ag_gain(distance: int, *, high_risk: bool) -> dict[str, Any]:
    """One invented gained `AG` as the table of the transcript rules holds it."""
    return {
        'branch_point_pos': 70,
        'branch_point_distance': distance,
        'acceptor_distance': distance - 30,
        'yag': True,
        'high_risk': high_risk,
        'existing_ag': False,
        'score': 4 + high_risk,
    }


# Rows of the transcript rules with gained `AG`s: the first allele gains one outside the high-risk region, the fourth
# one outside it and one in it, and the fifth one in it on a RefSeq transcript that `transcripts` lacks.
_AG_GAINS: tuple[tuple[str, str, str, dict[str, Any]], ...] = (
    (_ALLELES[0], 'ENST01.1', 'Ensembl', {'ag_gains': [_ag_gain(5, high_risk=False)]}),
    (_ALLELES[3], 'ENST01.1', 'Ensembl', {'ag_gains': [_ag_gain(5, high_risk=False), _ag_gain(12, high_risk=True)]}),
    (_ALLELES[4], 'NM_77.1', 'RefSeq', {'ag_gains': [_ag_gain(12, high_risk=True)]}),
)


def test_a_transcript_row_has_the_ags_that_its_allele_gains_and_the_alleles_row_says_whether_one_is_high_risk(
    tmp_path: pathlib.Path,
) -> None:
    family_tables.assemble(**_inputs(tmp_path, plugins=(*_PLUGINS, *_AG_GAINS)))
    gained = {
        row['variant_id']: row['ag_gains']
        for row in pq.read_table(tmp_path / 'out' / 'transcripts.parquet').to_pylist()
    }
    assert gained == {
        **dict.fromkeys(_ALLELES),
        _ALLELES[0]: _AG_GAINS[0][3]['ag_gains'],
        _ALLELES[3]: _AG_GAINS[1][3]['ag_gains'],
    }
    # True with a gained `AG` in the high-risk region on a transcript of `transcripts`, false with gained ones outside
    # it alone, and null for an allele without one: the fifth allele's is on a transcript that `transcripts` lacks.
    variants = tmp_path / 'out' / 'variants.parquet'
    flags = {row['variant_id']: row['ag_gain_high_risk'] for row in _rows(variants)}
    assert flags == {**dict.fromkeys(_ALLELES), _ALLELES[0]: False, _ALLELES[3]: True}
    assert _rows(variants, 'SELECT variant_id FROM t WHERE ag_gain_high_risk') == [{'variant_id': _ALLELES[3]}]
    found = _rows(
        tmp_path / 'out' / 'transcripts.parquet',
        'SELECT variant_id, g.branch_point_distance AS distance, g.score '
        'FROM (SELECT variant_id, unnest(ag_gains) AS g FROM t) WHERE g.high_risk',
    )
    assert found == [{'variant_id': _ALLELES[3], 'distance': 12, 'score': 5}]
    names = pq.read_schema(variants).names
    assert names[names.index('utr5_consequences') + 1 : names.index('qual')] == ['ag_gain_high_risk']


def test_a_run_without_the_catalogue_of_branch_points_leaves_out_the_columns_of_the_gained_ags(
    tmp_path: pathlib.Path,
) -> None:
    without = tuple(source for source in _JOINED_SOURCES if source is not joined_values.BRANCH_POINTS)
    manifest = family_tables.assemble(**_inputs(tmp_path, joined=without))
    assert manifest.transcript_rules.run.branch_points is None
    assert manifest.omitted_columns == ('branch_points', 'ag_gain_high_risk')
    assert manifest.transcripts_omitted_columns == ('ag_gains',)
    assert 'ag_gain_high_risk' not in pq.read_schema(tmp_path / 'out' / 'variants.parquet').names
    assert 'ag_gains' not in pq.read_schema(tmp_path / 'out' / 'transcripts.parquet').names


_OTHER_CATALOGUE = transcript_rules.FileRecord(name=_CATALOGUE.name, bytes=1, sha256='2' * 64)
CATALOGUES = {
    'the transcript rules read none and one was joined': (_JOINED_SOURCES, None),
    'the transcript rules read one and none was joined': ((joined_values.MCR,), _CATALOGUE),
    'the transcript rules read another file than was joined': (_JOINED_SOURCES, _OTHER_CATALOGUE),
}


@pytest.mark.parametrize('case', CATALOGUES)
def test_transcript_rules_of_another_catalogue_of_branch_points_than_the_joined_one_are_refused(
    tmp_path: pathlib.Path, case: str
) -> None:
    joined, read = CATALOGUES[case]
    inputs = _inputs(tmp_path, joined=joined)
    _write_plugins(tmp_path / 'other-plugins', _PLUGINS, _plugins_info(read))
    with pytest.raises(ValueError, match='both are the same file, or neither has one'):
        family_tables.assemble(**{**inputs, 'plugins': tmp_path / 'other-plugins'})


def test_the_manifest_counts_the_rows_that_did_not_meet(tmp_path: pathlib.Path) -> None:
    # The fourth and fifth alleles lie in a 5' UTR by the Annotator, and the plugins' table has no row of either.
    manifest = family_tables.assemble(**_inputs(tmp_path, utr5=(_ALLELES[1], _ALLELES[3], _ALLELES[4])))
    assert manifest.transcript_rules.run == _PLUGINS_INFO
    assert [m.source for m in manifest.transcript_rules.matching] == list(gene_models.FILES)
    ensembl, refseq = manifest.transcript_rules.matching
    # The second allele's transcript has UTRannotator's counts, and the row of the other family's allele is not
    # this family's to count.
    assert ensembl == family_tables.PluginMatching(
        source='Ensembl', rows_without_transcript=0, rows_of_other_ids=0, utr5_transcripts_without_values=2
    )
    # The plugins' row on the RefSeq transcript that `transcripts` lacks, and its row on a feature that is none.
    assert refseq == family_tables.PluginMatching(
        source='RefSeq', rows_without_transcript=1, rows_of_other_ids=1, utr5_transcripts_without_values=0
    )
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    assert written['transcript_rules']['matching'][1] == {
        'source': 'RefSeq',
        'rows_without_transcript': 1,
        'rows_of_other_ids': 1,
        'utr5_transcripts_without_values': 0,
    }
    # Both tables of the alleles carry the run's record.
    for table in _ALLELE_TABLES:
        kv = pq.read_schema(tmp_path / 'out' / f'{table}.parquet').metadata
        assert transcript_rules.TranscriptRulesInfo.model_validate_json(kv[b'transcript_rules']) == _PLUGINS_INFO


def test_a_plugins_table_of_another_union_is_refused(tmp_path: pathlib.Path) -> None:
    other = ('chr3-77-A-C', 'ENST01.1', 'Ensembl', {'nmd_escaping': True})
    with pytest.raises(ValueError, match=r"so the table is of another union, such as \['chr3-77-A-C'\]"):
        family_tables.assemble(**_inputs(tmp_path, plugins=(*_PLUGINS, other)))


def test_a_plugins_table_with_a_transcript_twice_for_an_allele_is_refused(tmp_path: pathlib.Path) -> None:
    # Each would give the allele's row of `transcripts` a second row.
    with pytest.raises(
        ValueError,
        match=rf"a transcript twice in the union's table of the transcript rules, such as \['{_ALLELES[2]}'\]",
    ):
        family_tables.assemble(**_inputs(tmp_path, plugins=(*_PLUGINS, _PLUGINS[3])))


def test_the_tables_of_a_family_do_not_change_with_the_other_alleles_of_the_union(tmp_path: pathlib.Path) -> None:
    first, second = tmp_path / 'first', tmp_path / 'second'
    first.mkdir()
    second.mkdir()
    family_tables.assemble(**_inputs(first))
    # The same family in a union whose plugins' table has rows of one more allele of another family.
    more = ('chr2-500-C-A', 'ENST09.1', 'Ensembl', {'nmd_escaping': True})
    family_tables.assemble(**_inputs(second, plugins=(*_PLUGINS, more)))
    for table in _ALLELE_TABLES:
        assert (first / 'out' / f'{table}.parquet').read_bytes() == (second / 'out' / f'{table}.parquet').read_bytes()


def test_an_alleles_dbsnp_ids_are_a_list_and_an_allele_without_any_has_none(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    kind = pq.read_schema(path).field('rsids').type
    assert pa.types.is_list(kind)
    assert kind.value_type == pa.string()
    rows = {v['variant_id']: v['rsids'] for v in _rows(path, 'SELECT variant_id, rsids FROM t')}
    assert rows == dict(zip(_ALLELES, _RSIDS[: len(_ALLELES)], strict=True))
    # An id is found on an allele that holds it beside another.
    assert _rows(path, "SELECT variant_id FROM t WHERE list_contains(rsids, 'rs2')") == [{'variant_id': _ALLELES[0]}]


def test_the_columns_of_a_dated_source_the_run_did_not_name_are_left_out(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path, info=_info('Ensembl')))
    columns = pq.read_schema(tmp_path / 'out' / 'variants.parquet').names
    assert 'rsids' not in columns
    assert not any(c.startswith('clinvar_') for c in columns)
    assert 'gnomad_genomes_af' in columns
    assert 'gnomad_joint_af' in columns
    assert 'rsids' in manifest.omitted_columns
    # Every ClinVar column is left out, also the ones of the records of other alleles and of the PubMed ids, and no
    # column of a current source is.
    clinvar = {'clinvar_records', 'clinvar_other_alleles', 'clinvar_pubmed_ids', 'clinvar_last_updated'}
    assert clinvar <= set(manifest.omitted_columns)
    assert set(manifest.omitted_columns) == {'rsids'} | {
        name for name in annotation_tables.VARIANTS.names if name.startswith('clinvar_')
    }
    assert {'gnomad_genomes_groups', 'gnomad_exomes_coverage', 'in_low_complexity_region'} <= set(columns)


def test_the_tables_carry_their_metadata_row_groups_and_bloom_filters(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(family_tables, 'ROW_GROUP_ROWS', 2)
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    metadata = pq.read_metadata(path)
    assert [metadata.row_group(i).num_rows for i in range(metadata.num_row_groups)] == [2, 2, 1]
    kv = pq.read_schema(path).metadata
    assert kv[b'table'] == b'variants'
    assert kv[b'schema_version'] == family_tables.SCHEMA_VERSION.encode()
    assert json.loads(kv[b'annotation'])['catalog'] == '209901'
    con = duckdb.connect()
    query = 'SELECT DISTINCT path_in_schema FROM parquet_metadata(?) WHERE bloom_filter_length > 0 ORDER BY 1'
    blooms = con.execute(query, [str(path)]).fetchall()
    # hgnc_ids is a list, and its Bloom filter is on the list's values.
    assert [b[0] for b in blooms] == ['hgnc_ids, list, element', 'variant_id']
    blooms = con.execute(query, [str(tmp_path / 'out' / 'transcripts.parquet')]).fetchall()
    assert [b[0] for b in blooms] == ['gene_id', 'gene_symbol', 'hgnc_id', 'transcript_id', 'variant_id']


def test_the_bloom_filter_of_a_column_the_run_omits_is_left_out_with_it(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    bloom = {**family_tables._BLOOM, 'variants': {'variant_id': 10, 'rsids.list.element': 10}}
    monkeypatch.setattr(family_tables, '_BLOOM', bloom)
    family_tables.assemble(**_inputs(tmp_path, info=_info('Ensembl')))
    con = duckdb.connect()
    query = 'SELECT DISTINCT path_in_schema FROM parquet_metadata(?) WHERE bloom_filter_length > 0 ORDER BY 1'
    assert con.execute(query, [str(tmp_path / 'out' / 'variants.parquet')]).fetchall() == [('variant_id',)]


def _value_encodings(path: pathlib.Path) -> dict[str, str]:
    """How each column of a Parquet file holds its values, by its path: DICTIONARY, or the encoding without one.

    A column chunk lists RLE for its levels beside the encoding of its values, and a chunk with a dictionary lists the
    dictionary's own encodings. A boolean column, which never has a dictionary, is left out.
    """
    metadata = pq.read_metadata(path)
    found: dict[str, set[str]] = {}
    for group in range(metadata.num_row_groups):
        for index in range(metadata.num_columns):
            chunk = metadata.row_group(group).column(index)
            if chunk.physical_type == 'BOOLEAN':
                continue
            values = {'DICTIONARY'} if chunk.has_dictionary_page else set(chunk.encodings) - {'RLE'}
            found.setdefault(chunk.path_in_schema, set()).update(values)
    assert all(len(values) == 1 for values in found.values()), found
    return {column: values.pop() for column, values in found.items()}


def test_each_column_named_for_an_encoding_is_written_with_it_and_every_other_column_with_a_dictionary(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(family_tables, 'ROW_GROUP_ROWS', 2)
    family_tables.assemble(**_inputs(tmp_path))
    out = tmp_path / 'out'
    for table in _ALLELE_TABLES:
        declared = family_tables._ENCODINGS[table]
        written = _value_encodings(out / f'{table}.parquet')
        # The fixture names every dated source, so each declared column is in its table, a nested one included.
        assert declared.items() <= written.items()
        assert {encoding for column, encoding in written.items() if column not in declared} == {'DICTIONARY'}
        # pos is sorted within a chromosome in every table, and stored as differences.
        assert written['pos'] == 'DELTA_BINARY_PACKED'
        # A column without a dictionary is compressed like the others.
        metadata = pq.read_metadata(out / f'{table}.parquet')
        assert {metadata.row_group(0).column(i).compression for i in range(metadata.num_columns)} == {'ZSTD'}
    assert {'rsids.list.element', 'genes.list.element.mane_select_hgvsc'} <= family_tables._ENCODINGS['variants'].keys()


def test_a_column_named_for_an_encoding_that_the_table_lacks_is_refused(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    encodings = {**family_tables._ENCODINGS, 'transcripts': {'gnomad_joint_af': 'PLAIN'}}
    monkeypatch.setattr(family_tables, '_ENCODINGS', encodings)
    with pytest.raises(ValueError, match=r"no columns \['gnomad_joint_af'\] to write without a dictionary"):
        family_tables.assemble(**_inputs(tmp_path))


def test_the_encodings_of_an_omitted_column_are_left_out() -> None:
    assert 'rsids.list.element' in family_tables._encodings('variants', ())
    without = family_tables._encodings('variants', ('rsids',))
    assert 'rsids.list.element' not in without
    assert without.keys() == family_tables._ENCODINGS['variants'].keys() - {'rsids.list.element'}


def test_the_position_and_the_variant_id_still_pick_out_a_row_group_in_every_table(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(family_tables, 'ROW_GROUP_ROWS', 2)
    family_tables.assemble(**_inputs(tmp_path))
    con = duckdb.connect()
    probe = 'SELECT bloom_filter_excludes FROM parquet_bloom_probe(?, ?, ?) ORDER BY row_group_id'
    for table in _ALLELE_TABLES:
        path = tmp_path / 'out' / f'{table}.parquet'
        rows = _rows(path, 'SELECT pos, variant_id FROM t')
        metadata = pq.read_metadata(path)
        groups = range(metadata.num_row_groups)
        assert len(groups) == 3
        index = {metadata.schema.column(i).path: i for i in range(metadata.num_columns)}
        for group in groups:
            held = rows[group * 2 : group * 2 + 2]
            # A row group's statistics give the range of its values, which a filter on either column skips it by.
            for column in ('pos', 'variant_id'):
                chunk = metadata.row_group(group).column(index[column])
                values = [row[column] for row in held]
                assert (chunk.statistics.min, chunk.statistics.max) == (min(values), max(values))
                assert chunk.has_column_index
                assert chunk.has_offset_index
            # The Bloom filter of variant_id rules out every row group but the one that holds the id.
            excluded = con.execute(probe, [str(path), 'variant_id', held[0]['variant_id']]).fetchall()
            assert [e[0] for e in excluded] == [other != group for other in groups]
        assert all(e[0] for e in con.execute(probe, [str(path), 'variant_id', 'chr1-1-A-C']).fetchall())
        # A lookup by either column returns the row.
        wanted = (rows[-1]['pos'], rows[-1]['variant_id'])
        lookup = 'SELECT pos, variant_id FROM read_parquet(?) WHERE '
        assert con.execute(lookup + 'variant_id = ?', [str(path), wanted[1]]).fetchall() == [wanted]
        assert wanted in con.execute(lookup + 'pos = ?', [str(path), wanted[0]]).fetchall()


def test_the_command_refuses_another_schema_version(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    with pytest.raises(SystemExit, match=r'not 0\.0\.0'):
        cli.main([*_tables_command(inputs, version='0.0.0'), '--proband', 'S3'])
    cli.main([*_tables_command(inputs), '--proband', 'S3'])
    assert (inputs['output'] / 'manifest.json').exists()


def test_the_command_refuses_a_workflow_of_another_release_of_the_pipeline(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    with pytest.raises(SystemExit, match=r'and the workflow of 0\.0\.0'):
        cli.main([*_tables_command(inputs, pipeline='0.0.0'), '--proband', 'S3'])
    # Nothing is written for it, and the workflow's own release writes a manifest that gives it.
    assert not inputs['output'].exists()
    cli.main([*_tables_command(inputs), '--proband', 'S3'])
    written = json.loads((inputs['output'] / 'manifest.json').read_text())
    assert written['pipeline_version'] == family_tables.PIPELINE_VERSION


def _tables_command(
    inputs: Mapping[str, Any],
    output: pathlib.Path | None = None,
    version: str = family_tables.SCHEMA_VERSION,
    pipeline: str = family_tables.PIPELINE_VERSION,
) -> list[str]:
    """The family-tables command of the inputs, without its proband."""
    args = ['family-tables', '--family', 'fam-1', '--ped', str(inputs['ped_path']), '--vcf', str(inputs['vcf_path'])]
    args += ['--annotation', str(inputs['annotation']), '--echtvar-values', str(inputs['archive_values'])]
    args += ['--joined-values', str(inputs['joined']), '--roh-upd', str(inputs['segments'])]
    args += ['--transcript-rules', str(inputs['plugins'])]
    args += ['--output', str(output or inputs['output'])]
    return [*args, '--schema-version', version, '--pipeline-version', pipeline]


def _check_command(
    inputs: Mapping[str, Any], family: str = 'fam-1', pipeline: str = family_tables.PIPELINE_VERSION
) -> list[str]:
    """The family-check command of the inputs, without its proband."""
    args = ['family-check', '--family', family, '--ped', str(inputs['ped_path']), '--vcf', str(inputs['vcf_path'])]
    return [*args, '--pipeline-version', pipeline]


def test_the_family_check_refuses_a_workflow_of_another_release_of_the_pipeline(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    # The first command of a run says so, in the words of the command that writes a family's folder.
    refusals = []
    for command in (_check_command(inputs, pipeline='0.0.0'), _tables_command(inputs, pipeline='0.0.0')):
        with pytest.raises(SystemExit, match=r'and the workflow of 0\.0\.0') as refused:
            cli.main([*command, '--proband', 'S3'])
        refusals.append(str(refused.value))
    assert refusals[0] == refusals[1]
    cli.main([*_check_command(inputs), '--proband', 'S3'])


def test_the_family_check_refuses_a_ped_file_of_another_family(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    cli.main([*_check_command(inputs), '--proband', 'S3'])
    with pytest.raises(ValueError, match='of family'):
        cli.main([*_check_command(inputs, family='fam-2'), '--proband', 'S3'])


def _roles(output: pathlib.Path) -> dict[str, str | None]:
    return {m['sample_id']: m['role'] for m in json.loads((output / 'manifest.json').read_text())['members']}


def test_the_commands_take_the_proband_as_stated_and_none_where_none_is_designated(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    cli.main([*_check_command(inputs), '--no-proband'])
    # The mother is named, although the PED file has the daughter as the only affected member.
    cli.main([*_check_command(inputs), '--proband', 'S2'])
    cli.main([*_tables_command(inputs), '--proband', 'S2'])
    assert _roles(inputs['output']) == {'S1': None, 'S2': 'proband', 'S3': None}
    cli.main([*_tables_command(inputs, output=tmp_path / 'none'), '--no-proband'])
    assert _roles(tmp_path / 'none') == {'S1': None, 'S2': None, 'S3': None}


@pytest.mark.parametrize('stated', [[], ['--proband', 'S3', '--no-proband']], ids=['neither', 'both'])
def test_the_commands_refuse_to_run_unless_the_proband_is_stated_one_way(
    tmp_path: pathlib.Path, capsys: pytest.CaptureFixture[str], stated: list[str]
) -> None:
    inputs = _inputs(tmp_path)
    for command in (_check_command(inputs), _tables_command(inputs)):
        with pytest.raises(SystemExit):
            cli.main([*command, *stated])
        assert '--proband' in capsys.readouterr().err
    assert not inputs['output'].exists()


# A brother of the daughter who is in the PED file and was not sequenced.
_PED_WITH_BROTHER = _PED + 'fam-1\tS4\tS1\tS2\t1\t2\n'
PROBANDS_REFUSED = {
    'a proband the PED file lacks': (_PED, 'S9', "the proband 'S9' of 'fam-1' is not an individual of its PED file"),
    'a proband the VCF lacks': (_PED_WITH_BROTHER, 'S4', "the proband 'S4' of 'fam-1' is not a sample of its VCF"),
    'an empty id': (_PED, '', "the proband '' of 'fam-1' is not an individual of its PED file"),
}


@pytest.mark.parametrize('case', PROBANDS_REFUSED)
def test_a_proband_that_is_not_a_sequenced_member_of_the_family_is_refused(tmp_path: pathlib.Path, case: str) -> None:
    ped, proband, message = PROBANDS_REFUSED[case]
    inputs = _inputs(tmp_path, ped=ped, proband=proband)
    with pytest.raises(ValueError, match=message):
        family_tables.check_inputs('fam-1', inputs['ped_path'], inputs['vcf_path'], proband, _NO_STRUCTURAL)
    with pytest.raises(ValueError, match=message):
        cli.main([*_check_command(inputs), '--proband', proband])
    with pytest.raises(ValueError, match=message):
        family_tables.assemble(**inputs)
    assert not inputs['output'].exists()


_NOBODY: tuple[Call, Call, Call] = (_REF, _REF, _REF)
REFUSED = {
    'an allele the union lacks': (
        {'records': [*_RECORDS, ('chr2', 900, 'T', 'A', (_HET, _REF, _HET))]},
        "alleles the union's annotation lacks",
    ),
    "an allele the union's values from the echtvar archives lack": (
        {'joint': {vid: _JOINT[vid] for vid in _ALLELES[1:]}},
        "alleles the union's values from the echtvar archives lack, such as \\['chr1-5-C-T'\\]",
    ),
    "an allele the union's values from the joined files lack": (
        {'joined_alleles': _ALLELES[1:]},
        "alleles the union's values from the joined files lack, such as \\['chr1-5-C-T'\\]",
    ),
    'an allele off the primary chromosomes': (
        {'records': [*_RECORDS, ('chr1_KI270706v1_random', 9, 'T', 'A', (_HET, _REF, _HET))]},
        'primary chromosome',
    ),
    'an allele nobody carries': ({'records': [*_RECORDS, ('chr2', 100, 'A', 'G', _NOBODY)]}, 'no member carries'),
    'a repeated allele': ({'records': [*_RECORDS, _RECORDS[0]]}, 'repeats alleles'),
    'a PED file of another family': ({'ped': _PED.replace('fam-1', 'fam-2')}, 'of family'),
    'a VCF sample the PED file lacks': (
        {'ped': 'fam-1\tS2\t0\t0\t2\t1\nfam-1\tS3\t0\tS2\t2\t2\n'},
        'lacks the VCF samples',
    ),
}


@pytest.mark.parametrize('case', REFUSED)
def test_an_input_outside_the_contract_is_refused(tmp_path: pathlib.Path, case: str) -> None:
    changes, message = REFUSED[case]
    with pytest.raises(ValueError, match=message):
        family_tables.assemble(**_inputs(tmp_path, **changes))


def test_a_record_of_two_alleles_is_refused(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    header = pysam.VariantFile(str(inputs['vcf_path'])).header
    with pysam.VariantFile(str(tmp_path / 'two.vcf.gz'), 'wz', header=header) as vcf:
        record = vcf.new_record(contig='chr1', start=4, alleles=('C', 'T', 'G'))
        record.samples['S3']['GT'] = (0, 1)
        vcf.write(record)
    with pytest.raises(ValueError, match='one alternate allele'):
        family_tables.assemble(**{**inputs, 'vcf_path': tmp_path / 'two.vcf.gz'})


def _text_vcf(
    path: pathlib.Path,
    formats: str,
    sample_values: Sequence[str],
    format_keys: str,
    samples: Sequence[str] = ('S1', 'S2', 'S3'),
) -> pathlib.Path:
    """A one-record VCF written as text, for values a pysam writer would refuse or convert."""
    lines = [
        '##fileformat=VCFv4.2',
        '##contig=<ID=chr1,length=1000>',
        formats,
        '\t'.join(['#CHROM', 'POS', 'ID', 'REF', 'ALT', 'QUAL', 'FILTER', 'INFO', 'FORMAT', *samples]),
        '\t'.join(['chr1', '5', '.', 'C', 'T', '50', 'PASS', '.', format_keys, *sample_values]),
    ]
    path.write_text('\n'.join(lines) + '\n')
    return path


_GT = '##FORMAT=<ID=GT,Number=1,Type=String,Description="x">'
_GT_AD = _GT + '\n##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">'
CALLS_REFUSED = {
    'allele depths for more than the two alleles': (_GT_AD, ('0/0:9,0', '0/0:9,0', '0/1:5,5,1'), 'GT:AD', 'AD'),
    'allele depths that are not integers': (
        _GT + '\n##FORMAT=<ID=AD,Number=R,Type=Float,Description="x">',
        ('0/0:9,0', '0/0:9,0', '0/1:5.5,5'),
        'GT:AD',
        'not a depth of the reference and one of the allele',
    ),
    'one depth for the two alleles': (
        _GT + '\n##FORMAT=<ID=AD,Number=1,Type=Integer,Description="x">',
        ('0/0:9', '0/0:9', '0/1:5'),
        'GT:AD',
        'not a depth of the reference and one of the allele',
    ),
    'a depth that is not an integer': (
        _GT_AD + '\n##FORMAT=<ID=DP,Number=1,Type=Float,Description="x">',
        ('0/0:9,0:9.5', '0/0:9,0:9', '0/1:5,5:10'),
        'GT:AD:DP',
        'not an integer',
    ),
    'a quality that is not a number': (
        _GT_AD + '\n##FORMAT=<ID=DQ,Number=1,Type=String,Description="x">',
        ('0/0:9,0:.', '0/0:9,0:.', '0/1:5,5:high'),
        'GT:AD:DQ',
        'not a number',
    ),
    'a sample filter that is not a string': (
        _GT_AD + '\n##FORMAT=<ID=FT,Number=1,Type=Integer,Description="x">',
        ('0/0:9,0:1', '0/0:9,0:1', '0/1:5,5:1'),
        'GT:AD:FT',
        'not a string',
    ),
    "likelihoods of a diploid call that are a haploid one's": (
        _GT_AD + '\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="x">',
        ('0/0:9,0:0,90', '0/0:9,0:0,90,900', '0/1:5,5:50,0,50'),
        'GT:AD:PL',
        'a call of 2 alleles has 3',
    ),
    "likelihoods of a haploid call that are a diploid one's": (
        _GT_AD + '\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="x">',
        ('0:9,0:0,90,900', '0/0:9,0:0,90,900', '0/1:5,5:50,0,50'),
        'GT:AD:PL',
        'a call of 1 alleles has 2',
    ),
    'a likelihood missing beside others': (
        _GT_AD + '\n##FORMAT=<ID=PL,Number=G,Type=Integer,Description="x">',
        ('0/0:9,0:0,.,900', '0/0:9,0:0,90,900', '0/1:5,5:50,0,50'),
        'GT:AD:PL',
        'each present',
    ),
    'likelihoods that are not a list': (
        _GT_AD + '\n##FORMAT=<ID=PL,Number=1,Type=Integer,Description="x">',
        ('0/0:9,0:7', '0/0:9,0:7', '0/1:5,5:7'),
        'GT:AD:PL',
        'not a list of likelihoods',
    ),
    'likelihoods that are not integers': (
        _GT_AD + '\n##FORMAT=<ID=PL,Number=G,Type=Float,Description="x">',
        ('0/0:9,0:0,90.5,900', '0/0:9,0:0,90,900', '0/1:5,5:50,0,50'),
        'GT:AD:PL',
        'integer likelihoods',
    ),
    'no genotypes': (
        '##FORMAT=<ID=AD,Number=R,Type=Integer,Description="x">',
        ('9,0', '9,0', '5,5'),
        'AD',
        'no GT',
    ),
}


@pytest.mark.parametrize('case', CALLS_REFUSED)
def test_a_call_outside_the_contract_is_refused(tmp_path: pathlib.Path, case: str) -> None:
    formats, values, keys, message = CALLS_REFUSED[case]
    inputs = _inputs(tmp_path)
    vcf = _text_vcf(tmp_path / 'call.vcf', formats, values, keys)
    with pytest.raises(ValueError, match=message):
        family_tables.assemble(**{**inputs, 'vcf_path': vcf})


def test_a_call_with_an_allele_missing_says_only_what_its_called_alleles_decide(tmp_path: pathlib.Path) -> None:
    # ./1 holds a copy of the allele whatever the missing allele is. 0/. and ./. say neither that the member carries the
    # allele nor that it does not, since a missing allele may be the allele. None of the three says on how many copies
    # the allele lies, so none has a zygosity.
    inputs = _inputs(tmp_path)
    vcf = _text_vcf(tmp_path / 'call.vcf', _GT_AD, ('./1:10,10', '0/.:20,0', './.:0,0'), 'GT:AD')
    family_tables.assemble(**{**inputs, 'vcf_path': vcf})
    (row,) = _rows(tmp_path / 'out' / 'variants.parquet')
    assert [(row[s]['gt'], row[s]['carries'], row[s]['zygosity']) for s in ('S1', 'S2', 'S3')] == [
        ('./1', True, None),
        ('0/.', None, None),
        ('./.', None, None),
    ]


def test_a_calls_filters_are_a_list_of_names_as_the_records_are(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    formats = _GT_AD + '\n##FORMAT=<ID=FT,Number=1,Type=String,Description="x">'
    vcf = _text_vcf(
        tmp_path / 'call.vcf', formats, ('0/1:10,10:PASS', '0/0:20,0:.', '0/1:5,5:LowDepth;LowGQ'), 'GT:AD:FT'
    )
    family_tables.assemble(**{**inputs, 'vcf_path': vcf})
    path = tmp_path / 'out' / 'variants.parquet'
    schema = pq.read_schema(path)
    assert schema.field('S1').type.field('ft').type == schema.field('filters').type == pa.list_(pa.string())
    (row,) = _rows(path)
    # A call that passed holds the one name PASS, as the record does, and a call without filters has no list.
    assert row['filters'] == ['PASS']
    assert [row[s]['ft'] for s in ('S1', 'S2', 'S3')] == [['PASS'], None, ['LowDepth', 'LowGQ']]
    # One condition finds a filter among several.
    found = _rows(
        path, "SELECT variant_id FROM t WHERE list_contains(S3.ft, 'LowGQ') AND NOT list_contains(S1.ft, 'LowGQ')"
    )
    assert len(found) == 1


_UNCALLED: Call = ((None, None), (0, 0), 0, 0, (0, 0, 0))


def test_a_filter_for_a_parent_who_does_not_carry_an_allele_leaves_out_a_parent_without_a_call(
    tmp_path: pathlib.Path,
) -> None:
    # The father has no call of the insertion that the daughter carries. At chr1:5 both parents are called for the
    # reference.
    records = [
        (chrom, pos, ref, alt, (_UNCALLED, *calls[1:]) if (chrom, pos) == ('chr10', 7) else calls)
        for chrom, pos, ref, alt, calls in _RECORDS
    ]
    family_tables.assemble(**_inputs(tmp_path, records=records))
    path = tmp_path / 'out' / 'variants.parquet'
    (insertion,) = _rows(path, "SELECT S1 AS father FROM t WHERE variant_id = 'chr10-7-G-GA'")
    father = insertion['father']
    assert (father['gt'], father['carries'], father['zygosity']) == ('./.', None, None)

    def in_neither_parent(father: str) -> set[str]:
        query = f'SELECT variant_id FROM t WHERE S3.carries AND {father} AND NOT S2.carries'  # noqa: S608 (the conditions of this test)
        return {row['variant_id'] for row in _rows(path, query)}

    called_without = in_neither_parent('NOT S1.carries')
    assert 'chr1-5-C-T' in called_without
    assert 'chr10-7-G-GA' not in called_without
    # A parent who is called and lacks the allele is the one that hom_ref names.
    assert called_without == in_neither_parent("S1.zygosity = 'hom_ref'")
    # A reader who also wants the alleles that the father is not shown to carry asks for that.
    assert in_neither_parent('S1.carries IS NOT TRUE') - called_without == {'chr10-7-G-GA'}


def test_a_member_of_unknown_phenotype_is_null_in_the_manifest(tmp_path: pathlib.Path) -> None:
    # The parents' phenotypes are unknown, written as 0 and as -9, and the daughter has an unaffected sister who was
    # not sequenced.
    ped = 'fam-1\tS1\t0\t0\t1\t0\nfam-1\tS2\t0\t0\t2\t-9\nfam-1\tS3\tS1\tS2\t2\t2\nfam-1\tS4\tS1\tS2\t2\t1\n'
    manifest = family_tables.assemble(**_inputs(tmp_path, ped=ped))
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    assert {m['sample_id']: m['affected'] for m in written['members']} == {
        'S1': None,
        'S2': None,
        'S3': True,
        'S4': False,
    }
    # The roles are the sheet's and the PED file's parents, whatever the phenotypes.
    assert {m['sample_id']: m['role'] for m in written['members']} == {
        'S1': 'father',
        'S2': 'mother',
        'S3': 'proband',
        'S4': None,
    }
    assert family_tables.FamilyManifest.model_validate(written) == manifest
    # A manifest states each member's phenotype, also where it is unknown: the key is not left out for a null.
    without = [{key: value for key, value in m.items() if key != 'affected'} for m in written['members']]
    with pytest.raises(pydantic.ValidationError, match='affected\n  Field required'):
        family_tables.FamilyManifest.model_validate({**written, 'members': without})


def test_a_member_carries_an_allele_that_its_genotype_holds_a_copy_of(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    path = tmp_path / 'out' / 'variants.parquet'
    kind = pq.read_schema(path).field('S1').type
    assert [kind.field(i).name for i in range(3)] == ['gt', 'carries', 'zygosity']
    assert kind.field('carries').type == pa.bool_()
    assert kind.field('carries').nullable
    rows = {v['variant_id']: v for v in _rows(path)}
    for (chrom, pos, ref, alt, calls), sample in (
        (record, sample) for record in _RECORDS for sample in ('S1', 'S2', 'S3')
    ):
        gt = calls[('S1', 'S2', 'S3').index(sample)][0]
        assert rows[annotation_tables.variant_id(chrom, pos, ref, alt)][sample]['carries'] == (1 in gt)
    # A haploid call of the allele carries it, as the child's on chrM, and one of the reference does not.
    assert [rows['chrM-100-A-G'][s]['carries'] for s in ('S1', 'S2', 'S3')] == [False, False, True]
    carriers = _rows(path, 'SELECT variant_id FROM t WHERE S1.carries')
    assert [c['variant_id'] for c in carriers] == ['chr2-100-A-G']


# None of these families brings a VCF of its larger variants: a column of sv or of repeats is refused all the same.
COLUMN_CLASHES = {
    'a sample named as an allele column, in another case': (('S1', 'S2', 'POS'), "column name 'pos'"),
    'a sample named as an annotation column': (('S1', 'S2', 'revel'), "column name 'revel'"),
    "a sample named as a column of the family's record": (('S1', 'S2', 'Filters'), "column name 'filters'"),
    'two samples whose names differ only in case': (('S1', 's1', 'S3'), "column name 'S1'"),
    'a sample named as a column of sv, in another case': (
        ('S1', 'S2', 'SV_ID'),
        "column name 'sv_id' in the sv table",
    ),
    'a sample named as a column of repeats': (
        ('S1', 'S2', 'repeat_unit'),
        "column name 'repeat_unit' in the repeats table",
    ),
    "a sample named as a column of STRchive's, which a run can leave out": (
        ('S1', 'S2', 'strchive_id'),
        "column name 'strchive_id' in the repeats table",
    ),
}


@pytest.mark.parametrize('case', COLUMN_CLASHES)
def test_a_sample_that_cannot_name_its_own_column_is_refused(tmp_path: pathlib.Path, case: str) -> None:
    samples, message = COLUMN_CLASHES[case]
    inputs = _inputs(tmp_path)
    ped = ''.join(f'fam-1\t{s}\t0\t0\t1\t1\n' for s in samples)
    (tmp_path / 'clash.ped').write_text(ped)
    vcf = _text_vcf(tmp_path / 'call.vcf', _GT_AD, ('0/1:5,5', '0/0:9,0', '0/0:9,0'), 'GT:AD', samples)
    with pytest.raises(ValueError, match=message):
        family_tables.check_inputs('fam-1', tmp_path / 'clash.ped', vcf, None, _NO_STRUCTURAL)
    with pytest.raises(ValueError, match=message):
        family_tables.assemble(**{**inputs, 'vcf_path': vcf, 'ped_path': tmp_path / 'clash.ped', 'proband': None})


def test_no_sample_can_take_the_name_of_a_column_of_a_table_that_holds_the_members() -> None:
    # Also a column that a run without its source leaves out: a name is refused whatever the run's sources.
    assert {'chrom', 'hgnc_ids', 'rsids', 'clinvar_records', 'gnomad_joint_af', 'qual'} <= set(
        family_tables.ALLELE.names
    )
    assert family_tables.ROW_COLUMNS.keys() == {'variants', 'sv', 'repeats'}
    first: dict[str, str] = {}
    for table, columns in family_tables.ROW_COLUMNS.items():
        for column in columns.names:
            # A column that several tables have is reported for the first of them.
            held = first.setdefault(column, table)
            for sample in (column, column.upper()):
                with pytest.raises(ValueError, match=f'column name {column!r} in the {held} table'):
                    family_tables.check_column_names(['S1', sample])
    assert {first[column] for column in ('caller', 'small_variant_id', 'repeat_unit')} == {'sv', 'repeats'}
    family_tables.check_column_names(['S1', 'S2', 'S3'])


def test_the_reserved_names_are_the_columns_before_the_members_in_each_table(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path)})
    for table, columns in family_tables.ROW_COLUMNS.items():
        written = pq.read_schema(tmp_path / 'out' / f'{table}.parquet')
        assert written.names == [*columns.names, 'S1', 'S2', 'S3'], table
        assert all(pa.types.is_struct(written.field(sample).type) for sample in ('S1', 'S2', 'S3')), table


def test_a_call_of_a_larger_variant_has_the_fields_it_shares_with_a_small_variants_under_one_name_and_type() -> None:
    small = {field.name: field for field in family_tables.CALL}
    larger = {field.name: field for field in sv_tables.CALL}
    shared = [name for name in small if name in larger]
    assert shared == ['gt', 'carries', 'zygosity', 'gq', 'pl', 'ft', 'dn', 'dq']
    assert all(small[name].equals(larger[name]) for name in shared)
    # They stand in the same order in both, the fields of one kind of variant between them.
    assert [name for name in larger if name in small] == shared
    assert list(larger)[:3] == list(small)[:3] == ['gt', 'carries', 'zygosity']
    # A repeat's genotype is written as a call's is; the table has a row for every repeat, so nothing is carried.
    repeat = {field.name: field for field in repeat_tables.CALL}
    assert repeat['gt'].equals(small['gt'])
    assert not {'carries', 'zygosity'} & repeat.keys()


# Two affected children of unaffected parents: the sheet's proband decides the roles, whoever is affected.
_SIBLINGS = _PED_WITH_BROTHER
_EVERYONE = {'S1', 'S2', 'S3', 'S4'}
ROLES = {
    'the child of a trio': (_PED, {'S1', 'S2', 'S3'}, 'S3', {'S1': 'father', 'S2': 'mother', 'S3': 'proband'}),
    'a parent not sequenced': (_PED, {'S2', 'S3'}, 'S3', {'S2': 'mother', 'S3': 'proband'}),
    'the first of two affected children': (
        _SIBLINGS,
        _EVERYONE,
        'S3',
        {'S1': 'father', 'S2': 'mother', 'S3': 'proband'},
    ),
    'the second of two affected children': (
        _SIBLINGS,
        _EVERYONE,
        'S4',
        {'S1': 'father', 'S2': 'mother', 'S4': 'proband'},
    ),
    'an unaffected founder': (_SIBLINGS, _EVERYONE, 'S1', {'S1': 'proband'}),
    'no proband, with an affected child': (_PED, {'S1', 'S2', 'S3'}, None, {}),
    'no proband, with two affected children': (_SIBLINGS, _EVERYONE, None, {}),
}


@pytest.mark.parametrize('case', ROLES)
def test_the_roles_are_the_named_proband_and_its_sequenced_parents(tmp_path: pathlib.Path, case: str) -> None:
    text, sequenced, proband, roles = ROLES[case]
    (tmp_path / 'family.ped').write_text(text)
    assert family_tables.member_roles(pedigree.read(tmp_path / 'family.ped'), sequenced, proband) == roles


# The tables of the larger variants, from the invented VCFs of structural_vcfs.

_SV_META = (*structural_vcfs.SV_INFO, *structural_vcfs.SV_FORMAT)
_CNV_META = (*structural_vcfs.CNV_INFO, *structural_vcfs.CNV_FORMAT)
# The sv table of a family whose run named every dated source: the record's columns, the annotation's, the members'.
_SV_SCHEMA = family_tables.sv_schema(('S1', 'S2', 'S3'))
# The rows of sv in the table's order: by chromosome, position and end, both callers' records together.
_SV_ROWS = (
    'inv:DEL:1',
    'inv:LOSS:1',
    'inv:DEL:2',
    'inv:BND:1:0',
    'inv:GAIN:1',
    'inv:INS:1',
    'inv:BND:1:1',
    'inv:CNV:1',
    'inv:LOSS:2',
    'inv:DEL:3',
    'inv:GAIN:2',
    'inv:GAIN:3',
    'inv:DUP:TANDEM:1',
    'inv:LOSS:3',
    'inv:GAIN:4',
)


# The sources of the run that annotated the family's alleles in _inputs, which annotates its structural variants too.
_SOURCES = ('Ensembl', 'dbSNP', 'clinvar')
# Another family of the group, with records of its own.
_OTHER_FAMILY = {'fam-2': invented_sv_annotation.CALLERS}


def _larger(
    tmp_path: pathlib.Path,
    sv: Sequence[structural_vcfs.Record] | None = structural_vcfs.SV_RECORDS,
    cnv: Sequence[structural_vcfs.Record] | None = structural_vcfs.CNV_RECORDS,
    repeats: bool = True,
    alleles: Mapping[str, tuple[str, str, str, str]] | None = structural_vcfs.SV_ALLELES,
    samples: Sequence[str] = structural_vcfs.SAMPLES,
    annotated: Any = None,  # noqa: ANN401 (what invented_sv_annotation.annotate takes)
    sources: Sequence[str] = _SOURCES,
    group: Mapping[str, Sequence[Sequence[structural_vcfs.Record]]] | None = None,
    ranges: bool = True,
) -> dict[str, Any]:
    """The arguments of assemble that name a family's larger variants; None leaves a VCF out.

    A family with a caller's VCF also gets the annotation of its group's structural variants, which `annotated` gives
    each site's position line of and whose run named `sources`. The group is the family alone, or the families of
    `group`, whose records then stand for this family's too. The run gives the invented release of STRchive unless
    `ranges` is false.
    """
    folder = tmp_path / 'larger'
    folder.mkdir()
    structural = family_tables.Structural(
        sv_vcf=None if sv is None else structural_vcfs.write(folder / 'sv.vcf', _SV_META, sv, samples),
        cnv_vcf=None if cnv is None else structural_vcfs.write(folder / 'cnv.vcf', _CNV_META, cnv, samples),
        repeat_vcfs=structural_vcfs.write_repeats(folder) if repeats else (),
    )
    sv_alleles = None if alleles is None else structural_vcfs.write_sv_alleles(folder / 'sv-alleles.vcf', alleles)
    callers = [records for records in (sv, cnv) if records is not None]
    sv_annotated = None
    if callers:
        families = {'fam-1': callers} if group is None else group
        sv_annotated = invented_sv_annotation.annotate(folder / 'annotation', families, annotated, sources)
    release = invented_strchive.release(folder) if ranges else None
    return {'structural': structural, 'sv_alleles': sv_alleles, 'sv_annotated': sv_annotated, 'ranges': release}


def test_a_family_with_the_vcfs_of_its_larger_variants_gets_their_tables(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path)})
    out = tmp_path / 'out'
    assert {t.table: t.rows for t in manifest.tables} == {
        'variants': len(_ALLELES),
        'transcripts': len(_ALLELES),
        'sv': len(_SV_ROWS),
        # One invented transcript for each allele: the segment that one member loses and another gains has two.
        'sv_transcripts': len(_SV_ROWS) + 1,
        'repeats': len(structural_vcfs.REPEAT_IDS),
        'roh': 0,
        'upd': 0,
    }
    assert manifest.sv_callers == ('sv', 'cnv')
    assert manifest.alleles == len(_ALLELES)
    assert all((out / t.path).stat().st_size == t.bytes for t in manifest.tables)
    # Both callers' records in one order, and nothing off the primary chromosomes.
    assert [r['sv_id'] for r in _rows(out / 'sv.parquet')] == list(_SV_ROWS)
    assert [r['repeat_id'] for r in _rows(out / 'repeats.parquet')] == list(structural_vcfs.REPEAT_IDS)
    callers = {r['sv_id']: r['caller'] for r in _rows(out / 'sv.parquet')}
    assert {sv_id for sv_id, caller in callers.items() if caller == 'cnv'} == set(structural_vcfs.CNV_CALLS)
    # The tables are written with their declared schemas; sv ends with a call column per member.
    assert pq.read_schema(out / 'sv.parquet').equals(_SV_SCHEMA, check_metadata=False)
    assert pq.read_schema(out / 'sv_transcripts.parquet').equals(
        sv_tables.transcripts_schema(sv_annotation.TRANSCRIPT_COLUMNS), check_metadata=False
    )
    assert pq.read_schema(out / 'repeats.parquet').equals(
        family_tables.repeats_schema(('S1', 'S2', 'S3')), check_metadata=False
    )
    # The alleles' tables are as without the larger variants.
    assert [v['variant_id'] for v in _rows(out / 'variants.parquet')] == _ALLELES
    assert json.loads((out / 'manifest.json').read_text())['sv_callers'] == ['sv', 'cnv']


def test_a_family_without_such_vcfs_has_no_table_of_them(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path))
    assert [t.table for t in manifest.tables] == [*_ALLELE_TABLES, *_SEGMENT_TABLES]
    assert manifest.sv_callers == ()
    assert (manifest.sv_annotation, manifest.sv_omitted_columns) == (None, ())
    assert (manifest.strchive, manifest.repeats_omitted_columns) == (None, ())
    assert sorted(f.name for f in (tmp_path / 'out').iterdir()) == [
        'manifest.json',
        'roh.parquet',
        'tables.md',
        'transcripts.parquet',
        'upd.parquet',
        'variants.parquet',
    ]


@pytest.mark.parametrize('larger', [False, True])
def test_a_familys_folder_holds_the_packages_notes_on_the_tables_as_its_manifest_names_them(
    tmp_path: pathlib.Path, larger: bool
) -> None:
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **(_larger(tmp_path) if larger else {})})
    packaged = importlib.resources.files(case_annotation).joinpath(family_tables.NOTES).read_bytes()
    written = (tmp_path / 'out' / manifest.notes.path).read_bytes()
    # Byte for byte the file of the package that wrote the tables, so it describes the tables beside it.
    assert written == packaged
    assert manifest.notes == family_tables.NotesFile(
        path='tables.md', bytes=len(packaged), sha256=hashlib.sha256(packaged).hexdigest()
    )
    recorded = json.loads((tmp_path / 'out' / 'manifest.json').read_text())['notes']
    assert recorded == {'path': 'tables.md', 'bytes': len(written), 'sha256': hashlib.sha256(written).hexdigest()}


def test_the_manifest_gives_the_release_of_the_pipeline_that_wrote_the_folder(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path))
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    # The version of the installed package, which tests/test_package.py holds to the workflow's and the contract's.
    installed = importlib.metadata.version('case-annotation-tools')
    assert written['pipeline_version'] == manifest.pipeline_version == installed
    without = {name: value for name, value in written.items() if name != 'pipeline_version'}
    with pytest.raises(pydantic.ValidationError, match='pipeline_version\n  Field required'):
        family_tables.FamilyManifest.model_validate(without)


def test_the_manifest_of_a_family_without_such_vcfs_states_that_it_has_none(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path))
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    assert written.keys() == family_tables.FamilyManifest.model_fields.keys()
    assert (written['sv_callers'], written['sv_annotation'], written['sv_omitted_columns']) == ([], None, [])
    assert (written['strchive'], written['repeats_omitted_columns']) == (None, [])
    assert family_tables.FamilyManifest.model_validate(written) == manifest


@pytest.mark.parametrize('key', family_tables.FamilyManifest.model_fields)
def test_a_manifest_without_one_of_its_keys_is_refused(tmp_path: pathlib.Path, key: str) -> None:
    # Also a key whose value says that the family has nothing for it, as each key of the larger variants does here.
    family_tables.assemble(**_inputs(tmp_path))
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    without = {name: value for name, value in written.items() if name != key}
    with pytest.raises(pydantic.ValidationError, match=f'{key}\n  Field required'):
        family_tables.FamilyManifest.model_validate(without)


def test_a_manifest_with_a_key_the_model_does_not_know_is_refused(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**_inputs(tmp_path))
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    with pytest.raises(pydantic.ValidationError, match='sv_caller\n  Extra inputs are not permitted'):
        family_tables.FamilyManifest.model_validate({**written, 'sv_caller': ['sv']})


_SV_TABLES = ('sv', 'sv_transcripts')
TABLES_BY_INPUT = {
    'a structural-variant VCF alone': ({'cnv': None, 'repeats': False}, _SV_TABLES, ('sv',)),
    'a copy-number VCF alone': ({'sv': None, 'alleles': None, 'repeats': False}, _SV_TABLES, ('cnv',)),
    'repeat VCFs alone': ({'sv': None, 'alleles': None, 'cnv': None}, ('repeats',), ()),
}


@pytest.mark.parametrize('case', TABLES_BY_INPUT)
def test_a_family_gets_the_tables_of_the_vcfs_it_brings(tmp_path: pathlib.Path, case: str) -> None:
    given, tables, callers = TABLES_BY_INPUT[case]
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path, **given)})
    assert [t.table for t in manifest.tables] == [*_ALLELE_TABLES, *tables, *_SEGMENT_TABLES]
    assert manifest.sv_callers == callers
    if callers:
        assert {r['caller'] for r in _rows(tmp_path / 'out' / 'sv.parquet')} == set(callers)


def test_a_structural_variant_that_is_an_allele_of_variants_names_it(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path)})
    out = tmp_path / 'out'
    linked = {r['sv_id']: r['small_variant_id'] for r in _rows(out / 'sv.parquet') if r['small_variant_id']}
    # The insertion is the family's allele. The deletion's normalised allele is none of them, and a symbolic allele,
    # a breakend and a copy-number segment have no sequence to compare.
    assert linked == {'inv:INS:1': 'chr10-7-G-GA'}
    joined = 'SELECT sv_id, v.rsids FROM t JOIN read_parquet(?) v ON t.small_variant_id = v.variant_id'
    con = duckdb.connect()
    con.read_parquet(str(out / 'sv.parquet')).create_view('t')
    assert con.execute(joined, [str(out / 'variants.parquet')]).fetchall() == [('inv:INS:1', ['rs3'])]


def test_an_allele_that_the_familys_variants_lack_links_nothing(tmp_path: pathlib.Path) -> None:
    # chr2-500-C-A is another family's allele, which the union's tables hold and this family's variants do not.
    alleles = {**structural_vcfs.SV_ALLELES, 'inv:DEL:2': ('chr2', '500', 'C', 'A')}
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path, alleles=alleles)})
    rows = {r['sv_id']: r['small_variant_id'] for r in _rows(tmp_path / 'out' / 'sv.parquet')}
    assert rows['inv:DEL:2'] is None


def test_the_member_columns_of_the_larger_variants_follow_the_familys_vcf(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path, samples=('S3', 'S1', 'S2'))
    vcf = _text_vcf(tmp_path / 'call.vcf', _GT_AD, ('0/1:5,5', '0/0:9,0', '0/0:9,0'), 'GT:AD', ('S3', 'S1', 'S2'))
    family_tables.assemble(**{**inputs, **_larger(tmp_path), 'vcf_path': vcf})
    out = tmp_path / 'out'
    sv = pq.read_schema(out / 'sv.parquet')
    assert sv.names == [*family_tables.ROW_COLUMNS['sv'].names, 'S3', 'S1', 'S2']
    assert all(sv.field(s).type.equals(sv_tables.CALL, check_metadata=False) for s in ('S1', 'S2', 'S3'))
    repeats = pq.read_schema(out / 'repeats.parquet')
    assert repeats.names == [*family_tables.REPEAT.names, 'S3', 'S1', 'S2']
    assert all(repeats.field(s).type.equals(repeat_tables.CALL, check_metadata=False) for s in ('S1', 'S2', 'S3'))
    # Each column holds its own member's call, whatever the order of the files' samples.
    deletion = _rows(
        out / 'sv.parquet', "SELECT S1.gt AS s1, S2.gt AS s2, S3.gt AS s3 FROM t WHERE sv_id = 'inv:DEL:1'"
    )
    assert deletion == [{'s1': '0/1', 's2': '0/0', 's3': '1/1'}]
    sizes = _rows(out / 'repeats.parquet', "SELECT S1.repcn AS s1, S3.repcn AS s3 FROM t WHERE repeat_id = 'RPTA'")
    assert sizes == [{'s1': [10, 12], 's3': [12, 45]}]


def test_the_calls_of_both_callers_say_who_carries_a_record(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path)})
    rows = {r['sv_id']: r for r in _rows(tmp_path / 'out' / 'sv.parquet')}
    for sv_id, expected in structural_vcfs.CNV_CALLS.items():
        assert tuple((rows[sv_id][s]['carries'], rows[sv_id][s]['zygosity']) for s in ('S1', 'S2', 'S3')) == expected
    # A deletion that the father carries on his one X, read from either caller's record of it.
    on_x = 'SELECT sv_id FROM t WHERE chrom = ? AND S1.zygosity = ? AND S1.carries ORDER BY 1'
    con = duckdb.connect()
    con.read_parquet(str(tmp_path / 'out' / 'sv.parquet')).create_view('t')
    assert con.execute(on_x, ['chrX', 'hom_alt']).fetchall() == [('inv:DEL:3',), ('inv:LOSS:2',)]
    # A gain is carried with no zygosity, so the two fields differ there: carries finds it and zygosity does not.
    gains = 'SELECT sv_id FROM t WHERE S1.carries AND S1.zygosity IS NULL ORDER BY 1'
    assert {g[0] for g in con.sql(gains).fetchall()} == {
        sv_id for sv_id, calls in structural_vcfs.CNV_CALLS.items() if calls[0] == (True, None)
    }
    assert con.sql(gains).fetchall()
    # A member without a genotype in a structural-variant record, or without a copy number in a segment, is not said to
    # lack the record: a filter for the records that the daughter does not carry returns none of them.
    uncalled = {r[0] for r in con.sql('SELECT sv_id FROM t WHERE S3.carries IS NULL').fetchall()}
    assert uncalled == {'inv:DEL:2', 'inv:DUP:TANDEM:1', 'inv:LOSS:3', 'inv:GAIN:4'}
    not_carried = {r[0] for r in con.sql('SELECT sv_id FROM t WHERE NOT S3.carries').fetchall()}
    assert not_carried
    assert not not_carried & uncalled
    assert not con.sql('SELECT sv_id FROM t WHERE S3.carries IS NULL AND S3.zygosity IS NOT NULL').fetchall()


def test_the_tables_of_the_larger_variants_carry_their_metadata_filters_and_encodings(
    tmp_path: pathlib.Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    monkeypatch.setattr(family_tables, 'ROW_GROUP_ROWS', 2)
    # With matches, so that the annotation's columns of sv hold values to encode.
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path, annotated=_matched)})
    con = duckdb.connect()
    blooms = 'SELECT DISTINCT path_in_schema FROM parquet_metadata(?) WHERE bloom_filter_length > 0 ORDER BY 1'
    probe = 'SELECT bloom_filter_excludes FROM parquet_bloom_probe(?, ?, ?) ORDER BY row_group_id'
    transcript_keys = ['gene_id', 'gene_symbol', 'hgnc_id', 'sv_id', 'transcript_id']
    for table, keys, rows in (
        ('sv', ['sv_id'], 15),
        ('sv_transcripts', transcript_keys, 16),
        ('repeats', ['repeat_id'], 3),
    ):
        key = 'repeat_id' if table == 'repeats' else 'sv_id'
        path = tmp_path / 'out' / f'{table}.parquet'
        metadata = pq.read_metadata(path)
        groups = [metadata.row_group(i).num_rows for i in range(metadata.num_row_groups)]
        assert (sum(groups), set(groups[:-1])) == (rows, {2})
        # The two tables that hold the annotation of the group's structural variants carry its provenance beside their
        # own version and family, and the repeats the release of STRchive that their ranges come from.
        kv = pq.read_schema(path).metadata
        provenance = {b'annotation'} if table in ('sv', 'sv_transcripts') else {b'strchive'}
        assert set(kv) == {b'schema_version', b'family', b'table'} | provenance
        if table == 'repeats':
            assert strchive.StrchiveFile.model_validate_json(kv[b'strchive']).release == invented_strchive.RELEASE
        else:
            recorded = annotation_tables.AnnotationInfo.model_validate_json(kv[b'annotation'])
            assert recorded == invented_sv_annotation.info(*_SOURCES)
        assert (kv[b'table'], kv[b'family']) == (table.encode(), b'fam-1')
        assert kv[b'schema_version'] == family_tables.SCHEMA_VERSION.encode()
        assert [b[0] for b in con.execute(blooms, [str(path)]).fetchall()] == keys
        # The key's Bloom filter rules out every row group for an id the table lacks, and not the one that holds an id.
        held = _rows(path)[0][key]
        assert all(e[0] for e in con.execute(probe, [str(path), key, 'inv:none']).fetchall())
        assert con.execute(probe, [str(path), key, held]).fetchall()[0] == (False,)
        index = {metadata.schema.column(i).path: i for i in range(metadata.num_columns)}
        chunks = [metadata.row_group(0).column(i) for i in range(metadata.num_columns)]
        assert {chunk.compression for chunk in chunks} == {'ZSTD'}
        assert chunks[index['pos']].has_column_index
        assert chunks[index['pos']].has_offset_index
        # Each column named for an encoding is written with it, in every row group that holds a value of it.
        for column, encoding in family_tables._ENCODINGS[table].items():
            written = {
                e
                for group in range(metadata.num_row_groups)
                for e in metadata.row_group(group).column(index[column]).encodings
            }
            assert not metadata.row_group(0).column(index[column]).has_dictionary_page
            assert written - {'RLE'} == {encoding}, (table, column)
        assert {'pos', 'end_pos'} <= family_tables._ENCODINGS[table].keys()


def test_a_callers_vcf_without_a_record_gives_an_empty_table(tmp_path: pathlib.Path) -> None:
    # A copy-number VCF of segments at the reference's copy number alone, and a structural-variant VCF of no record.
    # The group's annotation is that of another family's records: this family has no site in it.
    reference_only = [r for r in structural_vcfs.CNV_RECORDS if r[4] == '.']
    larger = _larger(tmp_path, sv=[], cnv=reference_only, alleles={}, repeats=False, group=_OTHER_FAMILY)
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **larger})
    assert {t.table: t.rows for t in manifest.tables if t.table in _SV_TABLES} == dict.fromkeys(_SV_TABLES, 0)
    assert pq.read_schema(tmp_path / 'out' / 'sv.parquet').names == _SV_SCHEMA.names
    assert manifest.sv_callers == ('sv', 'cnv')


_OFF_PRIMARY = tuple(('1', *record[1:]) for record in structural_vcfs.SV_RECORDS[:1])
_UNPREFIXED_REPEAT = ('1', *structural_vcfs.repeat_records('S1')[0][1:])


def _unprefixed(tmp_path: pathlib.Path) -> dict[str, Any]:
    """Larger variants on contigs named 1, 2, ...: none is on a primary chromosome."""
    larger = _larger(tmp_path, cnv=None, repeats=False, alleles={})
    lines = larger['structural'].sv_vcf.read_text().replace('##contig=<ID=chr1,', '##contig=<ID=1,').splitlines()
    kept = [line for line in lines if line.startswith('#')] + ['\t'.join(_OFF_PRIMARY[0])]
    larger['structural'].sv_vcf.write_text('\n'.join(kept) + '\n')
    return larger


def _unprefixed_repeats(tmp_path: pathlib.Path) -> dict[str, Any]:
    larger = _larger(tmp_path, sv=None, cnv=None, alleles=None)
    for path in larger['structural'].repeat_vcfs:
        lines = path.read_text().replace('##contig=<ID=chr1,', '##contig=<ID=1,').splitlines()
        sample = lines[-1].split('\t')[-1]
        kept = [line for line in lines if line.startswith('#')] + ['\t'.join((*_UNPREFIXED_REPEAT[:-1], sample))]
        path.write_text('\n'.join(kept) + '\n')
    return larger


def _shared_id(tmp_path: pathlib.Path) -> dict[str, Any]:
    """A copy-number segment under the ID of a structural variant."""
    segment = structural_vcfs.cnv_record('chr1', 20_000, 'inv:DEL:1', '<DEL>', (('0/1', '1'),) * 3)
    # The union of a group refuses such a family too, so the annotation here is that of another family's records.
    return _larger(tmp_path, cnv=[segment], repeats=False, group=_OTHER_FAMILY)


def _alleles_text(tmp_path: pathlib.Path, lines: Sequence[str]) -> dict[str, Any]:
    """The larger variants with the normalised sequences replaced by the lines given."""
    larger = _larger(tmp_path, cnv=None, repeats=False)
    header = [line for line in larger['sv_alleles'].read_text().splitlines() if line.startswith('#')]
    larger['sv_alleles'].write_text('\n'.join([*header, *lines]) + '\n')
    return larger


_INSERTION = 'chr10\t7\tinv:INS:1\tG\tGA\t.\t.\t.'
_DELETION = 'chr2\t298\tinv:DEL:2\tTGAC\tT\t.\t.\t.'
LARGER_REFUSED: dict[str, tuple[Any, str]] = {
    'a structural-variant VCF without its normalised sequences': (
        lambda tmp_path: _larger(tmp_path, alleles=None),
        'are given together',
    ),
    'normalised sequences without a structural-variant VCF': (
        lambda tmp_path: _larger(tmp_path, sv=None),
        'are given together',
    ),
    'normalised sequences that lack a record': (
        lambda tmp_path: _alleles_text(tmp_path, [_INSERTION]),
        r"lacks sequences of the family's structural variants, such as \['inv:DEL:2'\]",
    ),
    'normalised sequences of a record that is no sequence': (
        lambda tmp_path: _alleles_text(tmp_path, [_INSERTION, _DELETION, _DELETION.replace('inv:DEL:2', 'inv:DEL:1')]),
        r"holds records that are no sequence of the family's structural variants: \['inv:DEL:1'\]",
    ),
    "normalised sequences of another family's record": (
        lambda tmp_path: _alleles_text(tmp_path, [_INSERTION, _DELETION, _DELETION.replace('inv:DEL:2', 'inv:DEL:8')]),
        r"holds records that are no sequence of the family's structural variants: \['inv:DEL:8'\]",
    ),
    'normalised sequences with a record twice': (
        lambda tmp_path: _alleles_text(tmp_path, [_INSERTION, _DELETION, _DELETION]),
        'has no ID, or the ID of another record',
    ),
    'normalised sequences with a record without its ID': (
        lambda tmp_path: _alleles_text(tmp_path, [_INSERTION, _DELETION.replace('inv:DEL:2', '.')]),
        'has no ID, or the ID of another record',
    ),
    'normalised sequences with a record of two alleles': (
        lambda tmp_path: _alleles_text(tmp_path, [_INSERTION, _DELETION.replace('\tT\t', '\tT,TG\t')]),
        'one alternate allele',
    ),
    'two records of one ID': (_shared_id, r"give several records one ID, such as \['inv:DEL:1'\]"),
    'structural variants on contigs without the chr prefix': (_unprefixed, 'sv.vcf: no record on the primary'),
    'repeats on contigs without the chr prefix': (_unprefixed_repeats, 'repeats.vcf: no record on the primary'),
    "a structural-variant VCF of another family's samples": (
        lambda tmp_path: _larger(tmp_path, samples=('S1', 'S2', 'S9')),
        r"sv.vcf: its samples are \['S1', 'S2', 'S9'\]",
    ),
    'a copy-number VCF without one member': (
        lambda tmp_path: _larger(tmp_path, sv=None, alleles=None, cnv=[], samples=('S1', 'S2'), group=_OTHER_FAMILY),
        r"cnv.vcf: its samples are \['S1', 'S2'\]",
    ),
}


@pytest.mark.parametrize('case', LARGER_REFUSED)
def test_larger_variants_outside_the_contract_are_refused(tmp_path: pathlib.Path, case: str) -> None:
    larger, message = LARGER_REFUSED[case]
    with pytest.raises(ValueError, match=message):
        family_tables.assemble(**{**_inputs(tmp_path), **larger(tmp_path)})


def test_repeat_vcfs_of_some_members_are_refused_before_anything_is_written(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    larger = _larger(tmp_path)
    some = family_tables.Structural(sv_vcf=None, cnv_vcf=None, repeat_vcfs=larger['structural'].repeat_vcfs[:2])
    message = r"no repeat VCF of the samples \['S3'\]"
    with pytest.raises(ValueError, match=message):
        family_tables.check_inputs('fam-1', inputs['ped_path'], inputs['vcf_path'], 'S3', some)
    with pytest.raises(ValueError, match=message):
        family_tables.assemble(**{**inputs, 'structural': some})
    assert not inputs['output'].exists()


def _larger_options(larger: Mapping[str, Any]) -> list[str]:
    structural: family_tables.Structural = larger['structural']
    options = ['--sv-vcf', str(structural.sv_vcf), '--cnv-vcf', str(structural.cnv_vcf)]
    return [*options, *(part for vcf in structural.repeat_vcfs for part in ('--repeat-vcf', str(vcf)))]


def _annotation_options(larger: Mapping[str, Any]) -> list[str]:
    annotated: family_tables.SvAnnotation = larger['sv_annotated']
    return ['--sv-annotation', str(annotated.tables), '--sv-map', str(annotated.site_map)]


def test_the_commands_take_the_vcfs_of_the_larger_variants(tmp_path: pathlib.Path) -> None:
    inputs, larger = _inputs(tmp_path), _larger(tmp_path)
    options = _larger_options(larger)
    cli.main([*_check_command(inputs), '--proband', 'S3', *options])
    # Without one member's repeat VCF the check refuses the family, and so does the command that writes its tables.
    with pytest.raises(ValueError, match='no repeat VCF of the samples'):
        cli.main([*_check_command(inputs), '--proband', 'S3', *options[:-2]])
    annotation = _annotation_options(larger)
    with pytest.raises(ValueError, match='are given together'):
        cli.main([*_tables_command(inputs), '--proband', 'S3', *options, *annotation])
    # The annotation of the group's structural variants comes as its tables and its map, both or neither.
    command = [*_tables_command(inputs), '--proband', 'S3', *options, '--sv-alleles', str(larger['sv_alleles'])]
    with pytest.raises(SystemExit, match='--sv-annotation and --sv-map are given together'):
        cli.main([*command, *annotation[:2]])
    with pytest.raises(ValueError, match="need the annotation of the group's sites"):
        cli.main(command)
    assert not (inputs['output'] / 'manifest.json').exists()
    cli.main(
        [*_tables_command(inputs, output=tmp_path / 'written'), *command[len(_tables_command(inputs)) :], *annotation]
    )
    manifest = json.loads((tmp_path / 'written' / 'manifest.json').read_text())
    assert [t['table'] for t in manifest['tables']] == [*_ALLELE_TABLES, *_SV_TABLES, 'repeats', *_SEGMENT_TABLES]
    assert manifest['schema_version'] == family_tables.SCHEMA_VERSION


# STRchive's size ranges in a family's repeats.


def test_a_run_with_a_release_of_strchive_gives_each_repeat_the_values_of_its_locus(tmp_path: pathlib.Path) -> None:
    larger = _larger(tmp_path)
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **larger})
    table = tmp_path / 'out' / 'repeats.parquet'
    rows = {row['repeat_id']: row for row in _rows(table)}
    by_locus = {locus.id: locus.columns for locus in strchive.read(larger['ranges'].file)}
    unmatched = dict.fromkeys(invented_strchive.UNMATCHED)
    assert {repeat: row['strchive_id'] for repeat, row in rows.items()} == invented_strchive.MATCHED | unmatched
    for row in rows.values():
        if row['strchive_id'] is None:
            assert {column: row[column] for column in strchive.COLUMNS} == dict.fromkeys(strchive.COLUMNS)
        else:
            entry = by_locus[row['strchive_id']]
            assert {column: row[column] for column in entry} == entry
            # The invented loci are wider than the repeats, and the column is a 32-bit float.
            assert row[strchive.UNITS_OFFSET] > 0
    # STRchive's columns follow the catalogue's and come before the members'.
    assert pq.read_schema(table).names == [*repeat_tables.LOCUS.names, *strchive.COLUMNS, 'S1', 'S2', 'S3']
    # The manifest records the file as the run read it, the release as the run stated it, and both counts.
    file = larger['ranges'].file
    assert manifest.strchive == strchive.StrchiveFile(
        file=invented_strchive.FILE_NAME,
        bytes=file.stat().st_size,
        sha256=hashlib.sha256(file.read_bytes()).hexdigest(),
        release=invented_strchive.RELEASE,
        release_date=invented_strchive.RELEASE_DATE,
        matched_repeats=len(invented_strchive.MATCHED),
        unmatched_repeats=len(invented_strchive.UNMATCHED),
    )
    assert len(invented_strchive.MATCHED) + len(invented_strchive.UNMATCHED) == len(rows)
    assert manifest.repeats_omitted_columns == ()
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    assert written['strchive']['release_date'] == invented_strchive.RELEASE_DATE.isoformat()
    # The table carries the same record.
    recorded = pq.read_schema(table).metadata[b'strchive']
    assert strchive.StrchiveFile.model_validate_json(recorded) == manifest.strchive


def test_a_run_without_a_release_of_strchive_leaves_its_columns_out_of_repeats(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path, ranges=False)})
    table = tmp_path / 'out' / 'repeats.parquet'
    written = pq.read_schema(table)
    assert written.names == [*repeat_tables.LOCUS.names, 'S1', 'S2', 'S3']
    assert written.equals(family_tables.repeats_schema(('S1', 'S2', 'S3'), strchive.COLUMNS), check_metadata=False)
    # The manifest and the table say that the run gave no release, and the manifest lists the columns left out.
    assert manifest.strchive is None
    assert written.metadata[b'strchive'] == b'null'
    assert manifest.repeats_omitted_columns == strchive.COLUMNS == family_tables.TABLES['repeats'].sources['strchive']
    # A query that reads one of the columns fails, and does not return an empty result.
    with pytest.raises(duckdb.BinderException, match='strchive_pathogenic_min'):
        _rows(table, 'SELECT repeat_id FROM t WHERE list_max(S3.repcn) >= strchive_pathogenic_min')


def test_a_family_without_repeats_records_no_release_of_strchive_and_its_file_is_checked_all_the_same(
    tmp_path: pathlib.Path,
) -> None:
    inputs, larger = _inputs(tmp_path), _larger(tmp_path, repeats=False)
    manifest = family_tables.assemble(**{**inputs, **larger})
    assert 'repeats' not in [table.table for table in manifest.tables]
    assert (manifest.strchive, manifest.repeats_omitted_columns) == (None, ())
    # A file that STRchive would not publish stops this family too, before anything is written for it.
    inverted = [invented_strchive.locus(pathogenic_min=201)]
    refused = {**inputs, **larger, 'output': tmp_path / 'refused'}
    with pytest.raises(ValueError, match='pathogenic_min 201 is above pathogenic_max 200'):
        family_tables.assemble(**{**refused, 'ranges': invented_strchive.release(tmp_path, inverted)})
    assert not (tmp_path / 'refused').exists()


def test_the_members_with_an_allele_in_the_pathogenic_range_are_found_by_comparing_sizes(
    tmp_path: pathlib.Path,
) -> None:
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path)})
    # The table has no column that says so: a member's sizes and the locus's bounds are in the same unit.
    query = (
        'SELECT repeat_id, strchive_id, list_max(S3.repcn) AS longer FROM t '
        'WHERE list_max(S3.repcn) BETWEEN strchive_pathogenic_min AND strchive_pathogenic_max'
    )
    assert _rows(tmp_path / 'out' / 'repeats.parquet', query) == [
        {'repeat_id': 'RPTA', 'strchive_id': 'INV1_GENEA', 'longer': 45}
    ]


def test_the_command_takes_a_release_of_strchive_with_its_name_and_its_date(tmp_path: pathlib.Path) -> None:
    inputs, larger = _inputs(tmp_path), _larger(tmp_path)
    options = [*_larger_options(larger), '--sv-alleles', str(larger['sv_alleles']), *_annotation_options(larger)]
    command = [*_tables_command(inputs), '--proband', 'S3', *options]
    release = ['--strchive', str(larger['ranges'].file), '--strchive-release', invented_strchive.RELEASE]
    date = ['--strchive-release-date', invented_strchive.RELEASE_DATE.isoformat()]
    # The file, the release and its date come together: the file states neither of the two.
    for some in (release[:2], release, release[2:], date, [*release[:2], *date]):
        with pytest.raises(SystemExit, match='--strchive, --strchive-release and --strchive-release-date are given'):
            cli.main([*command, *some])
    with pytest.raises(ValueError, match="'2099-02-30', not a day of the calendar"):
        cli.main([*command, *release, date[0], '2099-02-30'])
    assert not inputs['output'].exists()
    cli.main([*command, *release, *date])
    written = json.loads((inputs['output'] / 'manifest.json').read_text())
    assert (written['strchive']['release'], written['strchive']['release_date']) == (
        invented_strchive.RELEASE,
        invented_strchive.RELEASE_DATE.isoformat(),
    )
    # Without the three, the family's repeats have no column of STRchive.
    cli.main([*_tables_command(inputs, output=tmp_path / 'without'), '--proband', 'S3', *options])
    without = json.loads((tmp_path / 'without' / 'manifest.json').read_text())
    assert (without['strchive'], without['repeats_omitted_columns']) == (None, list(strchive.COLUMNS))


# The annotation of the group's structural variants in a family's tables.

_GENE = invented_sv_annotation.transcript('ENST01.1', 'Ensembl', 'GENEA', 'ENSG01', 'intron_variant')


def _matched(sv_id: str, site: sv_sites.Site) -> dict[str, Any]:
    """An invented annotation: matches for the symbolic deletion and for each allele of the two-allele segment."""
    entry, record, overlaps = (
        invented_sv_annotation.gnomad_entry,
        invented_sv_annotation.clinvar_entry,
        invented_sv_annotation.overlaps,
    )
    single = 'criteria provided, single submitter'
    sources: dict[str, Any] = {}
    transcripts = [_GENE]
    if sv_id == 'inv:DEL:1':
        partner = invented_sv_annotation.fusion_partner('ENST08.1', 'GENEC', intron='4/17')
        transcripts = [_GENE | {'geneFusions': [partner]}]
        sources['gnomad'] = [entry('inv-gnomad-1', 1001, 5000, 'deletion', 0.25, **overlaps(1.0))]
        sources['clinvar'] = [
            record('VCV9', 1001, 4000, 'deletion', 'Pathogenic', single, '2099-01-01', **overlaps(0.75))
        ]
    if sv_id == 'inv:CNV:1':
        loss = site.alt == '<DEL>'
        kind = 'copy_number_loss' if loss else 'copy_number_gain'
        sources['gnomad'] = [
            entry(f'inv-gnomad-{kind}', 5001, 15000, kind.replace('copy_number_', ''), 0.5, **overlaps(1.0))
        ]
        sources['clinvar'] = [
            record('VCV1' if loss else 'VCV2', 5001, 15000, kind, 'Benign', single, '2099-01-01', **overlaps(1.0))
        ]
        # The loss ends inside a transcript of GENEA, and the gain covers one of GENEC whole.
        whole = {'transcript': 'ENST08.1', 'hgnc': 'GENEC', 'completeOverlap': True}
        transcripts = [_GENE | {'transcript': 'ENST09.1'} if loss else _GENE | whole]
    for source in sources.values():
        for held in source:
            held['variantType'] = {'loss': 'copy_number_loss', 'gain': 'copy_number_gain'}.get(
                held['variantType'], held['variantType']
            )
    return invented_sv_annotation.position(site, {'transcripts': transcripts}, **sources)


def test_each_record_has_the_annotation_of_its_site(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path, annotated=_matched)})
    rows = {r['sv_id']: r for r in _rows(tmp_path / 'out' / 'sv.parquet')}
    deletion = rows['inv:DEL:1']
    assert (deletion['annotated_as'], deletion['annotated_pos'], deletion['annotated_end_pos']) == (
        'structural',
        1000,
        5000,
    )
    assert (deletion['gnomad_sv_id'], deletion['gnomad_sv_af'], deletion['gnomad_sv_overlap']) == (
        'inv-gnomad-1',
        0.25,
        1.0,
    )
    assert (deletion['clinvar_accession'], deletion['clinvar_classification'], deletion['clinvar_overlap']) == (
        'VCV9',
        'Pathogenic',
        0.75,
    )
    assert [(r['accession'], r['pos'], r['end_pos']) for r in deletion['clinvar_records']] == [('VCV9', 1000, 4000)]
    # The genes of the record's transcripts by their HGNC ids, on the record and on each transcript's row.
    gene = invented_sv_annotation.HGNC['GENEA']
    assert deletion['hgnc_ids'] == [gene]
    transcripts = [r for r in _rows(tmp_path / 'out' / 'sv_transcripts.parquet') if r['sv_id'] == 'inv:DEL:1']
    assert [(r['gene_symbol'], r['hgnc_id']) for r in transcripts] == [('GENEA', gene)]
    # The deletion ends inside that transcript, which the Annotator fuses with one of another gene.
    assert deletion['breakpoint_hgnc_ids'] == [gene]
    assert [(p['transcript_id'], p['hgnc_id'], p['intron']) for p in transcripts[0]['fusion_partners']] == [
        ('ENST08.1', invented_sv_annotation.HGNC['GENEC'], '4/17')
    ]
    others = [r for r in _rows(tmp_path / 'out' / 'sv_transcripts.parquet') if r['sv_id'] != 'inv:DEL:1']
    assert others
    assert all(r['fusion_partners'] is None for r in others)
    # A record without a match has the columns, empty; the short insertion is annotated as a small variant.
    assert rows['inv:DEL:3']['gnomad_sv_id'] is None
    assert rows['inv:DEL:3']['gnomad_sv_matches'] is None
    assert rows['inv:INS:1']['annotated_as'] == 'small_variant'
    assert {r['annotated_as'] for r in rows.values()} == {'structural', 'small_variant'}
    assert manifest.sv_annotation == invented_sv_annotation.info(*_SOURCES)
    assert manifest.sv_omitted_columns == ()


def test_a_record_of_two_alleles_keeps_the_matches_of_both_and_no_summary(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path, annotated=_matched)})
    out = tmp_path / 'out'
    segment = next(r for r in _rows(out / 'sv.parquet') if r['sv_id'] == 'inv:CNV:1')
    assert segment['alt'] == '<DEL>,<DUP>'
    # The loss's matches, then the gain's, each with its type. A best match would be that of one of the two alleles.
    assert [(m['id'], m['variant_type']) for m in segment['gnomad_sv_matches']] == [
        ('inv-gnomad-copy_number_loss', 'copy_number_loss'),
        ('inv-gnomad-copy_number_gain', 'copy_number_gain'),
    ]
    assert [(r['accession'], r['variant_type']) for r in segment['clinvar_records']] == [
        ('VCV1', 'copy_number_loss'),
        ('VCV2', 'copy_number_gain'),
    ]
    summaries = [name for name in sv_annotation.COLUMNS.names if name.startswith(('gnomad_', 'onekg_', 'clinvar_'))]
    assert {name for name in summaries if segment[name] is not None} == set(sv_annotation.LISTS)
    assert (segment['annotated_as'], segment['annotated_pos'], segment['annotated_end_pos']) == (
        'structural',
        5000,
        15000,
    )
    # The genes of both alleles' transcripts, and each allele's own transcripts under its own type.
    assert segment['hgnc_ids'] == [invented_sv_annotation.HGNC[gene] for gene in ('GENEA', 'GENEC')]
    assert segment['breakpoint_hgnc_ids'] == [invented_sv_annotation.HGNC['GENEA']]
    transcripts = [
        (r['variant_type'], r['transcript_id'], r['chrom'], r['pos'], r['end_pos'])
        for r in _rows(out / 'sv_transcripts.parquet')
        if r['sv_id'] == 'inv:CNV:1'
    ]
    assert transcripts == [
        ('copy_number_gain', 'ENST08.1', 'chr10', 5000, 15000),
        ('copy_number_loss', 'ENST09.1', 'chr10', 5000, 15000),
    ]


def test_the_transcripts_of_the_records_stand_in_the_records_order(tmp_path: pathlib.Path) -> None:
    family_tables.assemble(**{**_inputs(tmp_path), **_larger(tmp_path)})
    rows = _rows(tmp_path / 'out' / 'sv_transcripts.parquet')
    seen = list(dict.fromkeys(r['sv_id'] for r in rows))
    assert seen == list(_SV_ROWS)
    keys = [(r['sv_id'], r['variant_type'], r['transcript_id']) for r in rows]
    assert len(set(keys)) == len(keys)
    places = {r['sv_id']: (r['chrom'], r['pos'], r['end_pos']) for r in _rows(tmp_path / 'out' / 'sv.parquet')}
    assert all((r['chrom'], r['pos'], r['end_pos']) == places[r['sv_id']] for r in rows)


def test_a_family_reads_its_own_records_of_a_union_that_families_share(tmp_path: pathlib.Path) -> None:
    # The other family holds the same records and one of its own; a site that both hold is annotated once.
    own = (*structural_vcfs.SV_RECORDS, ('chr2', '900', 'inv:DEL:7', 'T', '<DEL>', '.', '.', 'SVTYPE=DEL;END=990'))
    group = {'fam-1': invented_sv_annotation.CALLERS, 'fam-2': (own, structural_vcfs.CNV_RECORDS)}
    larger = _larger(tmp_path, group=group)
    union = sv_sites.read_union(tmp_path / 'larger' / 'annotation' / 'union.vcf.gz')
    assert len(union) == len(_SV_ROWS) + 2  # each allele of the family's records, and the other family's deletion
    manifest = family_tables.assemble(**{**_inputs(tmp_path), **larger})
    assert {t.table: t.rows for t in manifest.tables if t.table in _SV_TABLES} == {
        'sv': len(_SV_ROWS),
        'sv_transcripts': len(_SV_ROWS) + 1,
    }
    assert 'inv:DEL:7' not in {r['sv_id'] for r in _rows(tmp_path / 'out' / 'sv_transcripts.parquet')}


def test_the_sv_columns_of_a_dated_source_the_run_did_not_name_are_left_out(tmp_path: pathlib.Path) -> None:
    sources = ('Ensembl', 'dbSNP')
    inputs = _inputs(tmp_path, info=_info(*sources))
    manifest = family_tables.assemble(**{**inputs, **_larger(tmp_path, sources=sources)})
    names = pq.read_schema(tmp_path / 'out' / 'sv.parquet').names
    clinvar = [name for name in sv_annotation.COLUMNS.names if name.startswith('clinvar_')]
    assert clinvar
    assert names == [name for name in _SV_SCHEMA.names if name not in clinvar]
    assert manifest.sv_omitted_columns == tuple(clinvar)
    assert 'gnomad_sv_matches' in names


def test_the_tables_of_the_alleles_are_the_same_bytes_with_and_without_larger_variants(tmp_path: pathlib.Path) -> None:
    (tmp_path / 'with').mkdir()
    (tmp_path / 'without').mkdir()
    with_larger = family_tables.assemble(
        **{**_inputs(tmp_path / 'with'), **_larger(tmp_path / 'with', annotated=_matched)}
    )
    without = family_tables.assemble(**_inputs(tmp_path / 'without'))
    hashes = [{t.table: t.sha256 for t in m.tables if t.table in _ALLELE_TABLES} for m in (with_larger, without)]
    assert hashes[0] == hashes[1]
    assert len(hashes[0]) == len(_ALLELE_TABLES)


def _without_a_site(tmp_path: pathlib.Path) -> dict[str, Any]:
    """The group's annotation with the tables' row of one site of the family removed."""
    larger = _larger(tmp_path, repeats=False)
    folder = larger['sv_annotated'].tables / 'sv'
    (part,) = sorted(folder.iterdir())
    table = pq.read_table(part)
    pq.write_table(table.slice(1), part)
    return larger


def _other_sources(tmp_path: pathlib.Path) -> dict[str, Any]:
    return _larger(tmp_path, repeats=False, sources=('Ensembl', 'dbSNP'))


ANNOTATION_REFUSED: dict[str, tuple[Any, str]] = {
    "records without the annotation of the group's structural variants": (
        lambda tmp_path: _larger(tmp_path, repeats=False) | {'sv_annotated': None},
        "need the annotation of the group's sites",
    ),
    "the annotation for a family without a caller's VCF": (
        lambda tmp_path: _larger(tmp_path, repeats=False) | {'structural': _NO_STRUCTURAL, 'sv_alleles': None},
        "for a family without a caller's VCF",
    ),
    "a map of the group's sites without one of the family's records": (
        lambda tmp_path: _larger(
            tmp_path, repeats=False, group={'fam-1': (structural_vcfs.SV_RECORDS[1:], structural_vcfs.CNV_RECORDS)}
        ),
        r"records that the map of the group's sites lacks, such as \['inv:DEL:1'\]",
    ),
    "a map of the group's sites with a record that is not the family's": (
        lambda tmp_path: _larger(tmp_path, cnv=None, repeats=False, group={'fam-1': invented_sv_annotation.CALLERS}),
        r"records of the map of the group's sites that the family's callers lack, such as \['inv:CNV:1', 'inv:GAIN:1'",
    ),
    'an annotation without the site of a record': (_without_a_site, "records whose site the group's annotation lacks"),
    "an annotation of other sources than the alleles'": (
        _other_sources,
        r"annotated with catalog 209901 and the sources \['Ensembl', 'dbSNP'\]",
    ),
}


@pytest.mark.parametrize('case', ANNOTATION_REFUSED)
def test_an_annotation_that_is_not_the_familys_is_refused(tmp_path: pathlib.Path, case: str) -> None:
    larger, message = ANNOTATION_REFUSED[case]
    with pytest.raises(ValueError, match=message):
        family_tables.assemble(**{**_inputs(tmp_path), **larger(tmp_path)})


SCORE_RUNS = {
    'no archive of the scores': (),
    'the scores alone': _SCORE_SOURCES[:1],
    'the scores and the splicing scores': (_SCORE_SOURCES[0], _SCORE_SOURCES[2]),
    "all three archives of AlphaGenome's scores": _SCORE_SOURCES[:3],
    'the archive of SpliceAI 1.3 alone': (echtvar_values.SPLICEAI1,),
    'every archive': _SCORE_SOURCES,
}


@pytest.mark.parametrize('case', SCORE_RUNS)
def test_a_family_has_the_score_columns_of_the_archives_its_run_read(tmp_path: pathlib.Path, case: str) -> None:
    given = SCORE_RUNS[case]
    manifest = family_tables.assemble(**_inputs(tmp_path, scores=given))
    path = tmp_path / 'out' / 'variants.parquet'
    schema = pq.read_schema(path)
    assert schema.equals(family_tables.variants_schema(('S1', 'S2', 'S3'), manifest.omitted_columns))
    # The columns of an archive that the run did not read are left out and listed, after those of the dated sources.
    held = [column for source in given for column in source.columns]
    left_out = [column for column in _SCORE_COLUMNS if column not in held]
    assert [name for name in schema.names if name in _SCORE_COLUMNS] == held
    assert manifest.omitted_columns == tuple(left_out)
    for source in given:
        assert all(schema.field(name).type == column.arrow for name, column in source.columns.items())
    # The columns of the archives stand between gnomAD's joint values and the family's record.
    order = [name for name in schema.names if name in (*_GNOMAD_COLUMNS, *held, 'qual')]
    assert order == [*_GNOMAD_COLUMNS, *held, 'qual']
    # An allele has the scores of each archive that holds it, and no value where the archive lacks it.
    rows = {row['variant_id']: row for row in _rows(path)}
    for source in given:
        for vid in _ALLELES:
            scores = _SCORES[source.name].get(vid, dict.fromkeys(source.columns))
            assert {column: rows[vid][column] for column in source.columns} == scores
    # The manifest and the table's metadata record each archive under its source's name, and null for one not read.
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    for source in _SCORE_SOURCES:
        record = getattr(manifest, source.name)
        assert (record is not None) == (source in given)
        assert written[source.name] == json.loads(schema.metadata[source.name.encode()])
        if record is not None:
            assert record == _score_info(source)
            assert written[source.name].get('terms') == source.notice
        else:
            assert written[source.name] is None
    assert manifest.gnomad_joint == _JOINT_INFO


def test_the_columns_of_both_releases_of_spliceai_have_the_same_types() -> None:
    # A query reads a score of one release beside the same score of the other, against one threshold.
    variants, transcripts = family_tables.ALLELE, family_tables.TRANSCRIPT
    for table in (variants, transcripts):
        assert table.field('spliceai2_max').type == variants.field('spliceai1_max').type == pa.float64()
    for kind in spliceai1_archive.KINDS.values():
        for suffix in ('', '_distance'):
            first, second = variants.field(f'spliceai1_{kind}{suffix}'), transcripts.field(f'spliceai2_{kind}{suffix}')
            assert first.type == second.type
    # Every SpliceAI column says which release it is of.
    names = [name for table in family_tables.TABLES.values() for name in table.columns.names]
    assert not [
        name for name in names if name.startswith('spliceai') and not name.startswith(('spliceai1_', 'spliceai2_'))
    ]
    assert {name for name in names if name.startswith('spliceai1_')} == set(echtvar_values.SPLICEAI1.columns)


def test_a_run_without_the_archives_writes_the_other_columns_as_a_run_with_them(tmp_path: pathlib.Path) -> None:
    for run in ('with', 'without'):
        (tmp_path / run).mkdir()
    family_tables.assemble(**_inputs(tmp_path / 'with'))
    family_tables.assemble(**_inputs(tmp_path / 'without', scores=()))
    with_scores = _rows(tmp_path / 'with' / 'out' / 'variants.parquet')
    assert [{name: value for name, value in row.items() if name not in _SCORE_COLUMNS} for row in with_scores] == _rows(
        tmp_path / 'without' / 'out' / 'variants.parquet'
    )


def test_a_sample_cannot_take_the_name_of_a_score_column_whatever_the_run_reads() -> None:
    for column in (
        'avi_phred',
        'AVI_SHAP_ATAC',
        'alphagenome_splicing',
        'spliceai1_max',
        'SpliceAI1_Donor_Gain_Distance',
    ):
        with pytest.raises(ValueError, match=f'the VCF sample {column!r} would share the column name'):
            family_tables.check_column_names(['S1', column])


JOINED_RUNS = {
    'no joined file': (),
    "gnomAD's mitochondrial sites alone": (joined_values.GNOMAD_MITO,),
    'the two files on polyadenylation': (joined_values.GENCODE_POLYA, joined_values.APARENT2),
    'the regions of missense constraint without the MPC scores': (joined_values.MCR,),
    'the MPC scores without the regions': (joined_values.MPC,),
    'the branch points alone': (joined_values.BRANCH_POINTS,),
    'every file': _JOINED_SOURCES,
}


@pytest.mark.parametrize('case', JOINED_RUNS)
def test_a_family_has_the_columns_of_the_files_its_run_joined(tmp_path: pathlib.Path, case: str) -> None:
    given = JOINED_RUNS[case]
    manifest = family_tables.assemble(**_inputs(tmp_path, joined=given))
    path = tmp_path / 'out' / 'variants.parquet'
    schema = pq.read_schema(path)
    assert schema.equals(family_tables.variants_schema(('S1', 'S2', 'S3'), manifest.omitted_columns))
    # The columns of a file that the run did not join are left out and listed, after those of the archives. The
    # transcript rules read the catalogue of branch points too, and their column goes with the catalogue's own.
    held = [column for source in given for column in source.columns]
    gained = [family_tables._AG_GAIN.name] if joined_values.BRANCH_POINTS in given else []
    assert [name for name in schema.names if name in _JOINED_COLUMNS] == held
    assert [name for name in schema.names if name == family_tables._AG_GAIN.name] == gained
    assert manifest.omitted_columns == tuple(
        column for column in (*_JOINED_COLUMNS, family_tables._AG_GAIN.name) if column not in (*held, *gained)
    )
    # The columns of the files stand between those of the archives and the family's record.
    order = [name for name in schema.names if name in (_SCORE_COLUMNS[-1], *held, 'qual')]
    assert order == [_SCORE_COLUMNS[-1], *held, 'qual']
    # An allele has the values of each file that holds it. One that a file lacks has no value, and a flag that is
    # false.
    rows = {row['variant_id']: row for row in _rows(path)}
    for source in given:
        for vid in _ALLELES:
            values = _JOINED[source.name].get(vid, dict.fromkeys(source.columns, False if source.flags else None))
            assert {column: rows[vid][column] for column in source.columns} == values
    # The manifest and the table's metadata record each file with its source's name, in the columns' order.
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())
    assert manifest.joined_files == tuple(_joined_file(source) for source in given)
    assert [file['source'] for file in written['joined_files']] == [source.name for source in given]
    assert json.loads(schema.metadata[b'joined_files']) == written['joined_files']
    # transcripts has the columns that the files give by transcript, after the annotation's and before those of the
    # transcript rules, and the manifest lists those of a file that the run did not join.
    by_transcript = pq.read_schema(tmp_path / 'out' / 'transcripts.parquet')
    held = [column for source in given for column in source.transcript_columns]
    gains = transcript_rules.AG_GAINS.name
    of_rules = [column for column in transcript_rules.COLUMNS.names if gained or column != gains]
    assert by_transcript.names == [*annotation_tables.TRANSCRIPTS.names, *held, *of_rules]
    assert [by_transcript.field(column) for column in held] == [family_tables.TRANSCRIPT.field(c) for c in held]
    assert manifest.transcripts_omitted_columns == tuple(
        column
        for column in (*_JOINED_TRANSCRIPT_COLUMNS, gains)
        if column not in held and not (gained and column == gains)
    )
    assert json.loads(by_transcript.metadata[b'joined_files']) == written['joined_files']
    # A row has the values of its allele and its transcript, which the files write without its version.
    for row in _rows(tmp_path / 'out' / 'transcripts.parquet'):
        assert row['transcript_id'] == 'ENST01.1'
        for source in given:
            values = _JOINED_TRANSCRIPTS.get(source.name, {}).get(
                (row['variant_id'], 'ENST01'), dict.fromkeys(source.transcript_columns)
            )
            assert {column: row[column] for column in source.transcript_columns} == values


def _add_transcripts(union: pathlib.Path, rows: Sequence[tuple[str, str, str]]) -> None:
    """Adds rows to the union's transcripts: an allele, a transcript's id and the source of its gene model."""
    added = []
    for vid, transcript, source in rows:
        chrom, pos, _ref, _alt = vid.split('-')
        added.append(
            {
                'chrom': chrom,
                'pos': int(pos),
                'variant_id': vid,
                'transcript_id': transcript,
                'source': source,
                'consequences': ['intron_variant'],
                'worst_consequence': 'intron_variant',
                'is_mane_select': source == 'RefSeq',
                'is_canonical': False,
            }
        )
    pq.write_table(
        pa.Table.from_pylist(added, schema=annotation_tables.TRANSCRIPTS), union / 'transcripts' / 'added.parquet'
    )


def test_a_value_by_transcript_is_on_the_row_of_ensembls_transcript_whatever_its_version(
    tmp_path: pathlib.Path,
) -> None:
    inputs = _inputs(tmp_path)
    # The second allele has values for ENST01 and the first for ENST09. Beside the row of ENST01.1 that each allele
    # has, the second gets a row of RefSeq's and one of another Ensembl transcript, and the first rows of ENST09 in
    # another version and of a transcript whose id only starts with ENST09.
    _add_transcripts(
        inputs['annotation'],
        [
            (_ALLELES[1], 'NM_01.4', 'RefSeq'),
            (_ALLELES[1], 'ENST02.3', 'Ensembl'),
            (_ALLELES[0], 'ENST09.12', 'Ensembl'),
            (_ALLELES[0], 'ENST090.1', 'Ensembl'),
        ],
    )
    family_tables.assemble(**inputs)
    rows = _rows(tmp_path / 'out' / 'transcripts.parquet')
    assert len(rows) == len(_ALLELES) + 4
    held = {
        (row['variant_id'], row['transcript_id']): (row['mcr_oe'], row['mcr_regions'], row['mpc'])
        for row in rows
        if row['mcr_oe'] is not None or row['mpc'] is not None
    }
    assert held == {
        (_ALLELES[0], 'ENST09.12'): (_float32(0.6), 1, None),
        (_ALLELES[1], 'ENST01.1'): (_float32(0.25), 3, _float32(2.75)),
        (_ALLELES[3], 'ENST01.1'): (None, None, _float32(0.5)),
    }
    # The p-value keeps its 64 bits.
    assert {row['mcr_oe_p'] for row in rows} == {None, 0.04, 7e-256}
    # The rows are still in the order of the alleles and of the transcripts' ids.
    assert [(row['variant_id'], row['transcript_id']) for row in rows[:5]] == [
        (_ALLELES[0], 'ENST01.1'),
        (_ALLELES[0], 'ENST09.12'),
        (_ALLELES[0], 'ENST090.1'),
        (_ALLELES[1], 'ENST01.1'),
        (_ALLELES[1], 'ENST02.3'),
    ]


def test_a_run_without_the_joined_files_writes_the_other_columns_as_a_run_with_them(tmp_path: pathlib.Path) -> None:
    for run in ('with', 'without'):
        (tmp_path / run).mkdir()
    family_tables.assemble(**_inputs(tmp_path / 'with'))
    family_tables.assemble(**_inputs(tmp_path / 'without', joined=()))
    of_catalogue = {'variants': family_tables._AG_GAIN.name, 'transcripts': transcript_rules.AG_GAINS.name}
    for table, files in (('variants', _JOINED_COLUMNS), ('transcripts', _JOINED_TRANSCRIPT_COLUMNS)):
        joined = (*files, of_catalogue[table])
        with_files = _rows(tmp_path / 'with' / 'out' / f'{table}.parquet')
        assert [{name: value for name, value in row.items() if name not in joined} for row in with_files] == _rows(
            tmp_path / 'without' / 'out' / f'{table}.parquet'
        )


def test_a_sample_cannot_take_the_name_of_a_joined_column_whatever_the_run_joins() -> None:
    for column in ('gnomad_mito_af_hom', 'GENCODE_POLYA_SIGNAL', 'aparent2_min', 'mcr_oe_min', 'MPC_MAX'):
        with pytest.raises(ValueError, match=f'the VCF sample {column!r} would share the column name'):
            family_tables.check_column_names(['S1', column])


def _run(member: str, chrom: str, pos: int, end_pos: int, markers: int = 40) -> dict[str, Any]:
    """An invented run of homozygosity, as a row of the step's folder."""
    return {
        'member': member,
        'chrom': chrom,
        'pos': pos,
        'end_pos': end_pos,
        'length': end_pos - pos + 1,
        'markers': markers,
        'quality': 62.5,
    }


def _region(chrom: str, pos: int, end_pos: int, origin: str = 'maternal', sites: int = 12) -> dict[str, Any]:
    """An invented region of uniparental disomy of the child, as a row of the step's folder."""
    return {
        'member': 'S3',
        'chrom': chrom,
        'pos': pos,
        'end_pos': end_pos,
        'outer_pos': pos - 50,
        'outer_end_pos': end_pos + 50,
        'origin': origin,
        'informative_sites': sites,
        'snps': sites * 9,
        'opposite_sites': 0,
    }


# Runs and regions in another order than the tables': chr10 before chr2, as a sort by name has them.
_RUNS = (
    _run('S3', 'chr10', 1, 900),
    _run('S3', 'chr2', 50, 4_000),
    _run('S1', 'chr2', 50, 60, markers=3),
    _run('S2', 'chr1', 7, 80),
    _run('S3', 'chr2', 9_000, 9_400),
)
_REGIONS = (
    _region('chr10', 1, 1_500, origin='paternal'),
    _region('chr2', 80, 3_900),
    _region('chr1', 2, 900),
)


def test_a_familys_runs_and_regions_are_tables_in_the_order_of_the_others(tmp_path: pathlib.Path) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path, runs=_RUNS, regions=_REGIONS))
    out = tmp_path / 'out'
    assert {t.table: t.rows for t in manifest.tables if t.table in _SEGMENT_TABLES} == {'roh': 5, 'upd': 3}
    roh, upd = pq.read_table(out / 'roh.parquet'), pq.read_table(out / 'upd.parquet')
    assert roh.schema.equals(roh_upd.ROH, check_metadata=False)
    assert upd.schema.equals(roh_upd.UPD, check_metadata=False)
    assert [(r['chrom'], r['pos'], r['member']) for r in roh.to_pylist()] == [
        ('chr1', 7, 'S2'),
        ('chr2', 50, 'S1'),
        ('chr2', 50, 'S3'),
        ('chr2', 9_000, 'S3'),
        ('chr10', 1, 'S3'),
    ]
    assert [(r['chrom'], r['origin']) for r in upd.to_pylist()] == [
        ('chr1', 'maternal'),
        ('chr2', 'maternal'),
        ('chr10', 'paternal'),
    ]
    assert roh.to_pylist()[2] == _RUNS[1]
    assert upd.to_pylist()[1] == _REGIONS[1]
    # Each table and the manifest carry the record of what found the rows.
    on_disk = json.loads((out / 'manifest.json').read_text())['roh_upd']
    assert roh_upd.RohUpdInfo.model_validate(on_disk) == manifest.roh_upd
    assert manifest.roh_upd.roh_members == _SAMPLES
    assert manifest.roh_upd.upd_children == (roh_upd.Trio(child='S3', mother='S2', father='S1'),)
    for table in (roh, upd):
        assert json.loads(table.schema.metadata[b'roh_upd']) == on_disk
        assert table.schema.metadata[b'schema_version'] == family_tables.SCHEMA_VERSION.encode()
    assert (roh.schema.metadata[b'table'], upd.schema.metadata[b'table']) == (b'roh', b'upd')


def test_a_family_without_a_child_of_two_sequenced_parents_has_no_table_of_regions(tmp_path: pathlib.Path) -> None:
    mother_alone = 'fam-1\tS1\t0\t0\t1\t1\nfam-1\tS2\t0\t0\t2\t1\nfam-1\tS3\t0\tS2\t2\t2\n'
    manifest = family_tables.assemble(**_inputs(tmp_path, ped=mother_alone, runs=_RUNS))
    assert [t.table for t in manifest.tables] == [*_ALLELE_TABLES, 'roh']
    assert not (tmp_path / 'out' / 'upd.parquet').exists()
    assert manifest.roh_upd.upd_children == ()
    assert len(_rows(tmp_path / 'out' / 'roh.parquet')) == len(_RUNS)


def test_a_child_that_upd_could_not_assess_has_a_table_without_rows_and_an_entry_in_the_manifest(
    tmp_path: pathlib.Path,
) -> None:
    manifest = family_tables.assemble(**_inputs(tmp_path, runs=_RUNS, assessed=False))
    # The table is there as for an assessed child without a region, and only the manifest tells the two apart.
    assert [t.table for t in manifest.tables] == [*_ALLELE_TABLES, *_SEGMENT_TABLES]
    assert _rows(tmp_path / 'out' / 'upd.parquet') == []
    written = json.loads((tmp_path / 'out' / 'manifest.json').read_text())['roh_upd']
    assert written['upd_children'] == []
    assert written['upd_not_assessed'] == [
        {'child': 'S3', 'mother': 'S2', 'father': 'S1', 'reason': 'no informative site'}
    ]
    (tmp_path / 'again').mkdir()
    assessed = family_tables.assemble(**_inputs(tmp_path / 'again', runs=_RUNS))
    assert (assessed.roh_upd.upd_not_assessed, len(assessed.roh_upd.upd_children)) == ((), 1)


def test_runs_and_regions_of_another_family_are_refused(tmp_path: pathlib.Path) -> None:
    inputs = _inputs(tmp_path)
    others = invented_roh_upd.written(tmp_path / 'others', ('S1', 'S2'), [])
    with pytest.raises(ValueError, match=r"runs of homozygosity are of \['S1', 'S2'\], and the samples of 'fam-1'"):
        family_tables.assemble(**{**inputs, 'segments': others})
    # A folder whose record says that upd assessed nobody, for a family with a child of two sequenced parents.
    unassessed = invented_roh_upd.written(tmp_path / 'unassessed', _SAMPLES, [])
    with pytest.raises(
        ValueError, match=r"upd assessed \[\] and did not assess \[\], and the children of 'fam-1' .* are \['S3'\]"
    ):
        family_tables.assemble(**{**inputs, 'output': tmp_path / 'second', 'segments': unassessed})


def test_the_variants_inside_a_region_or_a_long_run_are_found_by_a_join_with_its_rows(tmp_path: pathlib.Path) -> None:
    # The invented child has alleles at chr1:5, chr2:100 and chr10:7 on the autosomes.
    family_tables.assemble(**_inputs(tmp_path, runs=_RUNS, regions=_REGIONS))
    con = duckdb.connect()
    for table in ('variants', 'roh', 'upd'):
        con.read_parquet(str(tmp_path / 'out' / f'{table}.parquet')).create_view(table)
    in_regions = con.sql(
        """
        SELECT v.variant_id, u.origin, u.pos AS region_pos, u.end_pos AS region_end_pos
        FROM upd u JOIN variants v ON v.chrom = u.chrom AND v.pos BETWEEN u.pos AND u.end_pos
        WHERE u.member = 'S3' AND v.S3.carries
        ORDER BY v.variant_id
        """
    ).fetchall()
    assert in_regions == [
        ('chr1-5-C-T', 'maternal', 2, 900),
        ('chr10-7-G-GA', 'paternal', 1, 1_500),
        ('chr2-100-A-G', 'maternal', 80, 3_900),
    ]
    in_runs = con.sql(
        """
        SELECT v.variant_id, r.length
        FROM roh r JOIN variants v ON v.chrom = r.chrom AND v.pos BETWEEN r.pos AND r.end_pos
        WHERE r.member = 'S3' AND r.length >= $min_length AND v.S3.carries
        ORDER BY v.variant_id
        """,
        params={'min_length': 1_000},
    ).fetchall()
    assert in_runs == [('chr2-100-A-G', 3_951)]


def test_a_region_with_a_run_of_the_same_child_over_it_reads_as_an_isodisomy_or_a_deletion(
    tmp_path: pathlib.Path,
) -> None:
    family_tables.assemble(**_inputs(tmp_path, runs=_RUNS, regions=_REGIONS))
    con = duckdb.connect()
    for table in ('roh', 'upd'):
        con.read_parquet(str(tmp_path / 'out' / f'{table}.parquet')).create_view(table)
    covered = con.sql(
        """
        SELECT u.chrom, u.pos, u.end_pos, u.origin,
               coalesce(sum(least(u.end_pos, r.end_pos) - greatest(u.pos, r.pos) + 1)
                            FILTER (WHERE r.pos IS NOT NULL), 0)
                   / (u.end_pos - u.pos + 1) AS homozygous_fraction
        FROM upd u
        LEFT JOIN roh r
          ON r.member = u.member AND r.chrom = u.chrom AND r.pos <= u.end_pos AND r.end_pos >= u.pos
        GROUP BY u.member, u.chrom, u.pos, u.end_pos, u.origin
        ORDER BY u.chrom
        """
    ).fetchall()
    # The run on chr2 covers its whole region, and that on chr10 the first 900 of 1,500 positions. The region on chr1
    # has a run of the mother over it and none of the child, so nothing of it is homozygous: a heterodisomy. The
    # filter keeps such a region at 0: DuckDB's least and greatest skip a null, and would give it 1.
    assert covered == [
        ('chr1', 2, 900, 'maternal', 0.0),
        ('chr10', 1, 1_500, 'paternal', 0.6),
        ('chr2', 80, 3_900, 'maternal', 1.0),
    ]
