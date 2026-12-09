# PEAR-TREE - paired ends of aberrant retrotransposons in phylogenetic trees
#
# Copyright (C) 2025 Jeremy Deuel <jeremy.deuel@usz.ch>
#
#    This program is free software: you can redistribute it and/or modify
#    it under the terms of the GNU General Public License as published by
#    the Free Software Foundation, either version 3 of the License, or
#    (at your option) any later version.
#
#    This program is distributed in the hope that it will be useful,
#    but WITHOUT ANY WARRANTY; without even the implied warranty of
#    MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
#    GNU General Public License for more details.
#
#    You should have received a copy of the GNU General Public License
#    along with this program.  If not, see <https://www.gnu.org/licenses/>.


import gzip
import pysam
from genotyping_evidence_read import EvidenceRead, HIGH_COVERAGE, NO_COVERAGE
from typing import Iterator, List
from genotype_qscore import REF_MATCH, ALT_MATCH, ARTEFACT
from math import log10
from config import CONFIG

GT_ARTEFACT = 'artefact'
GT_WILDTYPE = 'wild-type'
GT_HETEROZYGOUS = 'heterozygous'
GT_HOMOZYGOUS = 'homozygous'
GT_INSERTION = 'insertion?'
GT_POSSIBLE_WILDTYPE = 'wild-type?'
GT_UNKNOWN = 'NA'

class Insertion:
    def __init__(self, name: str):
        self.name = name
        self.chr, pos = name.split(":", maxsplit=2)
        self.left_pos, self.right_pos = pos.split("-", maxsplit=2)
        self.right_pos, self.left_pos = int(self.right_pos), int(self.left_pos)
        self.left_clipped = None
        self.right_clipped = None
        self.left_ref = None
        self.right_ref = None
        self.evidence_reads: List[EvidenceRead] = []
    def __str__(self):
        return self.name

    @staticmethod
    def import_file(path: str) -> Iterator['Insertion']:
        insertion = None
        with gzip.open(path, 'rt') as f:
            for line in f:
                line = line.strip()
                if not len(line): continue
                if line[0] == ">":
                    if insertion: yield insertion
                    insertion = Insertion(line[1:])
                    status = None
                    continue
                if line[0] == "@":
                    status = line[1:]
                    continue
                if status == 'RIGHT_INSERTION':
                    insertion.right_clipped = line
                elif status == 'LEFT_INSERTION':
                    insertion.left_clipped = line
                elif status == 'RIGHT_REFERENCE':
                    insertion.right_ref = line
                elif status == 'LEFT_REFERENCE':
                    insertion.left_ref = line
        if insertion: yield insertion
    def genotype(self, bam: pysam.AlignmentFile):
        start = min(self.left_pos, self.right_pos)-1
        end = max(self.left_pos, self.right_pos)+1
        # remove qname duplicates
        done_qnames = set()
        for read in bam.fetch(self.chr, start, end):
            if read.mapq < 10: continue
            if read.is_secondary: continue
            if read.is_unmapped: continue
            if read.is_qcfail: continue
            if read.reference_name != self.chr: continue
            evi_read = EvidenceRead(read)
            if self.left_pos: evi_read.qleft(self.left_pos, self.left_ref, self.left_clipped)
            if self.right_pos: evi_read.qright(self.right_pos, self.right_ref, self.right_clipped)

            self.evidence_reads.append(evi_read)
        return

    def summarise_evidence(self):
        if not len(self.evidence_reads):
            print(f"omitting {self.name}: no reads found")
            return GT_UNKNOWN, 0, 0
        barcodes = {}
        for r in self.evidence_reads:
            barcodes[r.read.query_name] = r.barcode #this is set to the barcode of the last read. it does actually not matter if this read is read1 or 2
        left_alt = set()
        left_ref = set()
        right_alt = set()
        right_ref = set()
        left_art = set()
        right_art = set()
        for er in self.evidence_reads:
            if er.left_genotype is REF_MATCH:
                left_ref.add(barcodes[er.read.query_name])
            elif er.left_genotype is ALT_MATCH:
                left_alt.add(barcodes[er.read.query_name])
            elif er.left_genotype is ARTEFACT:
                left_art.add(barcodes[er.read.query_name])
            if er.right_genotype is REF_MATCH:
                right_ref.add(barcodes[er.read.query_name])
            elif er.right_genotype is ALT_MATCH:
                right_alt.add(barcodes[er.read.query_name])
            elif er.left_genotype is ARTEFACT:
                right_art.add(barcodes[er.read.query_name])

        double_ref = left_ref & right_ref
        double_alt = left_alt & right_alt

        MAX_ARTEFACT_FRACTION = 0.2
        # filter artefacts
        good_reads = len(left_alt) + len(right_alt) + len(left_ref) + len(right_ref)
        if len(left_art) > max(MAX_ARTEFACT_FRACTION*(len(left_alt) + len(left_ref)),1):
            return GT_ARTEFACT, len(left_art)+len(right_art), good_reads
        if len(right_art) > max(MAX_ARTEFACT_FRACTION*(len(right_alt) + len(right_ref)),1):
            return GT_ARTEFACT, len(left_art)+len(right_art), good_reads
        if len(left_art)+len(right_art) > max(1,good_reads * MAX_ARTEFACT_FRACTION):
            return GT_ARTEFACT, len(left_art)+len(right_art), good_reads
        if len(double_alt):
            return GT_ARTEFACT, len(left_art)+len(right_art)+len(double_alt), good_reads-2*len(double_alt)

        # specify insertions
        if len(left_alt) and len(right_alt) and len(left_alt)+len(right_alt)>2:
            if len(double_ref): return GT_HETEROZYGOUS, len(left_alt)+len(right_alt), len(left_ref)+len(right_ref)
            else:
                if len(left_alt)+len(right_alt) < 0.5 * len(left_ref)+len(right_ref):
                    return GT_HETEROZYGOUS, len(left_alt)+len(right_alt), len(left_ref)+len(right_ref)
                else:
                    return GT_HOMOZYGOUS, len(left_alt)+len(right_alt), len(left_ref)+len(right_ref)
        if len(left_alt)>0 or len(right_alt)>0:
            return GT_INSERTION, len(left_alt)+len(right_alt), len(left_ref) + len(right_ref)
        if len(left_ref)>1 and len(right_ref)>1 and not len(left_alt) and not len(right_alt):
            return GT_WILDTYPE, 0, len(left_ref) + len(right_ref)
        elif len(left_ref) and len(right_ref) and not len(left_alt) and not len(right_alt):
            return GT_POSSIBLE_WILDTYPE,  0, len(left_ref) + len(right_ref),
        return GT_UNKNOWN, len(left_alt) + len(right_alt), len(left_ref)+ len(right_ref)