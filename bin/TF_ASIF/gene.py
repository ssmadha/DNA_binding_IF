import gzip
import random
import re
import sys

from Bio import SeqFeature
from Bio.SeqFeature import SimpleLocation

from . import matching
from .domain import Domain
from .superisoform import Superisoform
from .transcript import Transcript

class Gene:
    """
    Gene object
    """
    seq = None
    transcripts = []
    superisoform_seq = None
    _gtf_index = None
    _gtf_cds_blocks = None
    _gtf_exon_coords = None
    _gtf_coding_blocks = None
    _gtf_gene_info = None

    def __init__(self, ensg_id: str, ppi_binding_site_file, cds_fasta_file, uniprot_mapping_file,
                 gtf_file, interpro_domains_file=None, biotype_filter=None, refmode="superisoform",
                 domain_filter=None, merge_overlapping_domains=True, identical_only=False,
                 matchmode="segment", pfam_domains_file=None, interpro_entry_types_file=None):
        """
        Constructor

        Looks up gene and transcript information, gathers the gene's
        domains, and scores how much of each domain every transcript
        covers, into self.coverage_rows (see matching.COVERAGE_COLUMNS).

        Parameters
        ----------
        ensg_id : str
            Ensembl Gene ID.
        ppi_binding_site_file : str
            Path to a tab-separated file of PPI binding sites (same
            protein_id/domain_id/positions/source schema as
            interpro_domains_file, keyed by UniProt ID instead of
            Ensembl Protein ID), passed through to each Transcript.
        cds_fasta_file : str
            Path to a (optionally gzipped) Ensembl "cds.all.fa" FASTA
            file, passed through to each Transcript for local protein
            sequence lookup.
        uniprot_mapping_file : str
            Path to a (optionally gzipped) Ensembl protein-to-UniProt
            xref TSV file (e.g. "*.uniprot.tsv.gz"), passed through to
            each Transcript for UniProt ID resolution.
        gtf_file : str
            Path to a (optionally gzipped) Ensembl GTF annotation
            file, used to list this gene's isoforms.
        interpro_domains_file : str, optional
            Path to a (optionally gzipped) local InterPro protein
            domain TSV file, passed through to each Transcript for
            SuperFamily/InterPro domain lookup.
        biotype_filter : list, optional
            Ensembl transcript biotypes to keep. Defaults to
            ['protein_coding'].
        pfam_domains_file : str, optional
            Path to a (optionally gzipped) Pfam hit TSV file in the
            shared domain schema. Its hits of 3did families are the
            evidence for classifying InterPro domains as PPI (see
            Domain.determine_protein_interaction). Without it (and
            interpro_entry_types_file), no InterPro domain is PPI.
        interpro_entry_types_file : str, optional
            Path to an InterPro entry.list file, giving each InterPro
            entry's type (only some types can be PPI).
        refmode : str, optional
            Alignment mode only: reference used to align transcripts. "superisoform"
            generates a combined-exon reference sequence; any other
            value aligns to the first transcript instead.
        domain_filter : list, optional
            Domain types to include for each transcript. Defaults to
            ["ppi_domain", "dbi"].
        merge_overlapping_domains : bool, optional
            Passed through to check_domain_redundancy. If True
            (default), collapse mutually overlapping domains (across
            all transcripts) down to the largest domain in each
            overlapping group. If False, no overlap collapsing is
            done.
        identical_only : bool, optional
            Alignment mode only: passed through to
            Transcript.align_to_reference. If True, only reference
            residues aligned to an identical residue count as covered.
            Defaults to False.
        matchmode : str, optional
            "segment" (default): build a segment superisoform from every
            transcript passing biotype_filter and score each transcript
            by exact codon matching (see matching.segment_coverage_rows).
            "alignment": the original method - align UniProt-mapped
            transcripts to a protein superisoform (generate_superisoform,
            Transcript.align_to_reference).
        """
        if matchmode not in ("segment", "alignment"):
            raise ValueError("matchmode must be 'segment' or 'alignment', not " + repr(matchmode))
        self.coverage_rows = []
        if biotype_filter is None:
            biotype_filter = ['protein_coding']
        if domain_filter is None:
            domain_filter = ["ppi_domain", "dbi"]
        self.ensg_id = ensg_id
        gene_info = self._get_gtf_gene_info(gtf_file).get(ensg_id)
        if gene_info is None:
            print(ensg_id + " not found in " + gtf_file, file=sys.stderr)
            return
        self.symbol = gene_info["symbol"]
        self.start_pos = gene_info["start"]
        self.end_pos = gene_info["end"]
        self.strand = gene_info["strand"]
        if matchmode == "segment":
            self.superisoform = self.build_segment_superisoform(gtf_file, biotype_filter=biotype_filter)
            self.coverage_rows = matching.segment_coverage_rows(
                self, self.superisoform, domain_filter, merge_overlapping=merge_overlapping_domains,
                ppi_binding_site_file=ppi_binding_site_file, interpro_domains_file=interpro_domains_file,
                uniprot_mapping_file=uniprot_mapping_file, gtf_file=gtf_file,
                pfam_domains_file=pfam_domains_file, interpro_entry_types_file=interpro_entry_types_file)
            return
        # print("downloading transcripts")
        self.transcripts = self.download_transcripts(self.ensg_id, biotype_filter=biotype_filter,
                                                     domain_types=domain_filter, ppi_binding_site_file=ppi_binding_site_file,
                                                     cds_fasta_file=cds_fasta_file,
                                                     uniprot_mapping_file=uniprot_mapping_file, gtf_file=gtf_file,
                                                     interpro_domains_file=interpro_domains_file,
                                                     pfam_domains_file=pfam_domains_file,
                                                     interpro_entry_types_file=interpro_entry_types_file)
        # print("checking redundancy")
        self.check_domain_redundancy(merge_overlapping=merge_overlapping_domains)
        # print("generating superisoform")
        if refmode == "superisoform":
            self.superisoform_seq, self.superdomains = self.generate_superisoform(gtf_file=gtf_file)
        # print(self.superisoform_seq)
        # print(self.superdomains)
        # print("aligning to superisoform")
        superdomains = {domain.domain_id: domain for domain in getattr(self, "superdomains", [])}
        for transcript in self.transcripts:
            coverages = transcript.align_to_reference(refmode=refmode, identical_only=identical_only)
            for domain_id, coverage in coverages.items():
                domain = superdomains.get(domain_id)
                n_residues = len(domain.pos) if domain is not None else None
                self.coverage_rows.append({
                    "gene_id": self.ensg_id,
                    "transcript_id": transcript.enst_id,
                    "domain_id": domain_id,
                    "domain_type": "",
                    "source_transcript_id": "",
                    "positions": "%d-%d" % (domain.start + 1, domain.end) if domain is not None else "",
                    "n_residues": n_residues,
                    "n_covered": round(coverage * n_residues) if n_residues is not None else None,
                    "coverage": coverage,
                })

    def download_transcripts(self, ensg_id=None, biotype_filter=None, domain_types=None, ppi_binding_site_file=None,
                             cds_fasta_file=None, uniprot_mapping_file=None, gtf_file=None,
                             interpro_domains_file=None, pfam_domains_file=None,
                             interpro_entry_types_file=None):
        """
        Look up this gene's isoforms in a local Ensembl GTF annotation
        file and build a Transcript object for each isoform that
        passes biotype_filter and has a UniProt ID, filling in its
        RNA/protein sequence and exon locations from
        that same GTF file's CDS block structure and a local Ensembl
        CDS FASTA file. Isoforms whose protein sequence or CDS block
        structure cannot be determined (e.g. a partial CDS) are
        skipped.

        Parameters
        ----------
        ensg_id : str, optional
            Ensembl Gene ID. Defaults to self.ensg_id.
        biotype_filter : list, optional
            Ensembl transcript biotypes to keep. Defaults to
            ['protein_coding'].
        domain_types : list, optional
            Domain types to pass through to each Transcript. Defaults
            to ['ppi'].
        ppi_binding_site_file : str, optional
            Path to a tab-separated PPI binding site file, passed
            through to each Transcript.
        cds_fasta_file : str, optional
            Path to a (optionally gzipped) Ensembl "cds.all.fa" FASTA
            file, passed through to each Transcript for local protein
            sequence lookup.
        uniprot_mapping_file : str, optional
            Path to a (optionally gzipped) Ensembl protein-to-UniProt
            xref TSV file (e.g. "*.uniprot.tsv.gz"), passed through to
            each Transcript for UniProt ID resolution.
        gtf_file : str, optional
            Path to a (optionally gzipped) Ensembl GTF annotation
            file, used to list this gene's isoforms.
        interpro_domains_file : str, optional
            Path to a (optionally gzipped) local InterPro protein
            domain TSV file, passed through to each Transcript for
            SuperFamily/InterPro domain lookup.
        pfam_domains_file, interpro_entry_types_file : str, optional
            PPI evidence files, as for __init__, passed through to each
            Transcript.

        Returns
        -------
        list[Transcript]
            Transcripts for this gene, or an empty list if the gene
            has no isoforms in gtf_file.
        """
        if biotype_filter is None:
            biotype_filter = ['protein_coding']
        if domain_types is None:
            domain_types = ['ppi']
        if ensg_id is None:
            ensg_id = self.ensg_id
        isoforms = self._get_gtf_index(gtf_file).get(ensg_id)
        if not isoforms:
            print(ensg_id + " not found", file=sys.stderr)
            return []

        gtf_cds_blocks = self._get_gtf_cds_blocks(gtf_file)
        cds_sequences = Transcript._get_cds_sequences(cds_fasta_file)

        transcripts = []
        for isoform in isoforms:
            if isoform['biotype'] not in biotype_filter:
                continue
            transcript = Transcript(self, isoform['id'], isoform['protein_id'], domain_types=domain_types,
                                    ppi_binding_site_file=ppi_binding_site_file,
                                    cds_fasta_file=cds_fasta_file, uniprot_mapping_file=uniprot_mapping_file,
                                    interpro_domains_file=interpro_domains_file,
                                    pfam_domains_file=pfam_domains_file,
                                    interpro_entry_types_file=interpro_entry_types_file)
            if transcript.uniprot_id is not None:
                exon_lengths = gtf_cds_blocks.get(transcript.enst_id)
                prot_seq = transcript.download_sequence()
                if exon_lengths is None or prot_seq is None:
                    continue

                exons_rna = []
                exons_prot = []
                exon_rna_start = 0
                for exon_len in exon_lengths:
                    exon_rna_end = exon_len + exon_rna_start
                    exons_rna += [SimpleLocation(exon_rna_start, exon_rna_end)]
                    exon_prot_start = (exon_rna_start - exon_rna_start % 3) // 3
                    exons_prot += [SimpleLocation(exon_prot_start, exon_rna_end // 3)]
                    exon_rna_start = exon_rna_end

                transcript.rna_seq = cds_sequences.get(transcript.enst_id)
                transcript.exons_rna = exons_rna
                transcript.exons_prot = exons_prot
                transcript.prot_seq = prot_seq
                transcripts.append(transcript)
        return transcripts

    @classmethod
    def _get_gtf_index(cls, gtf_file):
        """
        Load and cache, from an Ensembl GTF annotation file, each
        gene's transcripts, keyed by Ensembl Gene ID, along with each
        coding transcript's CDS block structure (see
        _get_gtf_cds_blocks and _get_gtf_exon_coords). The file is
        only parsed once per process; subsequent calls reuse the
        cache.

        Parameters
        ----------
        gtf_file: str
            Path to a (optionally gzipped) Ensembl GTF annotation
            file.

        Returns
        -------
        dict[str, list[dict]]
            For each Ensembl Gene ID, a list of {"id": <Ensembl
            Transcript ID>, "biotype": <transcript biotype>,
            "protein_id": <Ensembl Protein ID, or None if the
            transcript has no CDS>, "tags": <frozenset of the
            transcript's GTF tags, e.g. "MANE_Select",
            "cds_start_NF">} dicts.
        """
        if cls._gtf_index is None:
            attribute_re = re.compile(r'(\w+) "([^"]*)"')
            tag_re = re.compile(r'tag "([^"]*)"')
            transcript_tags = {}
            transcript_info = {}
            transcript_protein_ids = {}
            cds_blocks = {}
            gene_info = {}
            opener = gzip.open if gtf_file.endswith(".gz") else open
            with opener(gtf_file, "rt") as handle:
                for line in handle:
                    if line.startswith("#"):
                        continue
                    fields = line.rstrip("\n").split("\t")
                    feature = fields[2]
                    if feature == "transcript":
                        attributes = dict(attribute_re.findall(fields[8]))
                        transcript_info[attributes["transcript_id"]] = \
                            (attributes["gene_id"], attributes["transcript_biotype"])
                        transcript_tags[attributes["transcript_id"]] = frozenset(tag_re.findall(fields[8]))
                    elif feature == "CDS" or feature == "stop_codon":
                        attributes = dict(attribute_re.findall(fields[8]))
                        transcript_id = attributes["transcript_id"]
                        if feature == "CDS":
                            transcript_protein_ids.setdefault(transcript_id, attributes.get("protein_id"))
                        cds_blocks.setdefault(transcript_id, []).append(
                            (int(fields[3]), int(fields[4]), fields[6], fields[7], feature))
                    elif feature == "gene":
                        attributes = dict(attribute_re.findall(fields[8]))
                        gene_info[attributes["gene_id"]] = {
                            "symbol": attributes.get("gene_name"),
                            "start": int(fields[3]),
                            "end": int(fields[4]),
                            "strand": 1 if fields[6] == "+" else -1,
                        }
            gtf_index = {}
            for transcript_id, (gene_id, biotype) in transcript_info.items():
                gtf_index.setdefault(gene_id, []).append({
                    "id": transcript_id,
                    "biotype": biotype,
                    "protein_id": transcript_protein_ids.get(transcript_id),
                    "tags": transcript_tags.get(transcript_id, frozenset()),
                })
            gtf_cds_blocks = {}
            gtf_exon_coords = {}
            gtf_coding_blocks = {}
            for transcript_id, blocks in cds_blocks.items():
                blocks = sorted(blocks, key=lambda block: block[0])
                if blocks[0][2] == "-":
                    blocks = blocks[::-1]
                lengths = [end - start + 1 for start, end, strand, frame, feature in blocks]
                coords = [(start, end, frame) for start, end, strand, frame, feature in blocks]
                coding = [(start, end, frame) for start, end, strand, frame, feature in blocks
                          if feature == "CDS"]
                if coding:
                    gtf_coding_blocks[transcript_id] = coding
                # A transcript with an incomplete (5' truncated) CDS starts
                # mid-codon; Ensembl's CDS FASTA left-pads it with Ns to a
                # full codon, per the GTF frame of the first CDS block. This
                # padding has no genomic position of its own, so its coord
                # entry is None.
                first_frame = blocks[0][3]
                if first_frame.isdigit() and int(first_frame) != 0:
                    lengths.insert(0, 3 - int(first_frame))
                    coords.insert(0, None)
                gtf_cds_blocks[transcript_id] = lengths
                gtf_exon_coords[transcript_id] = coords
            cls._gtf_index = gtf_index
            cls._gtf_cds_blocks = gtf_cds_blocks
            cls._gtf_exon_coords = gtf_exon_coords
            cls._gtf_coding_blocks = gtf_coding_blocks
            cls._gtf_gene_info = gene_info
        return cls._gtf_index

    @classmethod
    def _get_gtf_cds_blocks(cls, gtf_file):
        """
        Load and cache, from an Ensembl GTF annotation file, each
        coding transcript's CDS block lengths (including its stop
        codon), ordered in transcript (5' to 3') order. Concatenating
        a transcript's CDS blocks in this order and translating them
        reproduces the sequence in a matching Ensembl "cds.all.fa"
        FASTA file. The file is only parsed once per process (shared
        with _get_gtf_index); subsequent calls reuse the cache.

        Parameters
        ----------
        gtf_file: str
            Path to a (optionally gzipped) Ensembl GTF annotation
            file.

        Returns
        -------
        dict[str, list[int]]
            CDS block nucleotide lengths, in transcript order, keyed
            by Ensembl Transcript ID.
        """
        cls._get_gtf_index(gtf_file)
        return cls._gtf_cds_blocks

    @classmethod
    def _get_gtf_exon_coords(cls, gtf_file):
        """
        Load and cache, from an Ensembl GTF annotation file, each
        coding transcript's CDS block genomic coordinates and reading
        frame, index-aligned with _get_gtf_cds_blocks (and so also
        with the exons_rna/exons_prot built from it). The synthetic
        5' N-padding block inserted for an incomplete CDS (see
        _get_gtf_cds_blocks) has no genomic position and is
        represented as None. The file is only parsed once per process
        (shared with _get_gtf_index); subsequent calls reuse the
        cache.

        Parameters
        ----------
        gtf_file: str
            Path to a (optionally gzipped) Ensembl GTF annotation
            file.

        Returns
        -------
        dict[str, list[tuple | None]]
            For each Ensembl Transcript ID, a list of (genomic start,
            genomic end, reading frame) tuples (or None for the
            synthetic N-padding block), in transcript order.
        """
        cls._get_gtf_index(gtf_file)
        return cls._gtf_exon_coords

    @classmethod
    def _get_gtf_coding_blocks(cls, gtf_file):
        """
        Load and cache, from an Ensembl GTF annotation file, each
        coding transcript's CDS blocks alone (no stop codon, no
        synthetic padding block), in transcript order. The file is only
        parsed once per process (shared with _get_gtf_index);
        subsequent calls reuse the cache.

        Parameters
        ----------
        gtf_file: str
            Path to a (optionally gzipped) Ensembl GTF annotation
            file.

        Returns
        -------
        dict[str, list[tuple]]
            For each Ensembl Transcript ID, a list of (genomic start,
            genomic end, GTF frame) tuples, in transcript order.
        """
        cls._get_gtf_index(gtf_file)
        return cls._gtf_coding_blocks

    def build_segment_superisoform(self, gtf_file, cds_fasta_file=None, biotype_filter=None):
        """
        Build a segment-based superisoform from every transcript of
        this gene that passes biotype_filter, whether or not it has a
        UniProt ID. Every CDS block is cut at every CDS boundary found
        across those transcripts, so transcripts share segments
        exactly or not at all (see Superisoform).

        Parameters
        ----------
        gtf_file : str
            Path to a (optionally gzipped) Ensembl GTF annotation file.
        cds_fasta_file : str, optional
            Path to a (optionally gzipped) Ensembl "cds.all.fa" FASTA
            file, used to fill in segment nucleotide sequences.
        biotype_filter : list, optional
            Ensembl transcript biotypes to include. Defaults to
            ['protein_coding'].

        Returns
        -------
        Superisoform
        """
        if biotype_filter is None:
            biotype_filter = ['protein_coding']
        coding_blocks = self._get_gtf_coding_blocks(gtf_file)
        transcript_blocks = {isoform['id']: coding_blocks[isoform['id']]
                             for isoform in self._get_gtf_index(gtf_file).get(self.ensg_id, [])
                             if isoform['biotype'] in biotype_filter and isoform['id'] in coding_blocks}
        cds_sequences = Transcript._get_cds_sequences(cds_fasta_file) if cds_fasta_file else None
        return Superisoform(self.ensg_id, self.strand, transcript_blocks, cds_sequences)

    @classmethod
    def _get_gtf_gene_info(cls, gtf_file):
        """
        Load and cache, from an Ensembl GTF annotation file, each
        gene's symbol and genomic start/end/strand from its "gene"
        feature line. The file is only parsed once per process
        (shared with _get_gtf_index); subsequent calls reuse the
        cache.

        Parameters
        ----------
        gtf_file: str
            Path to a (optionally gzipped) Ensembl GTF annotation
            file.

        Returns
        -------
        dict[str, dict]
            For each Ensembl Gene ID, a {"symbol": <gene name, or
            None>, "start": <int>, "end": <int>, "strand": <1 or
            -1>} dict.
        """
        cls._get_gtf_index(gtf_file)
        return cls._gtf_gene_info

    def check_domain_redundancy(self, transcripts=None, merge_overlapping=True):
        """
        Collapse redundant domains across transcripts by classification
        (DNA-binding, PPI), then assign the surviving domains back to
        each transcript as transcript.filtered_domains.

        Parameters
        ----------
        transcripts : list[Transcript], optional
            Transcripts to check for domain redundancy. Defaults to
            self.transcripts.
        merge_overlapping : bool, optional
            If True (default), within each classification, collapse
            mutually overlapping domains (across all transcripts) down
            to the largest domain in each overlapping group. If False,
            every classified domain from every transcript is kept
            as-is, with no overlap collapsing.
        """
        if transcripts is None:
            transcripts = self.transcripts

        def overlap(a, b):
            return (a.start <= b.start <= a.end) or (a.start <= b.end <= a.end) or \
                (a.start >= b.start and a.end <= b.end)

        keeping_domains = []
        for classification in ["DNA-binding", "PPI"]:
            # A domain of both types kept in the DNA-binding pass already
            # represents its residues here; don't keep a second domain on them.
            kept = [domain for domain in keeping_domains if classification in domain.types]
            domain_queue = []
            for transcript in transcripts:
                if transcript.uniprot_id is None:
                    continue
                for domain in transcript.domains:
                    if classification in domain.types:
                        domain.prot_id = transcript.ensp_id
                        if merge_overlapping and any(overlap(domain, other) for other in kept):
                            continue
                        domain_queue.append(domain)
            # print("domain_queue:")
            # print(domain_queue)
            while len(domain_queue) > 0:
                currDomain = domain_queue.pop()
                if merge_overlapping:
                    removeList = []
                    for i, domain in enumerate(domain_queue):
                        if overlap(currDomain, domain):
                            if currDomain.end - currDomain.start < domain.end - domain.start:
                                currDomain = domain
                            removeList.append(i)
                    for i in removeList[-1::-1]:
                        del domain_queue[i]
                if currDomain not in keeping_domains:
                    keeping_domains.append(currDomain)
        # print("keeping_domains:")
        # print(keeping_domains)
        for transcript in self.transcripts:
            transcript.filtered_domains = \
                [domain for domain in keeping_domains if domain.prot_id == transcript.ensp_id]

    def generate_superisoform(self, gtf_file=None):
        """
        Build a superisoform protein sequence by combining each unique
        exon across all of this gene's transcripts, deduplicated by
        genomic position and reading frame (so two transcripts sharing
        the same physical, in-frame exon contribute it only once) and
        arranged in genomic order, and remap each transcript's
        filtered domains onto the resulting superisoform coordinates.

        Parameters
        ----------
        gtf_file : str, optional
            Path to a (optionally gzipped) Ensembl GTF annotation
            file, used to look up each transcript's exon genomic
            coordinates and reading frame for deduplication and
            ordering.

        Returns
        -------
        tuple
            (superisoform, superdomains) where superisoform is the
            combined-exon protein sequence (str) and superdomains is
            the list[Domain] of domains mapped onto it.
        """
        exon_coords = self._get_gtf_exon_coords(gtf_file)

        unique_exons = {}
        for transcript in self.transcripts:
            if transcript.uniprot_id is None or transcript.prot_seq is None:
                continue
            coords = exon_coords.get(transcript.enst_id)
            if coords is None:
                continue
            for exon, coord in zip(transcript.exons_prot, coords):
                # The synthetic N-padding block for an incomplete CDS (see
                # _get_gtf_cds_blocks) has no genomic position, so it can't
                # be deduplicated against other transcripts; skip it.
                if coord is None:
                    continue
                if coord not in unique_exons:
                    unique_exons[coord] = {"seq": str(exon.extract(transcript.prot_seq)), "domains": {}}

                for domain in transcript.filtered_domains:
                    domain_start = None
                    domain_end = None
                    # domain in the exon
                    if domain.start > exon.start and domain.end < exon.end:
                        domain_start = domain.start
                        domain_end = domain.end
                    # domain starts in the exon, but ends after
                    elif exon.start < domain.start < exon.end < domain.end:
                        domain_start = domain.start
                        domain_end = exon.end
                    # domain starts before exon, but ends in
                    elif domain.start < exon.start < domain.end < exon.end:
                        domain_start = exon.start
                        domain_end = domain.end
                    # domain contains exon
                    elif domain.start < exon.start and domain.end > exon.end:
                        domain_start = exon.start
                        domain_end = exon.end
                    if domain_start is not None:
                        domain_key = (domain_start, domain_end,
                                     max(domain.start - exon.start, 0),
                                     max(exon.end - domain.end, 0))
                        unique_exons[coord]["domains"][domain_key] = domain

        ordered_coords = sorted(unique_exons.keys(), key=lambda coord: coord[0])
        if self.strand == -1:
            ordered_coords = ordered_coords[::-1]

        superisoform = ""
        superdomains = []
        for coord in ordered_coords:
            exon = unique_exons[coord]
            for domain_start, domain_end, offset_before, offset_after in exon["domains"]:
                remapped_start = offset_before + len(superisoform)
                remapped_end = domain_end - domain_start + remapped_start
                superdomains.append(Domain("SD" + str(random.randint(0, 9999)),
                                           SeqFeature.FeatureLocation(remapped_start, remapped_end + 1), "Yue"))
            superisoform += exon["seq"]
        return superisoform, superdomains
