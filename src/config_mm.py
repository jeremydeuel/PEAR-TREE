CONFIG = {

    # settings for step 1: discovery phase:
    'discovery': {
        'min_mapq': 60, #minimal mapq of an alignment to be considered in discovery phase
        'min_clip_len': 12, #minimal length of clipped bases to be considered
        'min_evidence_reads_per_breakpoint': 2, #minimal number of independent evidence reads for each breakpoint
        'max_bp_window': 40, #max number of allowed bases deleted or duplicated between two breakpoints
        'max_homopolymer_len': 6, #maximal length of homopolymer in mapped part immediately adjacent to the breakpoint
        'min_adapterlen_for_clip': 4, #minimal adapter length to be clipped from an already clipped part.
        'min_good_bases': 10, #minimal number of bases of a clipped read to have a good quality*
        'min_consensus_score_for_good_base': 2, #minimal score for a good base (delta best hit vs. second best hit)
        'min_breakpoints_aggregated_during_first_step': 2, #minimal number of breakpoints aggregated during first step in order to even start filtering
        'max_read_count': 120, #maximum numbers of reads in the span of a breakpoint allowed (exclude high-coverage artefact-rich regions)
        'exclude_same_contig_supplementary': 1000, #minimum distance between a supplementary read to not be excluded (not interested in micro indels)
    },

    #define adapter sequences
    'adapters': ['AGATCGGAAGAGCACACGTCTGAACTCCAGTCA',  # fwd NebNext Adapter
                'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT',  # rev NebNext Adapter
                'AGATCGGAAAGCACACGTCTGAACTCCAGTCA',  # common sequencing error of fwd adapter
                'AGATCGGAAAGCGTCGTGTAGGGAAAGAGTGT',  # common sequencing error of rev adapter
                ],
    'genotyping': {
        'max_bases': 12, #max bases used for genotyping
        'min_score_for_call': 6, #minimal score to call
        'reads_for_high_coverage': 120, #number of reads required to call high coverage
    },
    'combine_genotypes': {
        'min_wild-types': 20, #minimal number of wild-type colonies
        'min_insertions': 1, #minimal number of colonies with insertion
        'max_artefact': 200, #maximal number of colonies with artefacts
        'max_na': 40, #maximal number of colonies with NA genotype (high coverage or no coverage)
    },
    'combine_insertions': {
        'genome_2bit': '/lustre/scratch126/casm/teams/team273/users/jd43/pt_ms_colon/mm39.2bit',#'/lustre/scratch126/casm/teams/team273/users/jd43/pt_hu_trees/hs1/hs1.2bit', #path to genome, has to be 2bit file
        'exclude_files_with_many_insertions': 1_000_000, #exclude files with more than this number of insertions. No single-leaf insertions of these files can be identified.
        'samtools_executable': '/software/spack_environments/default/00/opt/spack/linux-ubuntu22.04-x86_64_v3/gcc-13.1.0/samtools-1.19-ufgcnbyuj24ufumlyimozp6habconpvy/bin/samtools', #path to bowtie2 executable
        'bowtie2_executable': '/nfs/users/nfs_j/jd43/software/bowtie2-2.5.4-linux-x86_64/bowtie2', #path to bowtie2 executable
        'bowtie2_index': '/lustre/scratch126/casm/teams/team273/users/jd43/pt_ms_colon/mm39', #path to bowtie2 index used to align the entire string of aligned read and clipped read, use a t2t genome if available.
        'bowtie2_index2': '/lustre/scratch126/casm/teams/team273/users/jd43/pt_ms_colon/mm39', #path to bowtie2 index used to align only the clipped part of the read, use the latest annotated genome here.
        'bowtie2_index2_lo': '/lustre/scratch126/casm/teams/team273/users/jd43/mm39ToMm10.over.chain' # path to chainfile linking bowtie2_index to the index used for alignment in the bam file.
    },
    'annotate': { #necessary for annotate_v2.py
        'rmsk': '/lustre/scratch126/casm/teams/team273/users/jd43/pt_ms_colon/mm39.fa.out.gz', #Path to repeatmasker annotation of the bowtie2_index2>
        'tmp': lambda extension: lambda sample: f'/lustre/scratch126/casm/teams/team273/users/jd43/tmp/{sample}.{extension}', #function go generate t>
        'hmm': '/lustre/scratch126/casm/teams/team273/users/jd43/Dfam-curated_only-mm.hmm', #path to the extracted species-specific hmm file. Run hmm>
        'dfamscan': '/lustre/scratch126/casm/teams/team273/users/jd43/dfamscan.pl', #path to the dfam dfamscan.pl script
        'hmmer': '/nfs/users/nfs_j/jd43/.local/bin', #path to folder containing the HMMER executables
        'genotyping_file': lambda sample: f'/lustre/scratch126/casm/teams/team273/users/jd43/pt_ms_colon/genotyping/{sample}.genotypes.csv.gz', #func>
        'insertions_file': lambda sample: f'/lustre/scratch126/casm/teams/team273/users/jd43/pt_ms_colon/insertions/{sample}.combined.txt.gz', # func>
    },
    'version': '1.1'
}


