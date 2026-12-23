#!/usr/bin/env nextflow

/*
Loading of SAMPLES data & preprocessing according to the sequencing type
=====================================================================
*/

include { src_version; chr_listed } from './fork_helpers.nf'

SRC_READ_10X = src_version(['read_10X.R'])
SRC_COMBINED_CELL_UMI_TAG = src_version(['combined_cell_umi_tag.py'])
SRC_MAPPING_FILTERING = src_version(['mapping_filtering.R'])
SRC_IP_FILTERING = src_version(['ip_filtering.R'])

workflow samples_loading {
    /* Loading of samples */
    take:
        samples_paths
        selected_isoforms

    main:
        /* - In case of 10X file type, extract required files... */
        if ( "${params.sequencing}" == "chromium" ) {
            read_10x(samples_paths.map{ it=tuple(it[0], it[3]) }).set{ samples_selects}
        } else  {
            dropseq_bam_index(samples_paths.map{ it = tuple( it[0], file(it[3]) ) })
            samples_paths.map{ it = tuple( it[0], file(it[3]), file(it[4]) ) }.join(dropseq_bam_index.out, by:[0]).map{ it = tuple( it[0], it[1], it[3], it[2] ) }.set{ samples_selects }
        }

        if (params.barcodes != null) {
            /* parse barcodes file */
            ( Channel.fromPath(params.barcodes) | splitCsv(header:false) ).set{ barcodes_paths }
            (samples_selects.join(barcodes_paths, by:[0])).set{ samples_selects }

            if(params.sequencing == "chromium"){
                samples_selects.map{ it = tuple(it[0], it[1], it[2], it[5], it[4]) }.set{ samples_selects }
            }
            
            if(params.sequencing == "dropseq") {
                samples_selects.map{ it = tuple(it[0], it[1], it[2], it[4], it[3]) }.set{ samples_selects }
            }

            selected_isoforms.flatMap { it = it[0] }.combine(samples_selects).set{ samples_selects }
        } else {
            if( "${params.sequencing}" == "dropseq") {
                selected_isoforms.flatMap { it = it[0] }.combine(samples_selects.map{ it = tuple(it[0], it[1], it[2], null, it[3]) }).set{ samples_selects }
            } else {
                selected_isoforms.flatMap { it = it[0] }.combine(samples_selects.map{ it = tuple(it[0], it[1], it[2], it[3], it[4]) }).set{ samples_selects }
            }
        }
        /* processing of input BAM file... */
        bam_splitting( samples_selects )
        
        emit:
            selected_bams = bam_splitting.out
            sample_files = samples_selects
}


process read_10x {
    tag "${sample_id}, ${repo}"
    cache true
    label "big_rec"

    input:
        tuple val(sample_id), path(repo)
    output:
        tuple val(sample_id), path("${sample_id}.bam"), path("${sample_id}.bam.bai"), path("${sample_id}.barcodes"), path("${sample_id}.counts.txt")
    script:
    """
        #src: ${SRC_READ_10X}
        #fork: bam_splitting reads the BAM through CellRanger's own index; a missing one is an error, it is not rebuilt
        for f in possorted_genome_bam.bam possorted_genome_bam.bam.bai; do
            if [ ! -s ${repo}/outs/\$f ]; then
                echo "ERROR: ${repo}/outs/\$f of sample ${sample_id} is missing or empty; provide the complete CellRanger output" >&2
                exit 1
            fi
        done
        Rscript ${baseDir}/src/read_10X.R ${repo}
        ln -s ${repo}/outs/possorted_genome_bam.bam ${sample_id}.bam
        ln -s ${repo}/outs/possorted_genome_bam.bam.bai ${sample_id}.bam.bai
        gunzip -c ${repo}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz > ${sample_id}.barcodes
    """
}


/* fork: a Drop-seq samplesheet names no BAM index, so it is built here, once per sample (upstream: in every bam_splitting task) */
process dropseq_bam_index {
    tag "${sample_id}"
    cache true
    label 'small_rec'

    input:
        tuple val(sample_id), path(bam, stageAs: 'input_bam/*')
    output:
        tuple val(sample_id), path("${sample_id}.bam.bai")
    script:
    """
    samtools index -@ ${task.cpus} -o ${sample_id}.bam.bai ${bam}
    """
}


process bam_splitting {
    tag "${sample_id}, ${chr}"
    publishDir "${params.outputDir}/Runfiles/reads_processing/bam_splitting/${sample_id}"
    cache true
    label 'small_rec'

    input:
        tuple val(chr), val(sample_id), path(bam, stageAs: 'input_bam/*'), path(bai, stageAs: 'input_bam/*'), val(bc_path), val(dge_matrix)
    output:
        tuple val(sample_id), val("${chr}"), path("${chr}.bam"), optional: true
    script:
    def allow_empty = chr_listed(params.allow_empty_chr, chr)
    //fork: upstream discarded an empty chromosome silently; it now stops the run unless the chromosome is explicitly allowed
    def check_empty = """
        n_reads=\$(samtools view -c ${chr}.bam)
        echo "bam_splitting ${sample_id} ${chr}: \$n_reads reads"
        if [ "\$n_reads" -eq 0 ]; then
            if [ "${allow_empty}" = "true" ]; then
                echo "WARNING: no reads left for ${sample_id} ${chr}; allowed by --allow_empty_chr, the chromosome is left out of this sample" >&2
                rm -f ${chr}.bam
            else
                echo "ERROR: no reads left for ${sample_id} ${chr} in ${bam} (barcodes: ${bc_path}). Check that the barcodes match the BAM tags, or list ${chr} in --allow_empty_chr if it may be empty" >&2
                exit 1
            fi
        fi
        """
    if( params.sequencing == "dropseq" )
        if ( params.barcodes != null )
            """
            set -o pipefail
            #Dropseq
            #Filter reads , Remove duplicates and split by chromosome
            samtools view --subsample ${params.subsample} -b -D XC:${bc_path} --keep-tag "XC,XM" -X ${bam} ${bai} ${chr} | samtools sort > tmp.bam
            #Remove all PCR duplicates ...
            samtools markdup tmp.bam ${chr}.bam -r --barcode-tag XC --barcode-tag XM
            rm tmp.bam
            ${check_empty}
            """
        else
            """
            set -o pipefail
            #Filter reads , Remove duplicates and split by chromosome
            samtools view --subsample ${params.subsample} -b --keep-tag "XC,XM" -X ${bam} ${bai} ${chr} | samtools sort > tmp.bam
            #Remove all PCR duplicates ...
            samtools markdup tmp.bam ${chr}.bam -r --barcode-tag XC --barcode-tag XM
            rm tmp.bam
            ${check_empty}
            """
    else {
        if (!(params.dedup_mode in ["upstream", "compound_cb_ub"]))
            error "Invalid or missing dedup_mode: ${params.dedup_mode}; use upstream or compound_cb_ub"
        def dedup = params.dedup_mode == "upstream" ? """
        samtools markdup -@ ${task.cpus} tmp.bam ${chr}.bam -r --barcode-tag CB --barcode-tag UB
        rm tmp.bam
        """ : """
        #src: ${SRC_COMBINED_CELL_UMI_TAG}
        samtools view -h -@ ${task.cpus} tmp.bam | python ${baseDir}/src/combined_cell_umi_tag.py --stats tagger.tsv | samtools view -b -@ ${task.cpus} -o tagged.bam
        #fork: the tagger's counts must match the records in the BAM files before and after it
        read -r n_tagged n_skipped < tagger.tsv
        n_in=\$(samtools view -c -@ ${task.cpus} tmp.bam)
        n_out=\$(samtools view -c -@ ${task.cpus} tagged.bam)
        if [ "\$((n_tagged + n_skipped))" -ne "\$n_in" ] || [ "\$n_tagged" -ne "\$n_out" ]; then
            echo "ERROR: tagger counts do not match for ${sample_id} ${chr}: \$n_in records in, \$n_tagged tagged + \$n_skipped without CB/UB, \$n_out written" >&2
            exit 1
        fi
        samtools markdup -@ ${task.cpus} tagged.bam dedup.bam -r --barcode-tag XU
        samtools view -b -@ ${task.cpus} -x XU dedup.bam > ${chr}.bam
        rm tmp.bam tagged.bam dedup.bam tagger.tsv
        """
        """
        set -o pipefail
        #Chromium_seq
        #Filter reads , Remove duplicates and split by chromosome (fork: with the index CellRanger wrote; upstream re-indexed the whole BAM in every task)
        samtools view --subsample ${params.subsample} -b -D CB:${bc_path} --keep-tag "CB,UB" -X ${bam} ${bai} ${chr} | samtools sort -@ ${task.cpus} > tmp.bam
        #Remove all PCR duplicates ...
        ${dedup}
        ${check_empty}
        """
    }
}

process bedfile_conversion{
    tag "${sample_id}, ${chr}"
    publishDir "${params.outputDir}/Runfiles/reads_processing/bedfile_conversion/${sample_id}"
    cache true
    label "small_rec"

    input:
        tuple val(sample_id), val(chr), path(bam)
    output:
        tuple val(sample_id), val(chr), path("${chr}.bed")
    script:
    """
    set -o pipefail
    #Convertion of bam files to bed files
    bam2bed --all-reads --split --do-not-sort < ${bam} | gawk -v OFS="\\t" '{print \$1,\$2,\$3,\$6,\$4,\$14"::"\$15}' > ${chr}.bed
    #fork: bam2bed exits 0 when it fails to read its input, leaving a truncated BED; it keeps the read order, so the BED must end with the last read of the BAM
    last_bam=\$(samtools view ${bam} | tail -n 1 | cut -f 1)
    last_bed=\$(tail -n 1 ${chr}.bed | cut -f 5)
    if [ -z "\$last_bam" ] || { [ "\$last_bed" != "\$last_bam" ] && [ "\${last_bed%/*}" != "\$last_bam" ]; }; then
        echo "ERROR: ${chr}.bed of ${sample_id} is incomplete: it ends with read '\$last_bed', ${bam} with '\$last_bam'" >&2
        exit 1
    fi
    """
}


process reads_mapping_and_filtering {
    tag "${sample_id}, ${chr}"
    publishDir "${params.outputDir}/Runfiles/reads_processing/mapping_filtering/${sample_id}"
    cache true
    label "small_rec"

    input:
        tuple val(sample_id), val(chr), path(bed), path(exons), path(exons_unique), path(collapsed)
    output:
        tuple val(sample_id), val(chr), path("${chr}.reads"), path("${sample_id}_${chr}_read_distrib.txt")
    script:
    def allow_flag = chr_listed(params.allow_empty_chr, chr) ? "--allow_empty" : ""
    """
    #fork: CB/UMI-less fragment removal, filter (c) (UMI kept in its majority locus) and the spliced/unspliced concordance filter are fixed; counts go to stderr
    #src: ${SRC_MAPPING_FILTERING}
    Rscript ${baseDir}/src/mapping_filtering.R ${bed} ${exons} ${chr}.reads --label ${sample_id}:${chr} ${allow_flag}
    mv read_distance_distribution_on_transcriptomic_scope.txt ${sample_id}_${chr}_read_distrib.txt
    """
}


process ip_splitting {
    tag "${chr}"
    publishDir "${params.outputDir}/Runfiles/internalp_filtering/ipdb_splitted"
    cache true
    label "big_rec"

    input:
        tuple val(chr), path(ipref)
    output:
        tuple val(chr), path("${chr}_sp.ipdb")
    script:
    //fork: chromosomes listed in --ip_allow_empty_chr (comma-separated) may have no IP sites
    def allow_empty = chr_listed(params.ip_allow_empty_chr, chr)
    """
    #fork: refuse a compressed reference instead of producing empty shards
    magic=\$(head -c 2 ${ipref} | od -An -tx1 | tr -d ' \\n')
    if [ "\$magic" = "1f8b" ]; then
        echo "ERROR: IP reference ${ipref} is gzip-compressed; extract the plain-text track and pass it to --ipdb" >&2
        exit 1
    fi

    #select chromosome
    gawk '{ if(\$1=="${chr}") print }' ${ipref} > ${chr}_sp.ipdb

    #fork: an empty shard stops the run unless the chromosome is explicitly allowed
    n=\$(wc -l < ${chr}_sp.ipdb)
    echo "ip_splitting ${chr}: \$n IP sites"
    if [ "\$n" -eq 0 ]; then
        if [ "${allow_empty}" = "true" ]; then
            echo "WARNING: no IP sites for ${chr} in ${ipref}; allowed by --ip_allow_empty_chr, IP filtering is skipped for ${chr}" >&2
        else
            echo "ERROR: no IP sites for ${chr} in ${ipref}. Check --ipdb (plain-text track whose chromosome names match the BAM/GTF), or add ${chr} to --ip_allow_empty_chr if it truly has none" >&2
            exit 1
        fi
    fi
    """
}


process ip_filtering {
    tag "${sample_id}, ${chr}"
    publishDir "${params.outputDir}/Runfiles/internalp_filtering/internalp_filtered/${sample_id}"
    cache true
    label "big_rec"

    input:
        tuple val(sample_id), val(chr), path(reads), path(ipdb)
        val(ip_thr)
    output:
        tuple val(sample_id), val(chr), path("${chr}_mapped.ipdb"), path("${chr}_unique.reads"), path("${chr}.readid"), path("${chr}_ipf.reads"), path("${chr}_ipf.stats.tsv")
    script:
    def allow_flag = chr_listed(params.ip_allow_empty_chr, chr) ? "--allow_empty_ipdb" : ""
    def allow_reads_flag = chr_listed(params.allow_empty_chr, chr) ? "--allow_empty_reads" : ""
    """
    #filtering (fork: empty ipdb fails unless allowed; kept/removed counts go to ${chr}_ipf.stats.tsv)
    #src: ${SRC_IP_FILTERING}
    Rscript ${baseDir}/src/ip_filtering.R ${reads} ${ipdb} ${ip_thr} ${chr}.readid ${chr}_unique.reads ${chr}_mapped.ipdb ${chr}_ipf.reads --stats_out ${chr}_ipf.stats.tsv --label ${sample_id}:${chr} ${allow_flag} ${allow_reads_flag}
    """
}
