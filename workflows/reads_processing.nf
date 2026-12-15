#!/usr/bin/env nextflow

/*
Loading of SAMPLES data & preprocessing according to the sequencing type
=====================================================================
*/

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
            samples_paths.map{ it = tuple( it[0], file(it[3]), null, file(it[4]) ) }.set{ samples_selects }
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
        Rscript ${baseDir}/src/read_10X.R ${repo}
        ln -s ${repo}/outs/possorted_genome_bam.bam ${sample_id}.bam
        ln -s ${repo}/outs/possorted_genome_bam.bam.bai ${sample_id}.bam.bai
        gunzip -c ${repo}/outs/filtered_feature_bc_matrix/barcodes.tsv.gz > ${sample_id}.barcodes
    """
}


process bam_splitting {
    tag "${sample_id}, ${chr}"
    publishDir "${params.outputDir}/Runfiles/reads_processing/bam_splitting/${sample_id}"
    cache true
    label 'small_rec'

    input: 
        tuple val(chr), val(sample_id), val(bam), val(bai), val(bc_path), val(dge_matrix)
    output:
        tuple val(sample_id), val("${chr}"), path("${chr}.bam"), optional: true
    script:
    if( params.sequencing == "dropseq" )
        if ( params.barcodes != null )
            """
            #Dropseq
            #index input bam file
            samtools index ${bam} -@ 4 -o ./${bam.baseName}.bai
            #Filter reads , Remove duplicates and split by chromosome
            samtools view --subsample ${params.subsample} -b ${bam} -X ${bam.baseName}.bai ${chr} -D XC:${bc_path} --keep-tag "XC,XM" | samtools sort > tmp.bam
            #Remove all PCR duplicates ...
            samtools markdup tmp.bam ${chr}.bam -r --barcode-tag XC --barcode-tag XM
            rm tmp.bam
            rm ./${bam.baseName}.bai
             #check if empty bam file... if yes discard from the analysis
            samtools view ${chr}.bam | head -1 > check
            if [ -s check ]; then 
                echo "ok" 
            else
                echo "empty Dropseq BAM files..."
                rm -f ${chr}.bam
            fi
            """
        else
            """
            #index input bam file
            samtools index ${bam} -@ 4 -o ./${bam.baseName}.bai
            #Filter reads , Remove duplicates and split by chromosome
            samtools view --subsample ${params.subsample} -b ${bam} -X ${bam.baseName}.bai ${chr} --keep-tag "XC,XM" | samtools sort > tmp.bam
            #Remove all PCR duplicates ...
            samtools markdup tmp.bam ${chr}.bam -r --barcode-tag XC --barcode-tag XM
            rm tmp.bam
            rm ./${bam.baseName}.bai
             #check if empty bam file... if yes discard from the analysis
            samtools view ${chr}.bam | head -1 > check
            if [ -s check ]; then 
                echo "ok" 
            else 
                echo "empty Dropseq BAM files..."
                rm -f ${chr}.bam
            fi
            """
    else {
        if (!(params.dedup_mode in ["upstream", "compound_cb_ub"]))
            error "Invalid or missing dedup_mode: ${params.dedup_mode}; use upstream or compound_cb_ub"
        def dedup = params.dedup_mode == "upstream" ? """
        samtools markdup -@ ${task.cpus} tmp.bam ${chr}.bam -r --barcode-tag CB --barcode-tag UB
        rm tmp.bam
        """ : """
        samtools view -h -@ ${task.cpus} tmp.bam | python ${baseDir}/src/combined_cell_umi_tag.py | samtools view -b -@ ${task.cpus} -o tagged.bam
        samtools markdup -@ ${task.cpus} tagged.bam dedup.bam -r --barcode-tag XU
        samtools view -b -@ ${task.cpus} -x XU dedup.bam > ${chr}.bam
        rm tmp.bam tagged.bam dedup.bam
        """
        """
        #Chromium_seq
        #index input bam file
        samtools index ${bam} -@ ${task.cpus} -o ./${bam.baseName}.bai
        #Filter reads , Remove duplicates and split by chromosome
        samtools view --subsample ${params.subsample} -b ${bam} -X ${bam.baseName}.bai ${chr} -D CB:${bc_path} --keep-tag "CB,UB" | samtools sort -@ ${task.cpus} > tmp.bam
        #Remove all PCR duplicates ...
        ${dedup}
        #check if empty bam file... if yes discard from the analysis
        samtools view ${chr}.bam | head -1 > check
        if [ -s check ]; then
            echo "ok"
        else
            echo "empty chromium BAM files..."
            rm -f ${chr}.bam
        fi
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
    #Convertion of bam files to bed files
    bam2bed --all-reads --split --do-not-sort < ${bam} | gawk -v OFS="\\t" '{print \$1,\$2,\$3,\$6,\$4,\$14"::"\$15}' > ${chr}.bed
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
    """
    #fork: CB/UMI-less fragment removal, filter (c) (UMI kept in its majority locus) and the spliced/unspliced concordance filter are fixed; counts go to stderr
    Rscript ${baseDir}/src/mapping_filtering.R ${bed} ${exons} ${chr}.reads --label ${sample_id}:${chr}
    mv read_distance_distribution_on_transcriptomic_scope.txt ${sample_id}_${chr}_read_distrib.txt
    """
}


/* fork: chromosomes listed in --ip_allow_empty_chr (comma-separated) may have no IP sites */
def ip_empty_allowed(chr) {
    def allowed = params.ip_allow_empty_chr instanceof String ? params.ip_allow_empty_chr : ''
    return allowed.split(',').collect { it.trim() }.contains(chr.toString())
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
    def allow_empty = ip_empty_allowed(chr)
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
    def allow_flag = ip_empty_allowed(chr) ? "--allow_empty_ipdb" : ""
    """
    #filtering (fork: empty ipdb fails unless allowed; kept/removed counts go to ${chr}_ipf.stats.tsv)
    Rscript ${baseDir}/src/ip_filtering.R ${reads} ${ipdb} ${ip_thr} ${chr}.readid ${chr}_unique.reads ${chr}_mapped.ipdb ${chr}_ipf.reads --stats_out ${chr}_ipf.stats.tsv --label ${sample_id}:${chr} ${allow_flag}
    """
}
