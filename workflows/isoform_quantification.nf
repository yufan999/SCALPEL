



include { src_version } from './fork_helpers.nf'

SRC_COMPUTE_PROB = src_version(['compute_prob.R'])
SRC_FRAGMENT_PROBABILITIES = src_version(['fragment_probabilities.R'])
SRC_MERGE_AND_WRITECELLS = src_version(['merge_and_writecells.R'])
SRC_EM_ALGORITHM = src_version(['em_algorithm.R'])
SRC_MERGE_DGE_PRED = src_version(['merge_DGE_PRED.R', 'APAtoseurat.R'])

process probability_distribution {
	tag "${sample_id}"
	publishDir "${params.outputDir}/Runfiles/isoform_quantification/fragment_probabilities/${sample_id}", overwrite:'true'
	cache true
    label "big_rec"

	input:
        tuple val(sample_id), file(reads)
        val(gene_frac)
        val(binsz)

	output:
	tuple val(sample_id), path("${sample_id}_probabilities.txt"), file("${sample_id}_probabilities.pdf")

	script:
        """
        #src: ${SRC_COMPUTE_PROB}
        cat *_unique.reads > all_unique_reads.txt
        Rscript ${baseDir}/src/compute_prob.R all_unique_reads.txt ${gene_frac} ${binsz} ${sample_id}_probabilities.txt ${sample_id}_probabilities.pdf
        """
}



process fragment_probabilities{
	tag "${sample_id},${chr}"
	publishDir "${params.outputDir}/Runfiles/isoform_quantification/fragment_probabilities/${sample_id}", overwrite: true, mode: 'copy'
	cache true
    label "big_rec"

	input:
        tuple val(sample_id), val(chr), path(reads), path(probabilities)

	output:
        tuple val(sample_id), path("${chr}_frag.reads")

	script:
        """
        #src: ${SRC_FRAGMENT_PROBABILITIES}
        Rscript ${baseDir}/src/fragment_probabilities.R ${reads} ${probabilities} ${chr}_frag.reads
        """
}



process cells_splitting{
	tag "${sample_id}"
    label "small_rec"
	cache true
	
	input:
	    tuple val(sample_id), file(reads)

	output:
	    tuple val(sample_id), path("*.cell")
	
	script:
	    """
	    #src: ${SRC_MERGE_AND_WRITECELLS}
	    Rscript ${baseDir}/src/merge_and_writecells.R "."
	    """
}


process em_algorithm{
	tag "${sample_id}, ${cell.baseName}"
	cache true
        label "small_rec"

	input:
        tuple val(sample_id), path(cell)

	output:
	tuple val(sample_id), path("${cell.baseName}.pred")
	
	script:
	"""
	#src: ${SRC_EM_ALGORITHM}
	Rscript ${baseDir}/src/em_algorithm.R ${cell} ${cell.baseName}.pred
	"""
}


process cells_merging{
	tag "${sample_id}"
	publishDir "${params.outputDir}/Runfiles/isoform_quantification/fragment_probabilities/${sample_id}", overwrite: true
	cache true
    label "big_rec"

	input:
	tuple val(sample_id), file(pred_cells)

	output:
	tuple val(sample_id), path("${sample_id}_isoforms_quantified.txt")

	script:
	"""
    cat *.pred >> ${sample_id}_isoforms_quantified.txt
	"""
}




process dge_generation{
	tag "${sample_id}, ${isoforms}, ${raw_dge}"
	publishDir "${params.outputDir}/", overwrite: true, mode: 'copy', saveAs: { fn -> fn.endsWith('_APADGE_discarded.tsv') ? "dge_discarded/${fn}" : fn }
	cache true
    label "big_rec"

	input:
	tuple val(sample_id), path(isoforms), path(raw_dge)

	output:
	tuple val(sample_id), path("${sample_id}_APADGE.txt"), path("${sample_id}_seurat.RDS"), path("${sample_id}_APADGE_features.txt"), path("${sample_id}_APADGE_barcodes.txt"), path("${sample_id}_APADGE_discarded.tsv")

	script:
	"""
	# apa-agent patch: sparse DGE v2 (no pivot_wider; EM-discarded NA prob -> 0 + record; finite check)
	#src: ${SRC_MERGE_DGE_PRED}
	#Merge ALL cells prediction with DGE table
	Rscript ${baseDir}/src/merge_DGE_PRED.R ${raw_dge} ${isoforms} ${sample_id}_APADGE.txt

	#merge it into seurat object
	Rscript ${baseDir}/src/APAtoseurat.R ${sample_id}_APADGE.txt ${sample_id} ${sample_id}_seurat.RDS
	"""
}
