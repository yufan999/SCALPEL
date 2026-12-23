#!/usr/bin/env nextflow
/* Minimal driver for sample loading, bam_splitting and bedfile_conversion; used by tests/check_bam_splitting.sh, which
copies it next to src/ and workflows/ (the processes find their scripts through baseDir) */
nextflow.enable.dsl = 2

params.sample = null
params.input = null          // chromium: CellRanger directory; dropseq: BAM file
params.dge = 'none'
params.chrs = 'chr1'

include { samples_loading; bedfile_conversion } from './workflows/reads_processing.nf'

workflow {
    isoforms = Channel.fromList(params.chrs.split(',') as List).map { tuple(it, 'exons', 'unique', 'collapsed') }
    samples_loading(Channel.of([params.sample, 'R1', 'R2', params.input, params.dge]), isoforms)
    bedfile_conversion(samples_loading.out.selected_bams)
}
