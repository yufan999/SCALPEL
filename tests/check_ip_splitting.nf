#!/usr/bin/env nextflow
/* Minimal driver for the ip_splitting process; used by tests/check_ip_reference.sh */
nextflow.enable.dsl = 2

params.outputDir = "${launchDir}/out"
params.ip_allow_empty_chr = ''
params.ipref = null
params.chr = 'chr1'

include { ip_splitting } from '../workflows/reads_processing.nf'

workflow {
    ip_splitting(Channel.of([params.chr, file(params.ipref)])) | view
}
