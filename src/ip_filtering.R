

suppressMessages(suppressWarnings(library(argparse)))
suppressMessages(suppressWarnings(library(data.table)))
suppressMessages(suppressWarnings(library(dplyr)))
suppressMessages(suppressWarnings(library(stringr)))
suppressMessages(suppressWarnings(library(GenomicRanges)))


# Argument Parser
# +++++++++++++++
parser = ArgumentParser(description='Filtering of internal priming reads')
parser$add_argument('reads', type='character', help='path of bed_gtf file')
parser$add_argument('ip_file', type="character", help='path of internal priming ref file')
parser$add_argument('threshold_dist', type="character", help='distance of ip position from isoform end')
parser$add_argument('output_read_ids', type="character", help='path of output file for read ids mapped')
parser$add_argument('output_bed_unique', type="character", help='path of output file for read mapped in unique transcript gene')
parser$add_argument('output_ip', type="character", help='path of output ips')
parser$add_argument('output_path', type='character', help='path of output reads file')
# fork additions
parser$add_argument('--allow_empty_ipdb', action='store_true', default=FALSE,
                    help='allow an empty IP reference for this chromosome (otherwise stop with an error)')
parser$add_argument('--allow_empty_reads', action='store_true', default=FALSE,
                    help='allow a chromosome without any read before or after filtering (otherwise stop with an error)')
parser$add_argument('--stats_out', type='character', default=NULL, help='path of a one-row TSV with kept/removed counts')
parser$add_argument('--label', type='character', default='', help='label written to the stats row, e.g. sample:chr')
args = parser$parse_args()

#params
THRESHOLD_IP_DIST = as.numeric(args$threshold_dist)
if (is.na(THRESHOLD_IP_DIST)) stop("ip_filtering: threshold_dist is not numeric: ", args$threshold_dist)

write_stats = function(status, ip_sites, ip_sites_mapped, removed_plus, removed_minus, reads_in, reads_out) {
    if (is.null(args$stats_out)) return(invisible(NULL))
    st = data.table(label = args$label, status = status, threshold = THRESHOLD_IP_DIST,
                    ip_sites = ip_sites, ip_sites_mapped = ip_sites_mapped,
                    fragments_removed_plus = removed_plus, fragments_removed_minus = removed_minus,
                    reads_in = reads_in, reads_out = reads_out)
    fwrite(st, file = args$stats_out, sep = "\t")
    message(paste(names(st), st[1, ], sep = "=", collapse = " "))
}

#0. Opening
#-----------
message("Opening...")
#reads
reads = readRDS(args$reads)
READS_IN = nrow(distinct(reads, readID))
# fork: a chromosome without any read used to go through silently
check_reads = function(n, when) {
    if (n > 0) return(invisible(NULL))
    msg = paste0("ip_filtering[", args$label, "]: no read ", when, " internal priming filtering of '", args$reads, "'")
    if (!isTRUE(args$allow_empty_reads)) stop(msg, ". List this chromosome in --allow_empty_chr if it may be empty")
    message("WARNING: ", msg, "; allowed by --allow_empty_chr")
}
check_reads(READS_IN, "before")
#ipdb
ipdb = fread(args$ip_file,col.names = c("seqnames.ip","start.ip","end.ip","c4","c5","strand.ip"), nThread=1)
IP_SITES = nrow(ipdb)

# fork: an empty IP reference used to fall through silently and skip IP filtering
if (IP_SITES == 0 && !isTRUE(args$allow_empty_ipdb)) {
    stop("ip_filtering: IP reference '", args$ip_file, "' has no sites (", args$label, "). ",
         "Internal priming filtering would be skipped. Check --ipdb, or allow this chromosome with --ip_allow_empty_chr.")
}
if (IP_SITES > 0 && (!is.numeric(ipdb$start.ip) || !is.numeric(ipdb$end.ip) || !all(ipdb$strand.ip %in% c("+", "-")))) {
    stop("ip_filtering: IP reference '", args$ip_file, "' is not <chr> <start> <end> <name> <score> <strand(+/-)>")
}

if(nrow(ipdb)==0){
    message("ip_filtering: empty IP reference allowed for ", args$label, "; IP filtering skipped")

    #return void ipdb
    message("write ip sites mapped...")
    ipdb %>% fwrite(file=args$output_ip, sep="\t",row.names=F,col.names=F, nThread=2)

    #return reads
    #filtering
    reads = reads %>% 
     distinct(seqnames.rd,start.rd,end.rd,strand.rd,start.rdR,frag.id,start,end,gene_name,transcript_name,bulk_TPMperc,readID)

    #writing readID
    distinct(reads, readID) %>% fwrite(file=args$output_read_ids, sep="\t")
    reads = reads %>% dplyr::select(!readID)


    #4. Filter reads associated to genes with unique transcripts
    unique_genes = (reads %>% distinct(gene_name,transcript_name) %>% 
     group_by(gene_name) %>%
     summarise(count_tr = n()) %>%
     dplyr::filter(count_tr == 1))$gene_name
    reads_unique = reads %>% dplyr::filter(gene_name %in% unique_genes) %>% distinct()


    #5. Writing reads table
    message("writing...")
    reads = reads %>% dplyr::rename(dist_END="start.rdR")
    saveRDS(reads, file=args$output_path)
    #fwrite(reads, file=args$output_path, sep="\t", row.names=F, col.names=T, nThread=1)
    fwrite(reads_unique, file=args$output_bed_unique, sep="\t", row.names=F, col.names=F,  nThread=1)
    write_stats("skipped_empty_ipdb_allowed", 0L, 0L, 0L, 0L, READS_IN, READS_IN)


}else {

    ipdb = ipdb %>% dplyr::select(!c(c4,c5))

    #Mapping
    #-------
    message("mapping...")
    annots = distinct(reads, seqnames.rd,start,end,startR,endR,strand,gene_name,transcript_name) ; annots
    hits = GenomicRanges::findOverlaps(
      GenomicRanges::makeGRangesFromDataFrame(annots, seqnames.field = "seqnames.rd", keep.extra.columns = T),
      GenomicRanges::makeGRangesFromDataFrame(ipdb, seqnames.field = "seqnames.ip", start.field = "start.ip",
                                              end.field = "end.ip", strand.field = "strand.ip")
    )
    message("internal priming processing...")
    ipdb = cbind(annots[hits@from,], ipdb[hits@to,]) %>%
      dplyr::filter(start.ip>start & end.ip<end) %>%
      #calculation of internal priming relative coordinates
      mutate(start.ipR = ifelse(strand=="-",endR-(end-start.ip),NA),
             end.ipR = ifelse(strand=="-",endR-(end-end.ip),NA),
             start.ipR = ifelse(strand=="+",endR-(end.ip-start),start.ipR),
             end.ipR = ifelse(strand=="+",endR-(start.ip-start),end.ipR)) %>%
      dplyr::filter(start.ipR>=THRESHOLD_IP_DIST) %>%
      #Get the closest IP out of threshold distance for each transcript
      group_by(transcript_name) %>%
      dplyr::filter(start.ipR == min(start.ipR)) %>%
      distinct(transcript_name,gene_name,start.ip,end.ip) %>%
      data.table(); ipdb

    #3. Write internal priming annotation sites
    message("write ip sites mapped...")
    ipdb %>% fwrite(file=args$output_ip, sep="\t",row.names=F,col.names=F, nThread=2)


    IP_SITES_MAPPED = nrow(ipdb)

    #Merging
    message("ip sites filtering...")
    # fork: upstream's second ifelse() returned F instead of keeping the '+' result, so only
    # '-' strand fragments were ever removed. Fixed: the '-' check now keeps the '+' result.
    # Per-strand counts are written to the stats file. See APA_AGENT_CHANGES.md.
    todel = reads %>%
      left_join(ipdb) %>%
      #discard all fragment upstream of an IP position
      mutate(check=ifelse((!is.na(start.ip)) & strand=="+" & fg.end<start.ip,T,F),
             check=ifelse((!is.na(start.ip)) & strand=="-" & fg.start>end.ip,T,check),
             ftrs = paste0(transcript_name,"_",frag.id)) %>%
      dplyr::filter(check==T) %>%
      distinct(ftrs, strand)
    trs_todel = unique(todel$ftrs)

    #filtering
    reads = reads %>%
      mutate(ftrs=paste0(transcript_name,"_",frag.id)) %>%
      dplyr::filter(!ftrs %in% trs_todel) %>%
      distinct(seqnames.rd,start.rd,end.rd,strand.rd,start.rdR,frag.id,start,end,gene_name,transcript_name,bulk_TPMperc,readID)

    #writing readID
    read_ids = distinct(reads, readID)
    READS_OUT = nrow(read_ids)
    if (READS_IN > 0) check_reads(READS_OUT, "left after")
    read_ids %>% fwrite(file=args$output_read_ids, sep="\t")
    reads = reads %>% dplyr::select(!readID)


    #4. Filter reads associated to genes with unique transcripts
    unique_genes = (reads %>% distinct(gene_name,transcript_name) %>%
                      group_by(gene_name) %>%
                      summarise(count_tr = n()) %>%
                      dplyr::filter(count_tr == 1))$gene_name
    reads_unique = reads %>% dplyr::filter(gene_name %in% unique_genes) %>% distinct()


    #5. Writing reads table
    message("writing...")
    reads = reads %>% dplyr::rename(dist_END="start.rdR")
    saveRDS(reads, file=args$output_path)
    fwrite(reads_unique, file=args$output_bed_unique, sep="\t", row.names=F, col.names=F,  nThread=1)
    write_stats("filtered", IP_SITES, IP_SITES_MAPPED,
                sum(todel$strand == "+"), sum(todel$strand == "-"),
                READS_IN, READS_OUT)

}
