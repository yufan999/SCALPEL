
suppressMessages(suppressWarnings(library(argparse)))
suppressMessages(suppressWarnings(library(data.table)))
suppressMessages(suppressWarnings(library(dplyr)))
suppressMessages(suppressWarnings(library(GenomicRanges)))


# Argument Parser
# +++++++++++++++
parser = ArgumentParser(description='Filtering of unmappeds reads and Cleaning')
parser$add_argument('bed', type='character', help='path of bed_gtf file')
parser$add_argument('exons', type='character', help='path of exons file')
parser$add_argument('output_path', type='character', help='path of output bed file')
# fork addition
parser$add_argument('--label', type='character', default='', help='label for log messages, e.g. sample:chr')
parser$add_argument('--allow_empty', action='store_true', default=FALSE,
                    help='allow a chromosome where no read is left after filtering (otherwise stop with an error)')
args = parser$parse_args()


#0. Opening
#reads
reads = fread(
  args$bed,
  col.names = c("seqnames.rd","start.rd","end.rd","strand.rd","read.id","frag.id"),
  nThread=1)

#-discard inconsistent fragments
# fork: upstream filtered on is.na(frag.id), which is never TRUE after separate(), so fragments
# without a cell barcode or UMI were never discarded. Discard them as intended and report the count.
frags_toDel = dplyr::distinct(reads, frag.id) %>% tidyr::separate(frag.id, into = c("bc","umi"), sep="::", remove=F, fill="right") %>%
    dplyr::filter(is.na(bc) | is.na(umi) | bc == "" | umi == "")
reads = dplyr::filter(reads, !frag.id %in% frags_toDel$frag.id)
message("mapping_filtering[", args$label, "]: fragments without CB/UMI discarded: ", nrow(frags_toDel))

#exons
gtf = fread(args$exons, nThread=1)

#BED file 1-based conversion
reads$start.rd = reads$start.rd + 1

#Processing of reads
reads = reads %>%
  dplyr::filter(start.rd>min(gtf$start)-1e5 & end.rd<max(gtf$end)+1e5) %>%
  #discard pcr replicates
  dplyr::distinct(seqnames.rd,start.rd,end.rd,strand.rd,frag.id, .keep_all = T)

#Mapping reads into the genome
hits = GenomicRanges::findOverlaps(
  GenomicRanges::makeGRangesFromDataFrame(reads, seqnames.field = "seqnames.rd", start.field = "start.rd",
                                          end.field = "end.rd", strand.field = "strand.rd"),
  GenomicRanges::makeGRangesFromDataFrame(gtf, seqnames.field = "seqnames", start.field = "start",
                                          end.field = "end", strand.field = "strand")
)
mapped = cbind(reads[hits@from,], gtf[hits@to,]) %>%
  dplyr::filter(strand.rd==strand) %>%
  dplyr::select(!seqnames) %>%
  tidyr::separate(col="read.id", into=c("readID","splice.pos"), sep="/", remove = F) %>%
  data.table() %>%
  dplyr::mutate(splice.pos=as.numeric(as.character(splice.pos)))

#Filtering operations
#a. discard fragments associated to intergenics/intronics reads
reads = mapped %>%
  dplyr::filter(!frag.id %in% (reads %>% dplyr::filter(!(read.id %in% mapped$read.id)))$frag.id)

rm(mapped)
rm(hits)
gc()

#b. discard fragments associated to reads overlapping transcripts coordinates
trs.todel = (reads %>%
               dplyr::mutate(check=ifelse(exon_number==1 & strand=="+" & start.rd<start,"wrong_overlap","correct"),
                      check=ifelse(exon_number==1 & strand=="-" & end.rd>end,"wrong_overlap",check),
                      check=ifelse(exon_number!=1 & (start.rd<start | end.rd>end), "wrong_overlap",check)) %>%
               dplyr::filter(check=="wrong_overlap") %>%
               dplyr::distinct(frag.id, transcript_name) %>%
               dplyr::reframe(ftrs = paste0(frag.id,"_",transcript_name)))$ftrs
reads = reads %>%
  dplyr::mutate(ftrs = paste0(frag.id,"_",transcript_name)) %>%
  dplyr::filter(!(ftrs %in% trs.todel))

#c. For each fragment, check if the mapped transcripts intersect all the associated read ids
# fork: a locus is a set of genes linked to each other by a shared read of the fragment. A fragment (CB::UMI)
# with reads in several unlinked loci is kept only in the locus holding most of its reads, and dropped on a tie.
# This resembles, but is not, Cell Ranger's UMI-to-gene assignment: the votes here are the distinct readIDs left after
# deduplication and filters (a) and (b), without a MAPQ filter and per chromosome; Cell Ranger counts the raw reads
# confidently mapped (MAPQ 255) to each gene. These are mostly one molecule's reads split between paralogs
# (e.g. GATD3/GATD3B) plus a few UMI collisions; counting the reads over the whole chromosome, as upstream meant to,
# would remove every such fragment. Within the locus a transcript must still explain every read of the fragment.
frag_gene = data.table::as.data.table(as.data.frame(dplyr::distinct(reads, frag.id, readID, gene_name)))
frag_gene[, locus := gene_name]
repeat {
  frag_gene[, read_locus := min(locus), by = .(frag.id, readID)]
  frag_gene[, new_locus := min(read_locus), by = .(frag.id, gene_name)]
  if (all(frag_gene$new_locus == frag_gene$locus)) break
  frag_gene[, locus := new_locus]
}
locus_reads = frag_gene[, .(n_reads = data.table::uniqueN(readID)), by = .(frag.id, locus)]
locus_reads[, `:=`(n_loci = .N, is_top = n_reads == max(n_reads)), by = frag.id]
locus_reads[, n_top := sum(is_top), by = frag.id]
n_multi = locus_reads[n_loci > 1, data.table::uniqueN(frag.id)]
n_tie = locus_reads[n_loci > 1 & n_top > 1, data.table::uniqueN(frag.id)]
keep_locus = locus_reads[is_top & n_top == 1, .(frag.id, locus)]
frag_gene = unique(frag_gene[, .(frag.id, gene_name, locus)])[keep_locus, on = .(frag.id, locus), nomatch = NULL]
reads = dplyr::inner_join(reads, as.data.frame(frag_gene), by = c("frag.id", "gene_name"))
rm(frag_gene, locus_reads, keep_locus)
message("mapping_filtering[", args$label, "]: fragments with reads in several unlinked loci: ", n_multi,
        " (kept in the majority locus: ", n_multi - n_tie, ", dropped on a tie: ", n_tie, ")")
trs.todel = (reads %>%
  group_by(frag.id, locus) %>%
  mutate(nb.readIDs_tot = n_distinct(readID)) %>%
  group_by(frag.id,transcript_name) %>%
  dplyr::reframe(nb.readIDs_counted = n_distinct(readID), nb.readIDs_tot,ftrs) %>%
  distinct() %>%
  # fork: upstream compared nb.readIDs_tot with itself (always FALSE), so this filter never removed anything
  dplyr::filter(nb.readIDs_counted!=nb.readIDs_tot) %>%
  data.table())$ftrs
n_ftrs_before = dplyr::n_distinct(reads$ftrs)
reads = reads %>%
  dplyr::filter(!(ftrs %in% trs.todel)) %>% data.table()
message("mapping_filtering[", args$label, "]: filter c removed ", length(unique(trs.todel)),
        " of ", n_ftrs_before, " fragment-transcript pairs not covering all reads of the fragment")


#d. checks spliced reads coherency
reads = reads %>%
  group_by(readID) %>%
  dplyr::mutate(nb.splices = n_distinct(splice.pos), splice.pos = as.numeric(as.character(splice.pos)), splice.pos = ifelse(is.na(splice.pos), 0, splice.pos)) %>% data.table()

spliceds = reads %>% dplyr::filter(nb.splices>1) %>% arrange(readID)
unspliceds = reads %>% dplyr::filter(nb.splices==1) %>% dplyr::filter(splice.pos<=1)

#---- bordering criteria
trs.todel = (spliceds %>% dplyr::filter((start.rd != start) & (end.rd != end)) %>% distinct(ftrs))$ftrs
spliceds = spliceds %>% dplyr::filter(!(ftrs %in% trs.todel))
unspliceds = unspliceds %>% dplyr::filter(!(ftrs %in% trs.todel))

#---- Number of splices on a transcript
#a
trs.todel = (spliceds %>%
  group_by(transcript_name,readID) %>%
  dplyr::filter(n_distinct(read.id)!=nb.splices) %>% distinct(ftrs))$ftrs
spliceds = dplyr::filter(spliceds, !(ftrs %in% trs.todel))
unspliceds = dplyr::filter(unspliceds, !(ftrs %in% trs.todel))

#---- exon consecutivity coherency
trs.todel = (spliceds %>%
  group_by(transcript_name,readID) %>%
  mutate(consecutivity = abs(max(diff(exon_number))), nb_exons = n_distinct(exon_number)) %>%
  dplyr::filter(consecutivity!=1 | nb_exons != nb.splices) %>%
  distinct(ftrs))$ftrs
spliceds = dplyr::filter(spliceds, !(ftrs %in% trs.todel))
unspliceds = dplyr::filter(unspliceds, !(ftrs %in% trs.todel))

#---- concordance unspliced/spliced fragments
#(? is there spliced reads of a fragment not associated to the same transcript in spliced/unspliced ?)
# fork: upstream matched ftrs against the data frame trs.todel, which only matches when it has exactly one row,
# so this filter did nothing; use its ftrs column
tmp = distinct(spliceds, frag.id, transcript_name, ftrs)
trs.todel = (dplyr::filter(unspliceds, frag.id %in% tmp$frag.id) %>%
  dplyr::filter(!(ftrs %in% tmp$ftrs)) %>%
  distinct(ftrs))$ftrs
unspliceds = dplyr::filter(unspliceds, !(ftrs %in% trs.todel))
message("mapping_filtering[", args$label, "]: spliced/unspliced concordance removed ", length(trs.todel),
        " fragment-transcript pairs")

#--- Merging unspliceds and spliceds
reads = rbind(spliceds, unspliceds) %>%
  dplyr::select(!c(read.id,splice.pos,ftrs)) %>%
  distinct()

#free memory space
rm(unspliceds)
rm(spliceds)
rm(tmp)
rm(trs.todel)
gc()

# fork: a chromosome without any mapped read used to go through silently
if (nrow(reads) == 0) {
  msg = paste0("mapping_filtering[", args$label, "]: no read of '", args$bed, "' is left after mapping to '", args$exons, "' and filtering")
  if (!isTRUE(args$allow_empty)) stop(msg, ". Check that --gtf and the BAM use the same genome and chromosome names, ",
                                      "or list this chromosome in --allow_empty_chr if it may be empty")
  message("WARNING: ", msg, "; allowed by --allow_empty_chr")
}

#Calculate relative coordinates
reads = reads %>%
  dplyr::mutate(start.rdR = ifelse(strand=="+",endR-(end.rd-start),NA),
         end.rdR = ifelse(strand=="+",endR-(start.rd-start),NA),
         start.rdR = ifelse(strand=="-",endR-(end-start.rd),start.rdR),
         end.rdR = ifelse(strand=="-",endR-(end-end.rd),end.rdR))


#-Dump reads distribution distance on transcriptomic space
tmp = distinct(reads,seqnames.rd,start.rd,end.rd,strand.rd,start,end,startR,endR,start.rdR,end.rdR,gene_name,transcript_name,frag.id,readID) %>%
    group_by(frag.id) %>%
    mutate(fg.rdR=min(start.rdR)) %>%
    ungroup()
data.table::fwrite(tmp, file="read_distance_distribution_on_transcriptomic_scope.txt", sep="\t", row.names=F)

#Writing
reads %>%
  dplyr::select(!c(collapsed,nb.splices,locus)) %>%
  dplyr::distinct() %>%
  dplyr::group_by(transcript_name, frag.id) %>%
  dplyr::mutate(fg.start = min(start.rd), fg.end=max(end.rd)) %>%
  ungroup() %>%
  saveRDS(file = args$output_path)
