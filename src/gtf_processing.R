#!/usr/bin/env Rscript

# =============================================================================
# Script: gtf_processing.R
# Description: Collapse isoforms based on exon position similarity and bulk expression
# Outputs: GTF with exon model (with collapsed isoforms) and unique isoform gene list
# =============================================================================

#libs
library(argparse)
library(dplyr)
library(data.table)

#ArgumentParser
parser = ArgumentParser(description='Process GTF file')
parser$add_argument('GTF_PATH', type="character", help='path of gtf file')
parser$add_argument('QF_PATH', type="character", help='path of salmon file')
parser$add_argument('DIST_TR', type="character", help='transcriptomic distance range threshold')
parser$add_argument('DIST_TR_EXON', type="character", help='transcripts inter distance threshold')
parser$add_argument('OUTPUT', type="character", help='path of output gtf file')
parser$add_argument('OUTPUT_UNIQUE', type="character", help='path of output gtf file unique isoform')
# fork addition
parser$add_argument('--label', type="character", default='', help='label for log messages, e.g. chromosome')
parser$add_argument('--allow_empty', action='store_true', default=FALSE,
                    help='allow a chromosome without any bulk-quantified isoform: warn and write no output (otherwise stop)')
args = parser$parse_args()


GTF_PATH = args$GTF_PATH
QF_PATH = args$QF_PATH
DT_THRESHOLD = as.numeric(args$DIST_TR)
DT_EX_THRESHOLD = as.numeric(args$DIST_TR_EXON)


#Functions
#----------

groupExon_ends = function(x, distance_exon){
  #Function for grouping exon with similar ends
  #=============================================
  if (is.unsorted(x)) {
    idx <- order(x)
    x <- x[idx]
  } else idx <- integer()
  res <- cumsum(c(1L, diff(x) > distance_exon))
  res[idx] <- res
  res
}

collapseIsoforms = function(x, distance_ex){
  #function for collapsing Isoforms
  #================================
  # fork: returns one row per member transcript of each group: group_id (<3' end cluster>:<exon>:<group number>,
  # unique within the gene), transcript_name, and collapsed (the "_"-joined member names, for display only: names may
  # contain "_", so it is neither split nor used to group). Upstream returned only the joined names

  #get isoforms with similar ends
  strand = x$strand[1]
  x.tmp = x %>%
    dplyr::filter(exon_number==1)
  x.tmp = x.tmp %>%
    dplyr::mutate(clusters = ifelse(strand=="-",groupExon_ends(start, distance_ex),groupExon_ends(end, distance_ex)))
  simIsoforms = group_by(x.tmp, clusters) %>% dplyr::filter(n()>1)
  simIsoforms = lapply(split(simIsoforms, simIsoforms$clusters), function(x) x$transcript_name)
  x = suppressMessages(dplyr::left_join(x, distinct(x.tmp, transcript_name, clusters))) %>% data.table()

  #filter input tab
  collapsed = data.frame(group_id=character(0), transcript_name=character(0), collapsed=character(0))
  #loop on similar isoforms
  for(trs in simIsoforms){
    curr = dplyr::filter(x, transcript_name %in% trs)
    max_exon = max(curr$exon_number)
    # fork: `key` is the group a transcript has belonged to so far and `alive` the transcripts still grouped
    # with another one. Upstream regrouped every transcript of the cluster at each exon, so isoforms that differ
    # at an inner exon were still collapsed when they matched at the last exon of the window.
    # fork: n_ex is the transcript's last exon in the window; a group is recorded at the exon where its members end
    curr = dplyr::mutate(curr, key = "") %>% group_by(transcript_name) %>% dplyr::mutate(n_ex = max(exon_number)) %>% ungroup()
    alive = trs
    # fork: visit exons 3'->5' (exon 1 first) on both strands. Upstream used unique() in genomic order, which on
    # '+' starts at the 5'-most exon, records the group there and never checks exon 1 (over-collapsing)
    for(ind in sort(unique(curr$exon_number))){
      current = curr %>% dplyr::filter(exon_number==ind, transcript_name %in% alive) %>% dplyr::mutate(ends_here = n_ex == ind)
      #in last exons
      if(ind==1){
        if(strand=="-"){
          if(ind==max_exon){current = dplyr::mutate(current, end=max(end))}
          # fork: the 5' boundary of a transcript's last exon in the window is free, as upstream treats the cluster's last
          # exon. An exon clipped at the window is always the transcript's last one, so upstream's separate alignment of
          # clipped exons (endR==distance_transcriptome-1) is covered and was removed, here and for the inner exons
          current = group_by(current, clusters, ends_here) %>% mutate(end = ifelse(ends_here, max(end), end)) %>% ungroup()
          current.2 = group_by(current, clusters, end, ends_here) %>%
            mutate(collapsed = paste(transcript_name, collapse = "_"), nCollapsed = n_distinct(transcript_name),
                   key_next = paste0(ind, ":", dplyr::cur_group_id())) %>%
            dplyr::filter(nCollapsed!=1) %>% ungroup()
        }else{
          if(ind==max_exon){current = dplyr::mutate(current, start=min(start))}
          current = group_by(current, clusters, ends_here) %>% mutate(start = ifelse(ends_here, min(start), start)) %>% ungroup()
          current.2 = group_by(current, clusters, start, ends_here) %>%
            mutate(collapsed = paste(transcript_name, collapse = "_"), nCollapsed = n_distinct(transcript_name),
                   key_next = paste0(ind, ":", dplyr::cur_group_id())) %>%
            dplyr::filter(nCollapsed!=1) %>% ungroup()
        }
        #breaking rule
        if(nrow(current.2)==0){break}
        # fork: groups whose transcripts end at this exon are recorded; the others go on, each keeping its group as
        # key. Upstream recorded only at the cluster's last exon, so groups of shorter transcripts were never recorded
        collapsed = rbind(collapsed, dplyr::filter(current.2, ends_here) %>%
                            dplyr::transmute(group_id = paste0(clusters, ":", key_next), transcript_name, collapsed))
        alive = current.2$transcript_name[!current.2$ends_here]
        # (the key is a group id, not the "_"-joined names, which can collide when names contain "_")
        curr = dplyr::mutate(curr, key = current.2$key_next[match(transcript_name, current.2$transcript_name)])
      }else{
        if(strand=="-"){
          if(ind==max_exon){current = dplyr::mutate(current, end=max(end))}
          current = group_by(current, key, start, ends_here) %>% mutate(end = ifelse(ends_here, max(end), end)) %>% ungroup()
        }else{
          if(ind==max_exon){current = dplyr::mutate(current, start=min(start))}
          current = group_by(current, key, end, ends_here) %>% mutate(start = ifelse(ends_here, min(start), start)) %>% ungroup()
        }
        # fork: group the boundary-harmonised exons within the group so far; upstream ignored the harmonisation and
        # the earlier exons. ends_here keeps a clipped exon apart from the exon of a transcript that continues
        current.2 = group_by(current,key,start,end,ends_here) %>%
          mutate(collapsed=NA, collapsed = paste(transcript_name, collapse="_"), nCollapsed = n_distinct(transcript_name),
                 key_next = paste0(ind, ":", dplyr::cur_group_id())) %>%
          dplyr::filter(nCollapsed!=1) %>% ungroup()
        #breaking rule
        if(nrow(current.2)==0){break}
        # fork: groups whose transcripts end at this exon are recorded; the others go on, each keeping its group as
        # key. Upstream recorded only at the cluster's last exon, so groups of shorter transcripts were never recorded
        collapsed = rbind(collapsed, dplyr::filter(current.2, ends_here) %>%
                            dplyr::transmute(group_id = paste0(clusters, ":", key_next), transcript_name, collapsed))
        alive = current.2$transcript_name[!current.2$ends_here]
        # (the key is a group id, not the "_"-joined names, which can collide when names contain "_")
        curr = dplyr::mutate(curr, key = current.2$key_next[match(transcript_name, current.2$transcript_name)])
      }
    }
  }
  return(collapsed)
}



# File opening
#gtf..
gtf = fread(GTF_PATH, col.names=c("seqnames","start","end","width","strand","gene_id","gene_name","transcript_id","transcript_name"))

#. Read bulk quantification...
qf = fread(QF_PATH, col.names=c("gene_name","transcript_name", "bulk_TPMperc")) %>% dplyr::filter(transcript_name %in% gtf$transcript_name)

# fork: upstream only warned and wrote nothing, so the chromosome silently disappeared from every sample
if(nrow(qf)==0 && !isTRUE(args$allow_empty)){
  stop("gtf_processing[", args$label, "]: none of the ", dplyr::n_distinct(gtf$transcript_name), " transcripts of '", GTF_PATH,
       "' has a bulk quantification in '", QF_PATH, "'. Check that --gtf and --transcriptome use the same transcripts, ",
       "or list this chromosome in --allow_empty_chr to leave it out")
}

if(nrow(qf)==0){

  message("WARNING: gtf_processing[", args$label, "]: no bulk quantification for any transcript of '", GTF_PATH,
          "'; allowed by --allow_empty_chr, the chromosome is left out")

}else{

  #. Formatting table
  gtf = gtf %>%
    arrange(seqnames,start,desc(end)) %>% 
    group_by(transcript_name) %>% 
    dplyr::mutate(exon_number = ifelse(strand=="+",n():1,1:n())) %>% 
    arrange(transcript_name) %>% 
    data.table()

  #. Calculate relative coordinates
  gtf = gtf %>% 
    arrange(transcript_name,exon_number) %>% 
    group_by(transcript_name) %>% 
    group_modify(~{
      starts = .x$start
      ends = .x$end
      startR = rep(NA,length(starts))
      endR = rep(NA,length(ends))
      for(i in .x$exon_number){
      if(i==1){
          startR[i] = 0
          endR[i] = (ends[i] - (starts[i])) - 1
      }else{
          startR[i] = endR[i-1] + 1
          endR[i] = startR[i] + (ends[i] - starts[i])
      }
      .x$startR = startR
      .x$endR = endR
      }
      .x
    }) %>%
  distinct(seqnames,start,end,strand,startR,endR,gene_name,transcript_name,exon_number) %>%
  #Truncate isoforms within transcriptomic distance threshold
  dplyr::filter(startR < DT_THRESHOLD) %>%
  mutate(start = ifelse(strand == "+" & endR>DT_THRESHOLD,end-(DT_THRESHOLD-startR),start),
          end = ifelse(strand== "-" & endR>DT_THRESHOLD,start+(DT_THRESHOLD-startR),end),
          endR = ifelse(endR>DT_THRESHOLD,DT_THRESHOLD-1,endR)) %>%
  arrange(seqnames,start,desc(end),transcript_name) %>%
  data.table()

  #. Identification of similar isoforms
  collapseds.tab = gtf %>%
    group_by(gene_name) %>%  
    group_modify(~{collapseIsoforms(.x, DT_EX_THRESHOLD)}) %>%
    ungroup() ; collapseds.tab
  message("gtf_processing[", args$label, "]: collapsed isoform groups: ",
          nrow(distinct(collapseds.tab, gene_name, group_id)))


  #. Format collapsed table
  # fork: joined on the member transcripts; upstream split the joined names at "_", which lost names containing "_".
  # A transcript in two groups is an error. Each transcript outside any group gets a group_id of its own
  gtf = left_join(gtf, collapseds.tab, by = c("gene_name", "transcript_name"), relationship = "many-to-one") %>%
    dplyr::mutate(collapsed = ifelse(is.na(group_id),"none",collapsed),
                  group_id = ifelse(is.na(group_id),paste0("none:", transcript_name),group_id))

  #writing
  # fork: one line per group, also when two groups of a gene have the same joined names
  distinct(gtf, gene_name, group_id, collapsed) %>%
    dplyr::filter(collapsed!="none") %>% 
    dplyr::select(gene_name, collapsed) %>%
    data.table::fwrite(file = paste0(gtf$seqnames[1],"_collapsed_isoforms.txt"), sep="\t", col.names = F, row.names = F)

  #. Collapsing similar transcripts
  # fork: grouped by (gene_name, group_id); upstream grouped by the joined names
  gtf = left_join(gtf, qf)
  # fork: a group none of whose members has a bulk quantification is dropped, like an unquantified transcript outside
  # any group; the number of such groups is reported
  unquantified = dplyr::filter(gtf, collapsed!="none") %>%
    group_by(gene_name, group_id) %>%
    dplyr::summarise(lost = all(is.na(bulk_TPMperc)), .groups = "drop") %>%
    dplyr::filter(lost)
  message("gtf_processing[", args$label, "]: collapsed isoform groups dropped, no member has a bulk quantification: ",
          nrow(unquantified), " (genes: ", dplyr::n_distinct(unquantified$gene_name), ")")
  # fork: the maximum is taken over the quantified members. Upstream's max() was NA as soon as one member had no bulk
  # quantification, which dropped the whole group, quantified members included
  gtf = gtf %>%
    group_by(gene_name, group_id) %>%
    dplyr::mutate(check=if(all(is.na(bulk_TPMperc))) NA_real_ else ifelse(collapsed!="none",max(bulk_TPMperc,na.rm=TRUE),bulk_TPMperc),
      end=ifelse(strand=="+" & collapsed!="none" & exon_number==1,max(end),end), 
      start=ifelse(strand=="-" & collapsed!="none" & exon_number==1,min(start),start)) %>% 
    # upstream behaviour, kept on purpose: when members tie at the group's maximum (e.g. all 0), every tied
    # transcript is kept, so the group is not reduced to one isoform
    dplyr::filter(bulk_TPMperc==check) %>% 
    group_by(gene_name, group_id) %>%
    dplyr::mutate(endR=ifelse(collapsed!="none" & exon_number==max(exon_number), (startR + (end-start)) - 1, endR)) %>% 
    ungroup() %>% 
    distinct(seqnames,start,end,startR,endR,strand,gene_name,transcript_name,exon_number,bulk_TPMperc,collapsed)

  #. Writing
  #all exons entries
  fwrite(gtf, file = args$OUTPUT, sep="\t", nThread=1)

  #. Writing all genes with unique isoforms
  gtf_unique = gtf %>% dplyr::select(gene_name,transcript_name) %>%
    distinct() %>% 
    group_by(gene_name) %>% 
    mutate(counts = n()) %>%
    dplyr::filter(counts == 1) %>% 
    ungroup()
  
  gtf_unique = gtf_unique[,c("gene_name","counts")]
  data.table::fwrite(gtf_unique, file=args$OUTPUT_UNIQUE, sep="\t")

}
