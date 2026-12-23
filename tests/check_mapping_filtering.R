#!/usr/bin/env Rscript
# Checks the scope of mapping_filtering.R filter (c): a CB::UMI with reads in unlinked genes is kept only in the
# gene with most reads (dropped on a tie), while overlapping genes that share a read of the fragment still need a
# transcript that explains every read of that fragment.
# Usage: Rscript tests/check_mapping_filtering.R [path/to/mapping_filtering.R]
cmd_args = commandArgs(trailingOnly = FALSE)
script_dir = dirname(normalizePath(sub("^--file=", "", cmd_args[grep("^--file=", cmd_args)])))
mf = commandArgs(trailingOnly = TRUE)[1]
if (is.na(mf)) mf = file.path(script_dir, "..", "src", "mapping_filtering.R")
mf = normalizePath(mf, mustWork = TRUE)

td = tempfile("check_mapping_filtering_")
dir.create(td)
owd = setwd(td)

# GA and GB are unrelated genes; GC overlaps the 3' part of GA on the same strand
exons = data.frame(seqnames = "chr21", start = c(1001, 50001, 1501), end = c(2000, 51000, 2000),
                   startR = 0, endR = c(999, 999, 499), strand = "+",
                   gene_name = c("GA", "GB", "GC"), transcript_name = c("TA1", "TB1", "TC1"),
                   exon_number = 1, bulk_TPMperc = 100, collapsed = "none")
write.table(exons, "chr21.exons", sep = "\t", quote = FALSE, row.names = FALSE)
f1 = "CB:Z:AAA-1::UB:Z:U1"  # two reads in GA only, one read in GB only -> kept in GA
f2 = "CB:Z:AAA-1::UB:Z:U2"  # one read in GA only, one read in the GA/GC overlap
f3 = "CB:Z:BBB-1::UB:Z:U3"  # one read in the GA/GC overlap
f4 = "CB:Z:CCC-1::"         # no UMI
f5 = "CB:Z:DDD-1::UB:Z:U5"  # one read in GA only, one read in GB only -> tie, dropped
bed = data.frame(chr = "chr21",
                 start = c(1100, 1300, 50100, 1100, 1700, 1700, 1100, 1100, 50100),
                 end = c(1190, 1390, 50190, 1190, 1790, 1790, 1190, 1190, 50190),
                 strand = "+", read = paste0("r", 1:9), frag = c(f1, f1, f1, f2, f2, f3, f4, f5, f5))
write.table(bed, "chr21.bed", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

rscript = file.path(R.home("bin"), "Rscript")
log = suppressWarnings(system2(rscript, c(shQuote(mf), "chr21.bed", "chr21.exons", "chr21.reads", "--label", "test:chr21"),
                               stdout = TRUE, stderr = TRUE))
status = attr(log, "status")
if (!is.null(status) && status != 0) {
  cat(log, sep = "\n")
  stop("mapping_filtering.R exited with status ", status)
}
out = readRDS("chr21.reads")
pairs = sort(unique(paste(out$frag.id, out$transcript_name)))

n_fail = 0
check = function(name, ok) {
  cat(if (ok) "PASS" else "FAIL", name, "\n")
  if (!ok) n_fail <<- n_fail + 1
}
expected = sort(c(paste(f1, "TA1"), paste(f2, "TA1"), paste(f3, "TA1"), paste(f3, "TC1")))
check("UMI in two unlinked genes is kept in the gene with most reads", paste(f1, "TA1") %in% pairs && !(paste(f1, "TB1") %in% pairs))
check("UMI split evenly between two unlinked genes is dropped", !any(grepl("DDD-1", pairs)))
check("overlapping gene that misses a read of the fragment is removed", !(paste(f2, "TC1") %in% pairs))
check("fragment inside the overlap keeps both genes", all(c(paste(f3, "TA1"), paste(f3, "TC1")) %in% pairs))
check("fragment without UMI is discarded", !any(grepl("CCC-1", pairs)))
check("exact set of fragment-transcript pairs", identical(pairs, expected))
check("output has no locus column", !("locus" %in% names(out)))
check("log reports the multi-locus fragments", any(grepl("several unlinked loci: 2 \\(kept in the majority locus: 1, dropped on a tie: 1\\)$", log)))
check("log reports filter c removing 1 of 5 pairs", any(grepl("filter c removed 1 of 5 ", log)))
check("log reports the concordance filter", any(grepl("concordance removed 0 ", log)))

# no read left: error unless --allow_empty is given
write.table(transform(bed, start = start + 200000, end = end + 200000, frag = f1), "off.bed", sep = "\t", quote = FALSE,
            row.names = FALSE, col.names = FALSE)
write.table(rbind(exons, transform(exons[2, ], start = 400001, end = 401000)), "off.exons", sep = "\t", quote = FALSE, row.names = FALSE)
empty_run = function(...) {
  o = suppressWarnings(system2(rscript, c(shQuote(mf), "off.bed", "off.exons", "off.reads", "--label", "test:chr21", ...),
                               stdout = TRUE, stderr = TRUE))
  list(status = if (is.null(attr(o, "status"))) 0 else attr(o, "status"), log = paste(o, collapse = "\n"))
}
strict = empty_run()
check("no read left: error and no output", strict$status != 0 && grepl("no read of 'off.bed' is left", strict$log, fixed = TRUE) && !file.exists("off.reads"))
allowed = empty_run("--allow_empty")
check("no read left with --allow_empty: warning and an empty table", allowed$status == 0 &&
        grepl("WARNING: mapping_filtering[test:chr21]: no read of", allowed$log, fixed = TRUE) && nrow(readRDS("off.reads")) == 0)

setwd(owd)
if (n_fail > 0) {
  cat(log, sep = "\n")
  quit(status = 1)
}
cat("all mapping_filtering checks passed\n")
