#!/usr/bin/env Rscript
# Checks gtf_processing.R isoform collapsing on both strands: isoforms whose 3' exon has another splice site
# (start on '+', end on '-') are kept apart, isoforms whose 3' ends lie within de_threshold are collapsed, only
# isoforms that match at every exon of the window are collapsed together, and '+' and '-' give the same result.
# Usage: Rscript tests/check_gtf_processing.R [path/to/gtf_processing.R]
cmd_args = commandArgs(trailingOnly = FALSE)
script_dir = dirname(normalizePath(sub("^--file=", "", cmd_args[grep("^--file=", cmd_args)])))
gp = commandArgs(trailingOnly = TRUE)[1]
if (is.na(gp)) gp = file.path(script_dir, "..", "src", "gtf_processing.R")
gp = normalizePath(gp, mustWork = TRUE)

td = tempfile("check_gtf_processing_")
dir.create(td)
owd = setwd(td)

ex = function(gene, strand, tr, starts, ends) {
  data.frame(seqnames = "chr21", start = starts, end = ends, width = ends - starts + 1, strand = strand,
             gene_id = gene, gene_name = gene, transcript_id = tr, transcript_name = tr)
}
gtf = rbind(
  # GP '+': same upstream exon, 3' exon with another splice acceptor -> distinct isoforms
  ex("GP", "+", "TP1", c(1001, 1801), c(1100, 2000)),
  ex("GP", "+", "TP2", c(1001, 1851), c(1100, 2000)),
  # GM '-': mirror of GP
  ex("GM", "-", "TM1", c(11001, 11901), c(11200, 12000)),
  ex("GM", "-", "TM2", c(11001, 11901), c(11150, 12000)),
  # GC '+': 3' ends 10 nt apart, otherwise identical -> collapsed
  ex("GC", "+", "TC1", c(21001, 21801), c(21100, 22000)),
  ex("GC", "+", "TC2", c(21001, 21801), c(21100, 21990)),
  # GD '-': mirror of GC
  ex("GD", "-", "TD1", c(31001, 31901), c(31200, 32000)),
  ex("GD", "-", "TD2", c(31011, 31901), c(31200, 32000)),
  # GI '+': all four share the 5'-most exon; TI2 has another exon-1 acceptor, TI1 another exon-2 acceptor than
  # TI3/TI4. Only TI3 and TI4 match at every exon (upstream collapsed all four at the last exon)
  ex("GI", "+", "TI1", c(41001, 41301, 41801), c(41100, 41400, 42000)),
  ex("GI", "+", "TI2", c(41001, 41301, 41811), c(41100, 41400, 42000)),
  ex("GI", "+", "TI3", c(41001, 41351, 41801), c(41100, 41400, 42000)),
  ex("GI", "+", "TI4", c(41001, 41351, 41801), c(41100, 41400, 42000)),
  # GJ '-': mirror of GI
  ex("GJ", "-", "TJ1", c(51001, 51601, 51901), c(51200, 51650, 52000)),
  ex("GJ", "-", "TJ2", c(51001, 51601, 51901), c(51190, 51700, 52000)),
  ex("GJ", "-", "TJ3", c(51001, 51601, 51901), c(51200, 51700, 52000)),
  ex("GJ", "-", "TJ4", c(51001, 51601, 51901), c(51200, 51700, 52000)),
  # GK '+': TK1 and TK2 have two exons in the window and match (their 5'-most boundary differs, which is free);
  # TK3 shares them and has a third exon. TK1/TK2 are collapsed (upstream recorded only at TK3's third exon)
  ex("GK", "+", "TK1", c(61301, 61801), c(61400, 62000)),
  ex("GK", "+", "TK2", c(61311, 61801), c(61400, 62000)),
  ex("GK", "+", "TK3", c(61001, 61301, 61801), c(61100, 61400, 62000)),
  # GL '-': mirror of GK
  ex("GL", "-", "TL1", c(71001, 71601), c(71200, 71700)),
  ex("GL", "-", "TL2", c(71001, 71601), c(71200, 71690)),
  ex("GL", "-", "TL3", c(71001, 71601, 71901), c(71200, 71700, 72000)),
  # GN '-': TN1 is clipped at the window inside exon 2, TN2 ends there on its own (both end at exon 2 and match);
  # TN3 continues and its exon 2 ends past TN1's cut. TN1/TN2 are collapsed, TN3 is not
  ex("GN", "-", "TN1", c(81001, 81501), c(81200, 82500)),
  ex("GN", "-", "TN2", c(81001, 81501), c(81200, 81892)),
  ex("GN", "-", "TN3", c(81011, 81501, 81990), c(81200, 81905, 81994)),
  # GO '+': mirror of GN
  ex("GO", "+", "TO1", c(91500, 92801), c(92500, 93000)),
  ex("GO", "+", "TO2", c(92109, 92801), c(92500, 93000)),
  ex("GO", "+", "TO3", c(91990, 92096, 92801), c(91994, 92500, 92990)),
  # GS '+': TS1/TS2 have a single exon in the window (both clipped), TS3 has two. TS1/TS2 are collapsed at exon 1
  ex("GS", "+", "TS1", 101001, 102000),
  ex("GS", "+", "TS2", 101201, 102000),
  ex("GS", "+", "TS3", c(101001, 101801), c(101100, 102000))
)
write.table(gtf, "chr21.gtf", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
qf = data.frame(gene_name = c("GP", "GP", "GM", "GM", "GC", "GC", "GD", "GD", rep("GI", 4), rep("GJ", 4),
                              rep("GK", 3), rep("GL", 3), rep("GN", 3), rep("GO", 3), rep("GS", 3)),
                transcript_name = c("TP1", "TP2", "TM1", "TM2", "TC1", "TC2", "TD1", "TD2",
                                    "TI1", "TI2", "TI3", "TI4", "TJ1", "TJ2", "TJ3", "TJ4",
                                    "TK1", "TK2", "TK3", "TL1", "TL2", "TL3",
                                    "TN1", "TN2", "TN3", "TO1", "TO2", "TO3", "TS1", "TS2", "TS3"),
                bulk_TPMperc = c(60, 40, 60, 40, 60, 40, 60, 40, 30, 30, 25, 15, 30, 30, 25, 15,
                                 50, 30, 20, 50, 30, 20, 50, 30, 20, 50, 30, 20, 50, 30, 20))
write.table(qf, "merge_quants.txt", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)

rscript = file.path(R.home("bin"), "Rscript")
log = suppressWarnings(system2(rscript, c(shQuote(gp), "chr21.gtf", "merge_quants.txt", "600", "30",
                                          "chr21.exons", "chr21.exons_unique", "--label", "chr21"),
                               stdout = TRUE, stderr = TRUE))
status = attr(log, "status")
if (!is.null(status) && status != 0) {
  cat(log, sep = "\n")
  stop("gtf_processing.R exited with status ", status)
}
coll = if (file.size("chr21_collapsed_isoforms.txt") > 0) {
  read.delim("chr21_collapsed_isoforms.txt", header = FALSE, col.names = c("gene_name", "collapsed"))
} else data.frame(gene_name = character(0), collapsed = character(0))
groups = vapply(strsplit(coll$collapsed, "_", fixed = TRUE), function(x) paste(sort(x), collapse = "_"), "")
exons = read.delim("chr21.exons")
kept = sort(unique(exons$transcript_name))

n_fail = 0
check = function(name, ok) {
  cat(if (ok) "PASS" else "FAIL", name, "\n")
  if (!ok) n_fail <<- n_fail + 1
}
check("'+' isoforms with another 3' exon acceptor are not collapsed", !("GP" %in% coll$gene_name))
check("'-' isoforms with another 3' exon acceptor are not collapsed", !("GM" %in% coll$gene_name))
check("'+' isoforms with 3' ends within de_threshold are collapsed", "TC1_TC2" %in% groups)
check("'-' isoforms with 3' ends within de_threshold are collapsed", "TD1_TD2" %in% groups)
check("'+' only isoforms matching at every exon are collapsed", "TI3_TI4" %in% groups && sum(coll$gene_name == "GI") == 1)
check("'-' only isoforms matching at every exon are collapsed", "TJ3_TJ4" %in% groups && sum(coll$gene_name == "GJ") == 1)
check("'+' matching isoforms shorter than another cluster member are collapsed", "TK1_TK2" %in% groups && sum(coll$gene_name == "GK") == 1)
check("'-' matching isoforms shorter than another cluster member are collapsed", "TL1_TL2" %in% groups && sum(coll$gene_name == "GL") == 1)
check("'-' clipped and naturally ending exons match despite a continuing transcript", "TN1_TN2" %in% groups && sum(coll$gene_name == "GN") == 1)
check("'+' clipped and naturally ending exons match despite a continuing transcript", "TO1_TO2" %in% groups && sum(coll$gene_name == "GO") == 1)
check("single-exon isoforms are collapsed next to a longer isoform", "TS1_TS2" %in% groups && sum(coll$gene_name == "GS") == 1)
check("exactly nine collapsed groups", length(groups) == 9)
check("kept transcripts", identical(kept, sort(c("TP1", "TP2", "TM1", "TM2", "TC1", "TD1",
                                                  "TI1", "TI2", "TI3", "TJ1", "TJ2", "TJ3",
                                                  "TK1", "TK3", "TL1", "TL3",
                                                  "TN1", "TN3", "TO1", "TO3", "TS1", "TS3"))))
check("collapsed '+' representative takes the farthest 3' end", max(exons$end[exons$transcript_name == "TC1"]) == 22000)
check("collapsed '-' representative takes the farthest 3' end", min(exons$start[exons$transcript_name == "TD1"]) == 31001)
check("log reports the collapsed group count", any(grepl("gtf_processing\\[chr21\\]: collapsed isoform groups: 9$", log)))

setwd(owd)
if (n_fail > 0) {
  cat(log, sep = "\n")
  quit(status = 1)
}
cat("all gtf_processing checks passed\n")
