#!/usr/bin/env Rscript
# Checks gtf_processing.R isoform collapsing on both strands: isoforms whose 3' exon has another splice site
# (start on '+', end on '-') are kept apart, isoforms whose 3' ends lie within de_threshold are collapsed, only
# isoforms that match at every exon of the window are collapsed together, and '+' and '-' give the same result.
# Transcript names containing "_" must neither lose their group nor mix two groups. A group loses only its unquantified
# members; it is dropped as a whole, and counted in the log, when no member has a bulk quantification.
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
  ex("GS", "+", "TS3", c(101001, 101801), c(101100, 102000)),
  # GT '+': names containing "_" (RefSeq style), 3' ends 10 nt apart -> collapsed
  ex("GT", "+", "NM_001_1", c(111001, 111801), c(111100, 112000)),
  ex("GT", "+", "NM_001_2", c(111001, 111801), c(111100, 111990)),
  # GU '-': mirror of GT
  ex("GU", "-", "NR_002_1", c(121001, 121901), c(121200, 122000)),
  ex("GU", "-", "NR_002_2", c(121011, 121901), c(121200, 122000)),
  # GV '+': two groups with different members whose "_"-joined names are both TV1_TV2_TV3: {TV1_TV2, TV3} at the
  # first 3' end and {TV1, TV2_TV3} at the second. The first member starts 10 nt upstream, which fixes the join order
  ex("GV", "+", "TV1_TV2", c(131001, 131801), c(131100, 131990)),
  ex("GV", "+", "TV3", c(131011, 131801), c(131100, 132000)),
  ex("GV", "+", "TV1", c(135001, 135801), c(135100, 136000)),
  ex("GV", "+", "TV2_TV3", c(135011, 135801), c(135100, 135990)),
  # GW '-': two 3' end clusters of one gene, each with one group that ends at exon 2
  ex("GW", "-", "TW1", c(141001, 141901), c(141200, 142000)),
  ex("GW", "-", "TW2", c(141011, 141901), c(141200, 142000)),
  ex("GW", "-", "TW3", c(145011, 145901), c(145200, 146000)),
  ex("GW", "-", "TW4", c(145001, 145901), c(145200, 146000)),
  # groups with members missing from merge_quants.txt. GX '+': TX1 (farthest 3' end) is not quantified, TX2 is
  ex("GX", "+", "TX1", c(151001, 151801), c(151100, 152000)),
  ex("GX", "+", "TX2", c(151001, 151801), c(151100, 151990)),
  # GY '-': three members, only TY1 is not quantified; TY3 has the highest TPM of the others
  ex("GY", "-", "TY1", c(161001, 161901), c(161200, 162000)),
  ex("GY", "-", "TY2", c(161011, 161901), c(161200, 162000)),
  ex("GY", "-", "TY3", c(161006, 161901), c(161200, 162000)),
  # GZ '+': {TZ1, TZ2} is not quantified at all; the single isoform TZ3 at another 3' end is
  ex("GZ", "+", "TZ1", c(171001, 171801), c(171100, 172000)),
  ex("GZ", "+", "TZ2", c(171001, 171801), c(171100, 171990)),
  ex("GZ", "+", "TZ3", c(175001, 175801), c(175100, 176000))
)
write.table(gtf, "chr21.gtf", sep = "\t", quote = FALSE, row.names = FALSE, col.names = FALSE)
qf = data.frame(gene_name = c("GP", "GP", "GM", "GM", "GC", "GC", "GD", "GD", rep("GI", 4), rep("GJ", 4),
                              rep("GK", 3), rep("GL", 3), rep("GN", 3), rep("GO", 3), rep("GS", 3),
                              rep("GT", 2), rep("GU", 2), rep("GV", 4), rep("GW", 4), "GX", "GY", "GY", "GZ"),
                transcript_name = c("TP1", "TP2", "TM1", "TM2", "TC1", "TC2", "TD1", "TD2",
                                    "TI1", "TI2", "TI3", "TI4", "TJ1", "TJ2", "TJ3", "TJ4",
                                    "TK1", "TK2", "TK3", "TL1", "TL2", "TL3",
                                    "TN1", "TN2", "TN3", "TO1", "TO2", "TO3", "TS1", "TS2", "TS3",
                                    "NM_001_1", "NM_001_2", "NR_002_1", "NR_002_2",
                                    "TV1_TV2", "TV3", "TV1", "TV2_TV3", "TW1", "TW2", "TW3", "TW4",
                                    "TX2", "TY2", "TY3", "TZ3"),
                bulk_TPMperc = c(60, 40, 60, 40, 60, 40, 60, 40, 30, 30, 25, 15, 30, 30, 25, 15,
                                 50, 30, 20, 50, 30, 20, 50, 30, 20, 50, 30, 20, 50, 30, 20,
                                 60, 40, 60, 40, 30, 10, 20, 40, 10, 20, 30, 40, 100, 30, 70, 100))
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
# number of rows of `gene` that show the two members a and b (in either order). The joined string is never split:
# names may contain "_"
n_rows = function(gene, a, b) sum(coll$gene_name == gene & coll$collapsed %in% c(paste0(a, "_", b), paste0(b, "_", a)))
# TRUE when a and b form the only group of `gene`
only_group = function(gene, a, b) n_rows(gene, a, b) == 1 && sum(coll$gene_name == gene) == 1
exons = read.delim("chr21.exons")
kept = sort(unique(exons$transcript_name))

n_fail = 0
check = function(name, ok) {
  cat(if (ok) "PASS" else "FAIL", name, "\n")
  if (!ok) n_fail <<- n_fail + 1
}
check("'+' isoforms with another 3' exon acceptor are not collapsed", !("GP" %in% coll$gene_name))
check("'-' isoforms with another 3' exon acceptor are not collapsed", !("GM" %in% coll$gene_name))
check("'+' isoforms with 3' ends within de_threshold are collapsed", only_group("GC", "TC1", "TC2"))
check("'-' isoforms with 3' ends within de_threshold are collapsed", only_group("GD", "TD1", "TD2"))
check("'+' only isoforms matching at every exon are collapsed", only_group("GI", "TI3", "TI4"))
check("'-' only isoforms matching at every exon are collapsed", only_group("GJ", "TJ3", "TJ4"))
check("'+' matching isoforms shorter than another cluster member are collapsed", only_group("GK", "TK1", "TK2"))
check("'-' matching isoforms shorter than another cluster member are collapsed", only_group("GL", "TL1", "TL2"))
check("'-' clipped and naturally ending exons match despite a continuing transcript", only_group("GN", "TN1", "TN2"))
check("'+' clipped and naturally ending exons match despite a continuing transcript", only_group("GO", "TO1", "TO2"))
check("single-exon isoforms are collapsed next to a longer isoform", only_group("GS", "TS1", "TS2"))
check("'+' isoforms with '_' in their names are collapsed", only_group("GT", "NM_001_1", "NM_001_2"))
check("'-' isoforms with '_' in their names are collapsed", only_group("GU", "NR_002_1", "NR_002_2"))
check("two groups with the same joined names stay two groups", n_rows("GV", "TV1", "TV2_TV3") == 2 && sum(coll$gene_name == "GV") == 2)
check("two groups ending at the same exon in two 3' end clusters stay two groups",
      n_rows("GW", "TW1", "TW2") == 1 && n_rows("GW", "TW3", "TW4") == 1 && sum(coll$gene_name == "GW") == 2)
check("exactly eighteen collapsed groups", nrow(coll) == 18)
check("kept transcripts", identical(kept, sort(c("TP1", "TP2", "TM1", "TM2", "TC1", "TD1",
                                                  "TI1", "TI2", "TI3", "TJ1", "TJ2", "TJ3",
                                                  "TK1", "TK3", "TL1", "TL3",
                                                  "TN1", "TN3", "TO1", "TO3", "TS1", "TS3",
                                                  "NM_001_1", "NR_002_1", "TV1_TV2", "TV2_TV3", "TW2", "TW4",
                                                  "TX2", "TY3", "TZ3"))))
check("collapsed '+' representative takes the farthest 3' end", max(exons$end[exons$transcript_name == "TC1"]) == 22000)
check("collapsed '-' representative takes the farthest 3' end", min(exons$start[exons$transcript_name == "TD1"]) == 31001)
check("each group with the same joined names takes its own representative and 3' end",
      identical(kept[kept %in% c("TV1_TV2", "TV3", "TV1", "TV2_TV3")], sort(c("TV1_TV2", "TV2_TV3"))) &&
        max(exons$end[exons$transcript_name == "TV1_TV2"]) == 132000 &&
        max(exons$end[exons$transcript_name == "TV2_TV3"]) == 136000)
check("each 3' end cluster takes its own representative and 3' end",
      identical(kept[kept %in% paste0("TW", 1:4)], c("TW2", "TW4")) &&
        min(exons$start[exons$transcript_name == "TW2"]) == 141001 &&
        min(exons$start[exons$transcript_name == "TW4"]) == 145001)
log_n = sub("^.*gtf_processing\\[chr21\\]: collapsed isoform groups: ", "", grep("collapsed isoform groups: ", log, value = TRUE))
check("log reports the collapsed group count", identical(log_n, "18") && nrow(coll) == 18)
# the 3' end of a group is that of all its members, quantified or not, as for fully quantified groups
check("'+' group with an unquantified member keeps its quantified member, with the group's 3' end",
      identical(kept[kept %in% c("TX1", "TX2")], "TX2") && max(exons$end[exons$transcript_name == "TX2"]) == 152000)
check("'-' group with an unquantified member keeps the quantified member with the highest TPM, with the group's 3' end",
      identical(kept[kept %in% paste0("TY", 1:3)], "TY3") && min(exons$start[exons$transcript_name == "TY3"]) == 161001)
check("group without any quantified member is dropped, the gene's other isoform stays",
      identical(kept[kept %in% paste0("TZ", 1:3)], "TZ3"))
log_d = sub("^.*no member has a bulk quantification: ", "", grep("no member has a bulk quantification: ", log, value = TRUE))
check("log reports the groups dropped for lack of quantification", identical(log_d, "1 (genes: 1)"))

# a chromosome without any quantified transcript stops the script unless --allow_empty is given
writeLines("G0\tT0\t1", "other_quants.txt")
empty_run = function(...) {
  out = suppressWarnings(system2(rscript, c(shQuote(gp), "chr21.gtf", "other_quants.txt", "600", "30", "empty.exons",
                                            "empty.exons_unique", "--label", "chr21", ...), stdout = TRUE, stderr = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0 else attr(out, "status"), log = paste(out, collapse = "\n"))
}
strict = empty_run()
check("no quantified transcript: error", strict$status != 0 && grepl("has a bulk quantification in 'other_quants.txt'", strict$log, fixed = TRUE))
allowed = empty_run("--allow_empty")
check("no quantified transcript with --allow_empty: warning, no output",
      allowed$status == 0 && grepl("WARNING: gtf_processing[chr21]", allowed$log, fixed = TRUE) && !file.exists("empty.exons"))

setwd(owd)
if (n_fail > 0) {
  cat(log, sep = "\n")
  quit(status = 1)
}
cat("all gtf_processing checks passed\n")
