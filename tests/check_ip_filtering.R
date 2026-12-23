# Checks for src/ip_filtering.R (fork): explicit failure on an empty/bad IP reference,
# an allowed-empty opt-in, and a controlled positive/negative filtering case with stats.
# Usage: Rscript tests/check_ip_filtering.R   (from the repository root, SCALPEL R env)

suppressMessages(suppressWarnings(library(data.table)))
suppressMessages(suppressWarnings(library(dplyr)))

script = normalizePath(file.path("src", "ip_filtering.R"), mustWork = TRUE)
rscript = file.path(R.home("bin"), "Rscript")
tmp = tempfile("ipf_"); dir.create(tmp)
fails = 0
check = function(ok, what) {
    cat(sprintf("[%s] %s\n", if (ok) "PASS" else "FAIL", what))
    if (!ok) fails <<- fails + 1
}

# Synthetic reads with the 19 columns produced by mapping_filtering.R.
# T1 (gene G1, '-' strand) exon 1000-2000: 3' end at 1000, relative coord = pos - 1000.
# T2 (gene G2, '+' strand) exon 5000-6000: 3' end at 6000.
mk = function(readID, frag, strand, gene, tr, start, end, fg.start, fg.end, rd.start, rd.end) {
    data.frame(seqnames.rd = "chr1", start.rd = rd.start, end.rd = rd.end, strand.rd = strand,
               readID = readID, frag.id = frag, start = start, end = end, startR = 0L, endR = 1000L,
               strand = strand, gene_name = gene, transcript_name = tr, exon_number = 1L,
               bulk_TPMperc = 1, start.rdR = 0, end.rdR = 10, fg.start = fg.start, fg.end = fg.end,
               stringsAsFactors = FALSE)
}
reads = as_tibble(rbind(
    mk("r1", "f1", "-", "G1", "T1", 1000L, 2000L, 1600, 1700L, 1600, 1700L),  # 5' of the IP site -> removed
    mk("r2", "f2", "-", "G1", "T1", 1000L, 2000L, 1100, 1200L, 1100, 1200L),  # between 3' end and IP -> kept
    mk("r3", "f3", "+", "G2", "T2", 5000L, 6000L, 5100, 5300L, 5100, 5300L),  # 5' of the IP site ('+')
    mk("r4", "f4", "+", "G2", "T2", 5000L, 6000L, 5800, 5900L, 5800, 5900L)   # near 3' end -> kept
))
reads_rds = file.path(tmp, "chr1.reads"); saveRDS(reads, reads_rds)

ip_ok = file.path(tmp, "ok.ipdb")
writeLines(c("chr1\t1500\t1510\t.\t.\t-", "chr1\t5490\t5500\t.\t.\t+"), ip_ok)
ip_empty = file.path(tmp, "empty.ipdb"); invisible(file.create(ip_empty))
ip_bad = file.path(tmp, "bad.ipdb"); writeLines("chr1\t1500\t1510\t.\t.\tX", ip_bad)

run = function(tag, ipdb, thr = 60, extra = character()) {
    o = file.path(tmp, tag); dir.create(o)
    out = suppressWarnings(system2(rscript, c(script, reads_rds, ipdb, thr,
        file.path(o, "chr1.readid"), file.path(o, "chr1_unique.reads"), file.path(o, "chr1_mapped.ipdb"),
        file.path(o, "chr1_ipf.reads"), "--stats_out", file.path(o, "stats.tsv"), "--label", "s1:chr1", extra),
        stdout = TRUE, stderr = TRUE))
    status = attr(out, "status"); if (is.null(status)) status = 0L
    stats = if (file.exists(file.path(o, "stats.tsv"))) fread(file.path(o, "stats.tsv")) else NULL
    ids = if (file.exists(file.path(o, "chr1.readid"))) fread(file.path(o, "chr1.readid"))$readID else NULL
    list(status = status, log = paste(out, collapse = "\n"), stats = stats, ids = ids)
}

# A. empty reference without opt-in must fail
a = run("empty_strict", ip_empty)
check(a$status != 0 && grepl("has no sites", a$log), "empty IP reference stops with an error")

# B. empty reference with explicit opt-in passes everything through and says so
b = run("empty_allowed", ip_empty, extra = "--allow_empty_ipdb")
check(b$status == 0 && !is.null(b$stats) && b$stats$status == "skipped_empty_ipdb_allowed" &&
      b$stats$reads_out == 4, "allowed empty reference is recorded as skipped")

# C. positive control: '-' strand fragment 5' of an IP site is removed
c = run("positive", ip_ok)
check(c$status == 0, "positive control exits 0")
check(!is.null(c$stats) && c$stats$status == "filtered" && c$stats$ip_sites == 2 &&
      c$stats$ip_sites_mapped == 2, "both IP sites map to their transcripts")
check(!is.null(c$ids) && !("r1" %in% c$ids) && all(c("r2", "r4") %in% c$ids) && length(c$ids) == 2,
      "r1 removed, r2/r4 kept")
check(!is.null(c$stats) && c$stats$fragments_removed_minus == 1 && c$stats$reads_in == 4,
      "stats count one removed '-' fragment")
# Fork fix: the '+' strand check is no longer overwritten, so r3 (5' of the '+' IP site) is removed.
check(!is.null(c$stats) && c$stats$fragments_removed_plus == 1 && !("r3" %in% c$ids),
      "'+' strand fragment 5' of the IP site is removed")

# D. negative control: IP site closer than the threshold to the 3' end is ignored
d = run("threshold", ip_ok, thr = 600)
check(d$status == 0 && !is.null(d$stats) && d$stats$ip_sites_mapped == 0 && d$stats$reads_out == 4,
      "threshold above the IP distance removes nothing")

# E. malformed reference must fail
e = run("bad", ip_bad)
check(e$status != 0 && grepl("is not <chr>", e$log), "bad strand column stops with an error")

# F. no read left: r1 and r3 (5' of the IP sites) only
reads_rds = file.path(tmp, "removed.reads"); saveRDS(dplyr::filter(reads, readID %in% c("r1", "r3")), reads_rds)
f = run("none_left_strict", ip_ok)
check(f$status != 0 && grepl("no read left after internal priming filtering", f$log), "no read left stops with an error")
g = run("none_left_allowed", ip_ok, extra = "--allow_empty_reads")
check(g$status == 0 && !is.null(g$stats) && g$stats$reads_out == 0 && grepl("allowed by --allow_empty_chr", g$log),
      "no read left passes with --allow_empty_reads")
reads_rds = file.path(tmp, "none.reads"); saveRDS(reads[0, ], reads_rds)
h = run("none_in_strict", ip_ok)
check(h$status != 0 && grepl("no read before internal priming filtering", h$log), "no input read stops with an error")
h2 = run("none_in_allowed", ip_ok, extra = "--allow_empty_reads")
check(h2$status == 0, "no input read passes with --allow_empty_reads")

unlink(tmp, recursive = TRUE)
if (fails > 0) { cat(fails, "check(s) failed\n"); quit(status = 1) }
cat("all ip_filtering checks passed\n")
