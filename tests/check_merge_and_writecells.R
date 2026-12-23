# merge_and_writecells.R must stop on every failure instead of leaving incomplete .cell files.
script <- sub('^--file=', '', grep('^--file=', commandArgs(FALSE), value=TRUE))
repo <- dirname(dirname(normalizePath(script)))
merge <- file.path(repo, 'src/merge_and_writecells.R')
rscript <- file.path(R.home('bin'), 'Rscript')
tmp <- tempfile('merge_cells_'); dir.create(tmp)

# Run in a fresh directory holding the given frag files; fake_gawk replaces gawk on PATH.
run <- function(files, extra = function(dir) NULL, fake_gawk = NULL) {
  dir <- tempfile('case_', tmp); dir.create(dir)
  for (n in names(files)) writeLines(files[[n]], file.path(dir, n))
  extra(dir)
  env <- character()
  if (!is.null(fake_gawk)) {
    bin <- file.path(dir, 'fakebin'); dir.create(bin)
    body <- gsub('@REAL@', Sys.which('gawk')[[1]], fake_gawk, fixed = TRUE)
    writeLines(c('#!/bin/bash', body), file.path(bin, 'gawk')); Sys.chmod(file.path(bin, 'gawk'), '755')
    env <- paste0('PATH=', bin, ':', Sys.getenv('PATH'))
  }
  out <- suppressWarnings(system2(rscript, c('--vanilla', shQuote(merge), shQuote(dir)), stdout = TRUE, stderr = TRUE, env = env))
  list(dir = dir, status = if (is.null(attr(out, 'status'))) 0L else attr(out, 'status'), out = paste(out, collapse = '\n'))
}
expect <- function(ok, label) { if (!ok) stop('FAIL: ', label, call. = FALSE); cat('PASS', label, '\n') }
frags <- list(chr1_frag.reads = c('AAA-1\tt1\t0.5', 'CCC-1\tt2\t0.5', 'AAA-1\tt3\t0.1'),
              chr2_frag.reads = c('CCC-1\tt4\t0.2', 'GGG-1\tt5\t0.9'))

r <- run(frags)
expect(r$status == 0L, 'valid input: exit 0')
cells <- sort(list.files(r$dir, pattern = '\\.cell$', all.files = TRUE))
expect(identical(cells, c('AAA-1.cell', 'CCC-1.cell', 'GGG-1.cell')), 'valid input: one .cell per barcode')
expect(length(readLines(file.path(r$dir, 'AAA-1.cell'))) == 2L && length(readLines(file.path(r$dir, 'CCC-1.cell'))) == 2L, 'valid input: lines kept per barcode')
expect(grepl('merged 5 lines of 2 files into 3 cells', r$out, fixed = TRUE), 'valid input: summary line')

r <- run(list())
expect(r$status != 0L && grepl('no *_frag.reads file', r$out, fixed = TRUE), 'no input file: error')

r <- run(frags, fake_gawk = 'exit 3')
expect(r$status != 0L && grepl('gawk failed (exit status 3)', r$out, fixed = TRUE), 'gawk exits non-zero: error naming the status')

# A gawk that writes the first file and then dies on the second one.
r <- run(frags, fake_gawk = 'case "$*" in *chr2_frag*) exit 2;; esac; exec @REAL@ "$@"')
expect(r$status != 0L && grepl('chr2_frag.reads', r$out, fixed = TRUE), 'gawk fails on one file: that file is named')

# The line count of the .cell files disagrees with the one of the inputs.
r <- run(frags, fake_gawk = 'case "$*" in *END*.cell*) echo 1;; *) exec @REAL@ "$@";; esac')
expect(r$status != 0L && grepl('line count differs', r$out, fixed = TRUE), 'line count mismatch: error')

r <- run(c(frags, list(chr3_frag.reads = c('AAA-1\tt1\t0.5', ''))))
expect(r$status != 0L && grepl('no barcode', r$out, fixed = TRUE), 'line without barcode: error')

r <- run(frags, extra = function(dir) writeLines('x', file.path(dir, 'AAA-1.cell')))
expect(r$status != 0L && grepl('exist before the merge', r$out, fixed = TRUE), 'existing .cell file: error')
cat('ALL PASS\n')
