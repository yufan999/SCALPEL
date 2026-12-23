
library(data.table)
library(dplyr)
library(argparse)

# Merge the per-chromosome *_frag.reads files into one <barcode>.cell file per cell.
# The step used to ignore the exit status of every gawk call. A failed write (full disk,
# killed gawk, no gawk on PATH) then left incomplete .cell files and the em_algorithm
# step went on with whatever existed. Every failure now stops the task:
#   - no *_frag.reads input, or *.cell files that already exist (the merge appends);
#   - a gawk call with a non-zero exit status;
#   - a line without a barcode (it would be written to the hidden file ".cell", which the
#     process output glob "*.cell" does not collect);
#   - a total line count of the .cell files that differs from the one of the inputs.


#Argunent Parser
#**************
parser = ArgumentParser(description='merge cells from chromosome files')
parser$add_argument('frags_path', type="character", help='path of unique isoform all reads')
args = parser$parse_args()

# gawk writes <barcode>.cell into the current directory, so work inside the input directory.
if (!dir.exists(args$frags_path)) stop("not a directory: ", args$frags_path)
setwd(args$frags_path)


cell_files <- function() list.files(".", pattern = "\\.cell$", all.files = TRUE, full.names = TRUE)

# Total number of lines of the files, counted by gawk in batches (the command line has a length limit).
count_lines <- function(files) {
  total <- 0
  for (batch in split(files, ceiling(seq_along(files) / 200L))) {
    out <- suppressWarnings(system2("gawk", c("'END{print NR}'", shQuote(batch)), stdout = TRUE))
    status <- attr(out, "status")
    if ((!is.null(status) && status != 0L) || length(out) != 1L || is.na(suppressWarnings(as.numeric(out))))
      stop("counting lines with gawk failed (exit status ", if (is.null(status)) 0L else status, ")")
    total <- total + as.numeric(out)
  }
  total
}


#get files
all_files = list.files(".", pattern = "_frag\\.reads$")
if (length(all_files) == 0L) stop("no *_frag.reads file in ", getwd())
if (length(cell_files()) > 0L)
  stop("*.cell files exist before the merge (it appends to them): ", paste(head(basename(cell_files()), 3L), collapse = ", "))

#run awk on each of those files
status = vapply(all_files, function(x) {
  system(paste0("gawk '{print >> $1\".cell\"}' ", shQuote(x)))
}, integer(1))
if (any(status != 0L))
  stop("gawk failed (exit status ", paste(unique(status[status != 0L]), collapse = ","), ") for: ",
       paste(basename(all_files[status != 0L]), collapse = ", "))

cells = cell_files()
if (".cell" %in% basename(cells))
  stop("an input line has no barcode in column 1; it was written to the hidden file .cell")
if (length(cells) == 0L) stop("the merge wrote no .cell file")
n_in = count_lines(all_files)
n_out = count_lines(cells)
if (n_in != n_out) stop("line count differs: ", n_in, " input lines, ", n_out, " lines in the .cell files")
cat(sprintf("merged %.0f lines of %d files into %d cells\n", n_in, length(all_files), length(cells)))
