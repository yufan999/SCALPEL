#!/usr/bin/env bash
# Checks (fork) of bam_splitting and bedfile_conversion on a synthetic CellRanger output, run through Nextflow:
#   1. the BAM is read through CellRanger's .bai: no task builds an index, a missing .bai is an error;
#   2. a chromosome without reads stops the run unless --allow_empty_chr lists it;
#   3. a failure in the middle of a pipe, or tagger counts that do not match the BAM files, stops the run;
#   4. editing a src/ script makes -resume run the task again.
# Needs samtools, bam2bed, gawk, python and Rscript with Seurat in PATH.
# Usage: NEXTFLOW=/path/to/nextflow bash tests/check_bam_splitting.sh [repository root to test]
set -uo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO="$(cd "${1:-$HERE/..}" && pwd)"
NEXTFLOW="${NEXTFLOW:-nextflow}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
fails=0

pass() { echo "[PASS] $1"; }
fail() { echo "[FAIL] $1"; fails=$((fails + 1)); }
check() { local name="$1"; shift; if "$@"; then pass "$name"; else fail "$name"; fi; }

# pipe <dir>: a copy of the pipeline files, so that a check can edit one
pipe() { mkdir -p "$1" && cp -r "$REPO/src" "$REPO/workflows" "$REPO/nextflow.config" "$1/" && cp "$HERE/check_bam_splitting.nf" "$1/main.nf"; }

echo "process { withLabel: 'small_rec|big_rec' { cpus = 1; memory = '2 GB'; maxForks = 2; maxRetries = 0 } }" > "$TMP/resources.config"

# nf <run dir> <pipeline dir> <args...>; exit code in $rc, task output appended to <run dir>/log
nf() {
    local dir="$1" p="$2"; shift 2
    mkdir -p "$dir"
    ( cd "$dir" && NXF_ANSI_LOG=false "$NEXTFLOW" -c "$TMP/resources.config" run "$p/main.nf" --outputDir "$dir/out" "$@" ) > "$dir/log" 2>&1
    rc=$?
    cat "$dir"/work/*/*/.command.err "$dir"/work/*/*/.command.out >> "$dir/log" 2>/dev/null
}
# expect <name> <0|1 expected success> <pattern expected in the log or ''> <pipeline dir> <nextflow args...>
expect() {
    local name="$1" want_ok="$2" pattern="$3" p="$4"; shift 4
    nf "$TMP/run_$name" "$p" "$@"
    local ok=1; [ "$rc" -eq 0 ] || ok=0
    if [ "$ok" -ne "$want_ok" ]; then fail "$name (exit $rc)"; tail -n 25 "$TMP/run_$name/log"; return; fi
    if [ -n "$pattern" ] && ! grep -q -- "$pattern" "$TMP/run_$name/log"; then
        fail "$name (missing '$pattern')"; tail -n 25 "$TMP/run_$name/log"; return
    fi
    pass "$name"
}
n_reads() { samtools view -c "$TMP/run_$1/out/Runfiles/reads_processing/bam_splitting/S1/$2.bam" 2>/dev/null || echo none; }
is() { [ "$1" = "$2" ] || { echo "  got '$1', expected '$2'"; false; }; }

# --- synthetic CellRanger output. chr1: 3000 reads of 3 cells, each read present twice (PCR duplicates), 100 reads without
# UB and 500 reads of a barcode outside the whitelist; chr2: no read; chr3: 1 read of a barcode outside the whitelist
CR="$TMP/cr/S1"; mkdir -p "$CR/outs/filtered_feature_bc_matrix"
python - << 'EOF' | samtools view -b -o "$CR/outs/possorted_genome_bam.bam" -
import random
random.seed(1)
print('@HD\tVN:1.6\tSO:coordinate')
for c in ('chr1', 'chr2', 'chr3'):
    print(f'@SQ\tSN:{c}\tLN:1000000')
def rec(name, chrom, pos, cb, ub):
    seq = ''.join(random.choice('ACGT') for _ in range(90))
    qual = ''.join(chr(random.randint(35, 73)) for _ in range(90))
    tags = [f'CB:Z:{cb}'] + ([f'UB:Z:{ub}'] if ub else []) + [f'XC:Z:{cb}', f'XM:Z:{ub}']
    return '\t'.join([name, '0', chrom, str(pos), '255', '90M', '*', '0', '0', seq, qual] + tags)
cells = ['AAAA-1', 'CCCC-1', 'GGGG-1']
for i in range(3000):
    for d in range(2):
        print(rec(f'r{i}_{d}', 'chr1', 1000 + 10 * i, cells[i % 3], f'UMI{i}'))
    if i % 30 == 0:
        print(rec(f'noub{i}', 'chr1', 1000 + 10 * i, cells[0], ''))
    if i % 6 == 0:
        print(rec(f'out{i}', 'chr1', 1000 + 10 * i, 'TTTT-1', f'UMI{i}'))
print(rec('x', 'chr3', 500, 'TTTT-1', 'UMIx'))
EOF
BAM="$CR/outs/possorted_genome_bam.bam"
samtools index "$BAM"
printf '%s\n' AAAA-1 CCCC-1 GGGG-1 | gzip -c > "$CR/outs/filtered_feature_bc_matrix/barcodes.tsv.gz"
printf 'G1\tG1\tGene Expression\nG2\tG2\tGene Expression\n' | gzip -c > "$CR/outs/filtered_feature_bc_matrix/features.tsv.gz"
printf '%%%%MatrixMarket matrix coordinate integer general\n2 3 3\n1 1 5\n1 2 4\n2 3 3\n' | gzip -c > "$CR/outs/filtered_feature_bc_matrix/matrix.mtx.gz"
# variant <name>: a copy of the CellRanger output to damage
variant() { mkdir -p "$TMP/$1" && cp -r "$CR" "$TMP/$1/S1"; echo "$TMP/$1/S1"; }

P="$TMP/pipe"; pipe "$P"
run=(--sequencing chromium --sample S1 --dedup_mode compound_cb_ub)

# --- 1. index
expect normal 1 "" "$P" "${run[@]}" --input "$CR"
check "compound_cb_ub keeps one read per cell and UMI" is "$(n_reads normal chr1)" 3000
check "one BED row per read" is "$(cat "$TMP"/run_normal/out/Runfiles/reads_processing/bedfile_conversion/S1/chr1.bed 2>/dev/null | wc -l)" 3000
check "no task builds an index" is "$(grep -l 'samtools index' "$TMP"/run_normal/work/*/*/.command.sh | wc -l)" 0
expect upstream_mode 1 "" "$P" --sequencing chromium --sample S1 --dedup_mode upstream --input "$CR"
v="$(variant nobai)"; rm "$v/outs/possorted_genome_bam.bam.bai"
expect missing_bai 0 "possorted_genome_bam.bam.bai of sample S1 is missing or empty" "$P" "${run[@]}" --input "$v"

# --- 2. empty chromosome
expect empty_strict 0 "ERROR: no reads left for S1 chr2" "$P" "${run[@]}" --input "$CR" --chrs chr1,chr2
expect empty_allowed 1 "WARNING: no reads left for S1 chr2; allowed by --allow_empty_chr" "$P" "${run[@]}" --input "$CR" --chrs chr1,chr2 --allow_empty_chr chrY,chr2
check "an allowed empty chromosome gives no BAM, the others stay" is "$(n_reads empty_allowed chr1) $(n_reads empty_allowed chr2)" "3000 none"
expect empty_other_not_allowed 0 "ERROR: no reads left for S1 chr2" "$P" "${run[@]}" --input "$CR" --chrs chr1,chr2 --allow_empty_chr chr3
expect empty_after_whitelist 0 "ERROR: no reads left for S1 chr3" "$P" "${run[@]}" --input "$CR" --chrs chr3
expect chr_not_in_bam 0 "ERROR: no reads left for S1 chrZ" "$P" "${run[@]}" --input "$CR" --chrs chrZ

# --- 3. truncated or altered streams
v="$(variant damaged)"
python - "$v/outs/possorted_genome_bam.bam" << 'EOF'
import sys
b = bytearray(open(sys.argv[1], 'rb').read())
m = len(b) * 3 // 4
b[m:m + 200] = b'\0' * 200
open(sys.argv[1], 'wb').write(b)
EOF
expect damaged_bam 0 "" "$P" "${run[@]}" --input "$v"
PC="$TMP/pipe_crash"; pipe "$PC"
sed -i "s/^        kept += 1$/        kept += 1\n        if kept == 1000: sys.exit('tagger crashed')/" "$PC/src/combined_cell_umi_tag.py"
expect tagger_crash 0 "tagger crashed" "$PC" "${run[@]}" --input "$CR"
PL="$TMP/pipe_loss"; pipe "$PL"
sed -i "s/^        kept += 1$/        kept += 1\n        if kept == 1000: break/" "$PL/src/combined_cell_umi_tag.py"
expect tagger_loses_records 0 "ERROR: tagger" "$PL" "${run[@]}" --input "$CR"
# bam2bed itself exits 0 when its input is damaged; stubs earlier in PATH stand for a non-zero exit and for that case
real_bam2bed="$(command -v bam2bed)"; mkdir "$TMP/stub1" "$TMP/stub2"
printf '#!/usr/bin/env bash\n"%s" "$@"\necho "bam2bed failed" >&2\nexit 1\n' "$real_bam2bed" > "$TMP/stub1/bam2bed"
printf '#!/usr/bin/env bash\nhead -c 100000 | "%s" "$@"\n' "$real_bam2bed" > "$TMP/stub2/bam2bed"
chmod +x "$TMP"/stub?/bam2bed
PATH="$TMP/stub1:$PATH" expect bam2bed_fails 0 "bam2bed failed" "$P" "${run[@]}" --input "$CR"
PATH="$TMP/stub2:$PATH" expect bam2bed_truncated 0 "ERROR: chr1.bed of S1 is incomplete" "$P" "${run[@]}" --input "$CR"

# --- Drop-seq branch: the index is built once per sample
expect dropseq 1 "" "$P" --sequencing dropseq --sample S1 --input "$BAM" --chrs chr1,chr3
check "dropseq reads and index" is "$(n_reads dropseq chr3) $(grep -l 'samtools index' "$TMP"/run_dropseq/work/*/*/.command.sh | wc -l)" "1 1"

# --- 4. cache
nf "$TMP/run_normal" "$P" "${run[@]}" --input "$CR" -resume
check "unchanged scripts: all tasks cached" is "$(grep -c 'Submitted process' "$TMP/run_normal/log")" 0
echo '# edited' >> "$P/src/combined_cell_umi_tag.py"
nf "$TMP/run_normal" "$P" "${run[@]}" --input "$CR" -resume
check "edited src/ script: its task runs again" is "$(grep -c 'Submitted process > samples_loading:bam_splitting' "$TMP/run_normal/log")" 1
check "edited src/ script: tasks before it stay cached" is "$(grep -c 'Cached process > samples_loading:read_10x' "$TMP/run_normal/log")" 1

if [ "$fails" -gt 0 ]; then echo "$fails check(s) failed"; exit 1; fi
echo "all bam_splitting checks passed"
