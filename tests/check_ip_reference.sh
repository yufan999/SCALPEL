#!/usr/bin/env bash
# Checks (fork) that a bad --ipdb fails loudly:
#   1. main.nf refuses tar.gz / gz / malformed references before any process runs;
#   2. ip_splitting fails on an empty chromosome shard unless --ip_allow_empty_chr lists it.
# Usage: NEXTFLOW=/path/to/nextflow bash tests/check_ip_reference.sh   (from the repository root)
set -uo pipefail

REPO="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)"
NEXTFLOW="${NEXTFLOW:-nextflow}"
TMP="$(mktemp -d)"
trap 'rm -rf "$TMP"' EXIT
fails=0

pass() { echo "[PASS] $1"; }
fail() { echo "[FAIL] $1"; fails=$((fails + 1)); }

# expect <name> <0|1 expected success> <pattern expected in the log or ''> <nextflow args...>
expect() {
    local name="$1" want_ok="$2" pattern="$3"; shift 3
    local dir="$TMP/run_$name"; mkdir -p "$dir"
    ( cd "$dir" && "$NEXTFLOW" -q run "$@" ) > "$dir/log" 2>&1
    local rc=$?
    # Nextflow writes task stderr into .nextflow.log and the task's .command.err
    cat "$dir/.nextflow.log" "$dir"/work/*/*/.command.err "$dir"/work/*/*/.command.out >> "$dir/log" 2>/dev/null
    local ok=1; [ "$rc" -eq 0 ] || ok=0
    if [ "$ok" -ne "$want_ok" ]; then
        fail "$name (exit $rc)"; tail -n 20 "$dir/log"; return
    fi
    if [ -n "$pattern" ] && ! grep -q -- "$pattern" "$dir/log"; then
        fail "$name (missing '$pattern')"; tail -n 20 "$dir/log"; return
    fi
    pass "$name"
}

printf 'chr1\t100\t112\t.\t.\t+\nchr1\t300\t315\t.\t.\t-\nchr2\t50\t60\t.\t.\t+\n' > "$TMP/ip.track"
( cd "$TMP" && tar -czf ip.track.tar.gz ip.track && gzip -c ip.track > ip.track.gz )
printf 'chr1\t100\t112\t+\n' > "$TMP/ip_4col.track"
printf 's1,a,b,c\n' > "$TMP/samplesheet.csv"

common=(--samplesheet "$TMP/samplesheet.csv" --transcriptome x.fa --gtf x.gtf --sequencing chromium -preview)
expect main_targz    0 "is gzip-compressed" "$REPO/main.nf" "${common[@]}" --ipdb "$TMP/ip.track.tar.gz"
expect main_gz       0 "is gzip-compressed" "$REPO/main.nf" "${common[@]}" --ipdb "$TMP/ip.track.gz"
expect main_4col     0 "not 6 tab-separated" "$REPO/main.nf" "${common[@]}" --ipdb "$TMP/ip_4col.track"
expect main_missing  0 "not found"          "$REPO/main.nf" "${common[@]}" --ipdb "$TMP/nope.track"
expect main_valid    1 ""                   "$REPO/main.nf" "${common[@]}" --ipdb "$TMP/ip.track"

split="$REPO/tests/check_ip_splitting.nf"
expect split_chr1          1 "chr1: 2 IP sites"        "$split" --ipref "$TMP/ip.track" --chr chr1
expect split_empty_strict  0 "no IP sites for chr9"    "$split" --ipref "$TMP/ip.track" --chr chr9
expect split_empty_allowed 1 "allowed by --ip_allow_empty_chr" "$split" --ipref "$TMP/ip.track" --chr chr9 --ip_allow_empty_chr chrM,chr9
expect split_gz            0 "is gzip-compressed"      "$split" --ipref "$TMP/ip.track.tar.gz" --chr chr1

if [ "$fails" -gt 0 ]; then echo "$fails check(s) failed"; exit 1; fi
echo "all ip reference checks passed"
