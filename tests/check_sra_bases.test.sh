#!/usr/bin/env bash
# Tests for bin/check_sra_bases, with a fake curl that serves a saved ENA reply (#158).
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/bin" "$tmp/work"
# shellcheck disable=SC2016
printf '#!/usr/bin/env bash\n[ -s "$REPLY_FILE" ] || exit 22\ncat "$REPLY_FILE"\n' > "$tmp/bin/curl"
chmod +x "$tmp/bin/curl"
export PATH="$tmp/bin:$here/bin:$PATH" REPLY_FILE="$tmp/reply"
cd "$tmp/work"
expect() { # <name> <output, or "short"> [base_count]
    if [ $# -eq 3 ]; then printf 'run_accession\tbase_count\nSRR1\t%s\n' "$3" > "$REPLY_FILE"; fi
    got=$(check_sra_bases SRR1 2> /dev/null) || got=short
    [ "$got" = "$2" ] || { echo "FAIL $1: $got"; exit 1; }
    echo "ok $1"
}
# 20 bases in all. Another run's reads must not count.
printf '@r1\nACGTACGTAC\n+\nIIIIIIIIII\n' | tee SRR1_1.fastq SRR1_2.fastq SRR10.fastq SRR10_1.fastq > /dev/null
expect "both mates" checked 20
expect "a little short" checked 22
expect "more than ENA lists" checked 10
expect "no count at ENA" unchecked ""
expect "zero count at ENA" unchecked 0
rm SRR1_2.fastq
expect "one mate missing" short 20
mv SRR1_1.fastq SRR1.fastq
expect "one mate missing, single file" short 20
expect "single-end" checked 10
printf 'run_accession\tbase_count\n' > "$REPLY_FILE"; expect "run unknown to ENA" unchecked
: > "$REPLY_FILE"; expect "ENA down" unchecked
