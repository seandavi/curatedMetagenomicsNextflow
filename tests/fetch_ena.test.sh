#!/usr/bin/env bash
# Tests for bin/fetch_ena and bin/curl_resume, with a fake curl that serves a saved ENA reply (#140).
set -euo pipefail
here="$(cd "$(dirname "$0")/.." && pwd)"
tmp=$(mktemp -d); trap 'rm -rf "$tmp"' EXIT
mkdir "$tmp/bin"
cat > "$tmp/bin/curl" <<'C'
#!/usr/bin/env bash
resume=; while [ $# -gt 1 ]; do [ "$1" = -o ] && out=$2; [ "$1" = -C ] && resume=1; shift; done
case $1 in
    *filereport*) cat "$REPLY_FILE" ;;
    https://*_2.fastq.gz)
        [ -z "${FAIL_2:-}" ] || { printf t > "$out"; exit "$FAIL_2"; }
        # The first try is cut off after one byte; a resumed one gets the rest.
        if [ -s "$out" ] && [ -n "$resume" ]; then printf wo >> "$out"; else printf t > "$out"; exit 18; fi ;;
    https://*) printf one > "$out" ;;
esac
C
chmod +x "$tmp/bin/curl"
export PATH="$tmp/bin:$here/bin:$PATH" REPLY_FILE="$tmp/reply" CURL_RESUME_WAIT=0
one=$(printf one | md5sum | cut -d' ' -f1); two=$(printf two | md5sum | cut -d' ' -f1)
header=$'run_accession\tfastq_ftp\tfastq_md5'
urls='ftp.x/SRR1_1.fastq.gz;ftp.x/SRR1_2.fastq.gz'
fails() { # <name>: fetch_ena must fail and leave nothing
    if fetch_ena SRR1 > /dev/null 2>&1; then echo "FAIL $1: exit 0"; exit 1; fi
    [ -z "$(ls -A)" ] || { echo "FAIL $1: left $(ls -A)"; exit 1; }
    echo "ok $1"
}
mkdir "$tmp/work"; cd "$tmp/work"

printf '%s\nSRR1\t%s\t%s\n' "$header" "$urls" "$one;$two" > "$REPLY_FILE"
FAIL_2=18 fails "download never completes"
FAIL_2=22 fails "file missing at ENA"
fetch_ena SRR1 > /dev/null
# shellcheck disable=SC2012
[ "$(ls -A | tr '\n' ' ')" = "SRR1_1.fastq.gz SRR1_2.fastq.gz " ] || { echo "FAIL good reply: $(ls -A)"; exit 1; }
rm ./*; echo "ok good reply, resuming a dropped transfer"
printf '%s\nSRR1\t%s\t%s\n' "$header" "$urls" "$one;$one" > "$REPLY_FILE"; fails "wrong md5"
printf '%s\nSRR1\t\t\n' "$header" > "$REPLY_FILE"; fails "no FASTQ at ENA"
printf '%s\n' "$header" > "$REPLY_FILE"; fails "run unknown to ENA"
