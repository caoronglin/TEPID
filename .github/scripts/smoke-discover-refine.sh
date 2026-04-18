#!/usr/bin/env bash

set -euo pipefail

CHECK_CLI_HELP=false
ARTIFACT_DIR=""

while (($#)); do
  case "$1" in
    --check-cli-help)
      CHECK_CLI_HELP=true
      ;;
    --artifact-dir)
      shift
      if (($# == 0)); then
        echo "missing value for --artifact-dir" >&2
        exit 1
      fi
      ARTIFACT_DIR=$1
      ;;
    *)
      echo "unknown argument: $1" >&2
      exit 1
      ;;
  esac
  shift
done

if [[ "$CHECK_CLI_HELP" == "true" ]]; then
  tepid-discover --help
  tepid-refine --help
  tepid-map -h
  tepid-map-se -h
fi

tmpdir=$(mktemp -d)
trap 'rm -rf "$tmpdir"' EXIT

cp tests/conc.bam "$tmpdir/conc.bam"
cp tests/conc.bam.bai "$tmpdir/conc.bam.bai"
cp tests/split.bam "$tmpdir/split.bam"
cp Annotation/Arabidopsis/TAIR9_TE.bed.gz "$tmpdir/te.bed.gz"

cat <<'EOF' > "$tmpdir/all_samples.txt"
run
other
EOF

cat <<'EOF' > "$tmpdir/merged_insertions.bed"
chr5	7608484	7608542	AT4TE57000	other
EOF

cat <<'EOF' > "$tmpdir/merged_deletions.bed"
chr3	9808122	9809189	+	AT3TE40820	other
EOF

pushd "$tmpdir" >/dev/null
tepid-discover -n run -c conc.bam -s split.bam -t te.bed.gz -k
test -s insertions_run.bed
test -s deletions_run.bed

tepid-refine -n run -c conc.bam -s split.bam -t te.bed.gz -a all_samples.txt -i merged_insertions.bed -d merged_deletions.bed -k
test -f second_pass_insertion_run.bed
test -f second_pass_deletion_run.bed

if [[ -n "$ARTIFACT_DIR" ]]; then
  mkdir -p "$ARTIFACT_DIR"
  for file in \
    insertions_run.bed \
    deletions_run.bed \
    insertion_reads_run.txt \
    deletion_reads_run.txt \
    tepid_discover_log_run.txt \
    second_pass_insertion_run.bed \
    second_pass_deletion_run.bed \
    second_pass_insertions_ambiguous_run.bed \
    second_pass_deletions_ambiguous_run.bed \
    tepid_refine_log_run.txt; do
    if [[ -f "$file" ]]; then
      cp "$file" "$ARTIFACT_DIR/"
    fi
  done
fi

popd >/dev/null
