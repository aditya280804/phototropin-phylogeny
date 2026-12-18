#!/usr/bin/env bash
# ============================================================
# phylo_pipeline.sh
# UniProt accessions (+ optional extra FASTA)
#   -> fetch -> clean headers -> MAFFT L-INS-i -> trimAl -> IQ-TREE 3
#
# Usage:
#   conda activate phylo
#   Codes/phylo_pipeline.sh -a accessions.txt [-f extra.fasta] [-o outdir] [-t threads] [-b bootstraps]
# ============================================================
set -euo pipefail

usage() {
  cat <<EOF
Usage: $(basename "$0") -a accessions.txt [-f extra.fasta] [-o outdir] [-t threads] [-b bootstraps]

  -a  text file, one UniProt accession per line (blank lines and # comments ignored)
  -f  extra FASTA appended after the UniProt sequences (e.g. Phytozome sequences)
  -o  output directory      (default: Results/phylo_<name>_<YYYY-MM-DD>)
  -t  threads               (default: AUTO)
  -b  ultrafast bootstraps  (default: 1000, IQ-TREE minimum is 1000)

At least one of -a / -f is required. Run 'conda activate phylo' first.
EOF
  exit 1
}
die() { echo "ERROR: $*" >&2; exit 1; }
log() { printf '\n==> %s\n' "$*"; }

# Turn one FASTA header (without the leading '>') into a short, tree-safe label.
#   in : "sp|O48963|PHOT1_ARATH Phototropin-1 OS=Arabidopsis thaliana OX=3702 GN=PHOT1 PE=1 SV=1"
#   in : "Phytozome|Phytozome|D.Salina"
#   out: a single word with none of:  space | ( ) , : ; [ ] ' "
#   out: "At_PHOT1"  (UniProt, species initials + gene name)
#        "PHOT1_ARATH" (UniProt entry with no GN= field)
#        "D.Salina"  (anything else: last |-separated field, cut at first space)
clean_header() {
  local header="$1" label=""
  if [[ $header =~ ^(sp|tr)\|([^|]+)\|([^ ]+) ]]; then
    label="${BASH_REMATCH[3]}"                          # fallback: PHOT1_ARATH
    if [[ $header =~ OS=([A-Z])[a-z]*\ ([a-z]) ]]; then
      local species="${BASH_REMATCH[1]}${BASH_REMATCH[2]}"   # "At"
      if [[ $header =~ GN=([^ ]+) ]]; then
        label="${species}_${BASH_REMATCH[1]}"           # "At_PHOT1"
      fi
    fi
  else
    label="${header##*|}"                               # last |-field
    label="${label%% *}"                                # cut at first space
  fi
  echo "${label//[^A-Za-z0-9_.-]/_}"                    # any leftover unsafe char -> _
}

# Length of the first sequence in a FASTA file (= alignment length for an MSA)
aln_len() {
  awk '/^>/ { if (n++) exit; next } { gsub(/[ \t\r]/, ""); len += length($0) } END { print len + 0 }' "$1"
}

# ---------- 0. Arguments and setup ----------
ACC_FILE=""; EXTRA_FASTA=""; OUT=""; THREADS="AUTO"; BOOT=1000
while getopts "a:f:o:t:b:h" opt; do
  case $opt in
    a) ACC_FILE=$OPTARG ;;
    f) EXTRA_FASTA=$OPTARG ;;
    o) OUT=$OPTARG ;;
    t) THREADS=$OPTARG ;;
    b) BOOT=$OPTARG ;;
    *) usage ;;
  esac
done
if [[ -z $ACC_FILE && -z $EXTRA_FASTA ]]; then usage; fi
if [[ -n $ACC_FILE && ! -f $ACC_FILE ]]; then die "accession file not found: $ACC_FILE"; fi
if [[ -n $EXTRA_FASTA && ! -f $EXTRA_FASTA ]]; then die "FASTA file not found: $EXTRA_FASTA"; fi

for tool in curl mafft trimal iqtree3; do
  command -v "$tool" >/dev/null || die "'$tool' not found on PATH - run 'conda activate phylo' first"
done

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
PROJECT_DIR="$(dirname "$SCRIPT_DIR")"
NAME="$(basename "${ACC_FILE:-$EXTRA_FASTA}")"; NAME="${NAME%.*}"
OUT="${OUT:-$PROJECT_DIR/Results/phylo_${NAME}_$(date +%F)}"
mkdir -p "$OUT"
exec > >(tee "$OUT/pipeline.log") 2>&1     # keep a copy of everything printed

# MAFFT wants a number (-1 = auto); IQ-TREE accepts AUTO directly
if [[ $THREADS == AUTO ]]; then MAFFT_THREADS=-1; else MAFFT_THREADS=$THREADS; fi

echo "Output directory: $OUT"

# ---------- 1. Fetch sequences ----------
RAW="$OUT/01_raw.fasta"
: > "$RAW"
if [[ -n $ACC_FILE ]]; then
  log "Fetching sequences from UniProt"
  while IFS= read -r line || [[ -n $line ]]; do
    acc="${line%%#*}"              # drop comments
    acc="${acc//[[:space:]]/}"     # drop spaces / Windows \r
    [[ -z $acc ]] && continue
    printf '  %-12s' "$acc"
    seq="$(curl -sfL --retry 2 "https://rest.uniprot.org/uniprotkb/${acc}.fasta")" \
      || die "could not fetch '$acc' from UniProt (typo or obsolete accession?)"
    [[ $seq == '>'* ]] || die "UniProt returned no sequence for '$acc'"
    printf '%s\n' "$seq" >> "$RAW"
    echo "ok"
  done < "$ACC_FILE"
fi
if [[ -n $EXTRA_FASTA ]]; then
  log "Appending $EXTRA_FASTA"
  tr -d '\r' < "$EXTRA_FASTA" | sed -e '$a\' >> "$RAW"
fi

# ---------- 2. Clean headers ----------
log "Cleaning headers"
INPUT="$OUT/02_input.fasta"
while IFS= read -r line; do
  if [[ $line == '>'* ]]; then
    echo ">$(clean_header "${line#>}")"
  elif [[ -n $line ]]; then
    echo "$line"
  fi
done < "$RAW" > "$INPUT"

NAMES="$(grep '^>' "$INPUT" | cut -c2-)"
NSEQ="$(grep -c '^>' "$INPUT")"
(( NSEQ >= 4 )) || die "need at least 4 sequences for a tree, got $NSEQ"
if grep -qx '' <<< "$NAMES"; then die "clean_header produced an empty name"; fi
DUPS="$(sort <<< "$NAMES" | uniq -d)"
[[ -z $DUPS ]] || die "duplicate names after cleaning (IQ-TREE rejects these):"$'\n'"$DUPS"
BAD="$(grep -E "[][[:space:]|(),:;'\"]" <<< "$NAMES" || true)"
[[ -z $BAD ]] || die "names contain characters that break tree files:"$'\n'"$BAD"
echo "$NAMES" | sed 's/^/  /'

# ---------- 3. Align (MAFFT) ----------
ALIGNED="$OUT/03_aligned.fasta"
if (( NSEQ > 200 )); then
  MAFFT_MODE=(--auto)
  log "Aligning $NSEQ sequences with MAFFT --auto (too many for L-INS-i)"
else
  MAFFT_MODE=(--localpair --maxiterate 1000)
  log "Aligning $NSEQ sequences with MAFFT L-INS-i"
fi
mafft "${MAFFT_MODE[@]}" --thread "$MAFFT_THREADS" "$INPUT" > "$ALIGNED" 2> "$OUT/03_mafft.log" \
  || die "MAFFT failed - see $OUT/03_mafft.log"

# ---------- 4. Trim (trimAl) ----------
log "Trimming with trimAl -automated1"
TRIMMED="$OUT/04_trimmed.fasta"
trimal -in "$ALIGNED" -out "$TRIMMED" -fasta -automated1 -htmlout "$OUT/04_trim_report.html"
LEN_ALN="$(aln_len "$ALIGNED")"
LEN_TRIM="$(aln_len "$TRIMMED")"
echo "  columns: $LEN_ALN -> $LEN_TRIM"
if (( LEN_TRIM * 2 < LEN_ALN )); then
  echo "  WARNING: trimming removed more than half the columns - check 04_trim_report.html"
  echo "           for a badly aligned / non-homologous sequence."
fi

# ---------- 5. Tree (IQ-TREE 3) ----------
log "Building ML tree with IQ-TREE (ModelFinder + $BOOT ultrafast bootstraps + SH-aLRT)"
iqtree3 -s "$TRIMMED" -m MFP -B "$BOOT" -alrt 1000 -T "$THREADS" \
  --prefix "$OUT/05_tree" --seed 12345 -redo -quiet \
  || die "IQ-TREE failed - see $OUT/05_tree.log"

# ---------- 6. Summary ----------
MODEL="$(grep -m1 'Best-fit model according to' "$OUT/05_tree.iqtree" | sed 's/.*: //')"
log "Done"
cat <<EOF
  Sequences         : $NSEQ
  Alignment length  : $LEN_ALN (trimmed: $LEN_TRIM)
  Best-fit model    : ${MODEL:-see 05_tree.iqtree}
  Tree (Newick)     : $OUT/05_tree.treefile
  Support labels    : SH-aLRT / UFBoot  (trust a branch if >= 80 / >= 95)

Your checks:
  [ ] open 04_trim_report.html - any sequence that is mostly gaps or misaligned?
  [ ] open 05_tree.treefile in iTOL or FigTree and root it on your outgroup
EOF
