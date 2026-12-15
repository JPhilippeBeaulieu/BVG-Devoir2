#!/usr/bin/env bash
set -Eeuo pipefail

# ==================================================
# Pipeline GBS autonome : lectures simples vers VCF
# ==================================================
# Sans arguments, détecter un seul fichier de chaque type dans data/.
# Avec des arguments, les chemins sont relatifs au répertoire de lancement.

SCRIPT_DIR=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$SCRIPT_DIR/.." && pwd)
DATA_DIR="$ROOT/data"
RESULTS_DIR="$ROOT/results"
LOG_DIR="$ROOT/log"
# Complément local facultatif. Une installation dans le PATH suffit.
export PATH="$ROOT/.outils/bin:$PATH"
export LC_NUMERIC=C

ADAPTATEUR=AGATCGGAA
CPU=4
PHRED=20
LONGUEUR_MIN=50
PLOIDIE=2

usage() {
    echo "Sans argument : détecte un FASTQ, une table TXT/TSV et un FASTA uniques dans data/."
    echo "Usage : bash pipeline_gbs.sh LECTURES TABLE_BARCODES REFERENCE SORTIE [ADAPTATEUR [CPU [PHRED [LONGUEUR_MIN [PLOIDIE]]]]]"
    echo "Encodage : PHRED_BASE=33 ou 64. En mode auto, préciser la base si elle est ambiguë."
    echo "Annotation seule : bash pipeline_gbs.sh --annoter SORTIE GFF3"
    echo "Rapport seul : bash pipeline_gbs.sh --rapport [SORTIE [JOURNAL]]"
    echo "Si results contient déjà une analyse, la suivante va dans un sous-dossier daté."
    echo "Bonus : définir ANNOTATION_GFF3 avec le chemin du GFF3 compatible (.gz accepté)."
    echo "Table sans en-tête : BARCODE chemin/echantillon.fastq (un échantillon par ligne)."
    echo "Valeurs par défaut : adaptateur $ADAPTATEUR, $CPU fils, Phred $PHRED, longueur minimale $LONGUEUR_MIN, ploïdie $PLOIDIE."
}

fail() { echo "Erreur : $*" >&2; exit 1; }

# Les fichiers ZIP FastQC et les rapports flagstat alimentent MultiQC.
rapport() (
    cd "$1"
    command -v multiqc >/dev/null || fail "MultiQC est introuvable."
    [[ -s "$2" && -d fastqc_pre_trim && -d fastqc_post_trim && -d alignment ]] ||
        fail "Journal ou dossiers de contrôle absents."
    mkdir -p qc
    awk '
        /^Total FastQ records:/ {total=$NF}
        /^FastQ records with no barcode match:/ {unknown=$NF; found=1}
        END {
            if (!total || !found || unknown>total) exit 1
            print "# id: sabre_gbs"
            print "# section_name: Démultiplexage avec Sabre"
            print "# plot_type: table"
            print "Lot\tTotal\tAttribuées\tNon attribuées\tNon attribuées (%)"
            printf "GBS\t%d\t%d\t%d\t%.2f\n",total,total-unknown,unknown,100*unknown/total
        }
    ' "$2" >qc/sabre_mqc.tsv
    multiqc --force --no-version-check --outdir . --filename multiqc_report.html \
        --title "Devoir 2 — Qualité des données GBS" \
        fastqc_pre_trim fastqc_post_trim alignment/*.flagstat.txt qc/sabre_mqc.tsv
    local data=multiqc_report_data
    [[ -d "$data" ]] || data=multiqc_data
    [[ -s multiqc_report.html && -s "$data/multiqc_fastqc.txt" &&
       -s "$data/multiqc_samtools_flagstat.txt" && -s "$data/multiqc_sabre_gbs.txt" ]] ||
        fail "Rapport MultiQC incomplet."
    printf 'Rapport : %s/multiqc_report.html\n' "$PWD"
)

# Le même traitement fonctionne sur le VCF existant ou en fin de pipeline.
annoter() {
    step "Annotation fonctionnelle avec SnpEff"
    data_dir="$PWD/snpeff/data"
    config="$PWD/snpeff/snpEff.config"
    mkdir -p "$data_dir/devoir2" "$data_dir/genomes"
    ln -sf "../../../$reference" "$data_dir/genomes/devoir2.fa"
    printf 'data.dir = ./data\ndevoir2.genome : Reference du devoir 2\n' >"$config"
    genes="$data_dir/devoir2/genes.gff"
    if [[ "$annotation" == *.gz ]]; then
        gzip -dc "$annotation" >"$genes"
    else
        cp "$annotation" "$genes"
    fi

    # Vérifier les identifiants et coordonnées du GFF3 contre le FASTA.
    awk -F '\t' '
        NR == FNR { length_by_seq[$1] = $2; next }
        /^##FASTA/ { exit }
        /^#/ || /^[[:space:]]*$/ { next }
        NF != 9 || !($1 in length_by_seq) || $4 !~ /^[0-9]+$/ ||
        $5 !~ /^[0-9]+$/ || $4 < 1 || $5 < $4 || $5 > length_by_seq[$1] {
            print "GFF3 incompatible ou invalide à la ligne " FNR " (" $1 ")" > "/dev/stderr"
            failed = 1
            exit 1
        }
        $3 == "CDS" { cds++ }
        END {
            if (!failed && !cds) {
                print "Aucune séquence codante (CDS) dans le GFF3." > "/dev/stderr"
                exit 1
            }
        }
    ' "$reference.fai" "$genes"

    # Le GFF3 seul ne fournit pas de fichiers CDS/protéines de validation.
    snpEff -Xmx6g build -c "$config" -dataDir "$data_dir" -gff3 \
        -noCheckCds -noCheckProtein devoir2
    snpEff -Xmx6g ann -c "$config" -dataDir "$data_dir" -noDownload \
        -s snpeff.html devoir2 variants.vcf >variants.annotated.partial.vcf
    bcftools view -h variants.annotated.partial.vcf >snpeff/vcf-header.txt
    awk '/^##INFO=<ID=ANN,/ { present=1 } END { exit !present }' snpeff/vcf-header.txt
    bcftools stats variants.annotated.partial.vcf >variants.annotated.stats.txt
    # Comparer chaque ligne au VCF d’origine et compter un seul impact par site.
    python3 - variants.annotated.partial.vcf <<'PYANN'
from itertools import zip_longest
from collections import Counter
from pathlib import Path
import sys
def rows(file):
    with open(file) as f:
        for line in f:
            if not line.startswith("##"): yield line.rstrip("\n").split("\t")
levels=['HIGH','MODERATE','LOW','MODIFIER','NON_CLASSE']
counts=Counter()
effects=Counter()
flags=Counter()
n=0
with open("annotation_variants.tsv","w") as out:
    print("chromosome","position","ref","alt","impact_max","effets_max","genes_max","transcrits_max","alertes",sep="\t",file=out)
    for old,new in zip_longest(rows("variants.vcf"),rows(sys.argv[1])):
        if not old or not new or old[:7]!=new[:7] or old[8:]!=new[8:]:
            sys.exit(f"Enregistrements ou génotypes différents au site {n+1}")
        if old[0]=="#CHROM": continue
        ann=[v[4:] for v in new[7].split(";") if v.startswith("ANN=")]
        if not ann: sys.exit(f"ANN absent au site {n+1}")
        entries=[x.split("|") for x in ann[0].split(",")]
        alerts={x[-1] for x in entries if x[-1]}
        flags.update(alerts)
        valid=[x for x in entries if x[2] in levels and "ERROR_" not in x[-1]]
        impact=min((x[2] for x in valid),key=levels.index,default="NON_CLASSE")
        top=[x for x in valid if x[2]==impact]
        def field(i): return ",".join(sorted({x[i] for x in top if x[i]})) or "."
        effects.update({x[1] for x in top})
        counts[impact]+=1
        n+=1
        print(new[0],new[1],new[3],new[4],impact,field(1),field(3),field(6),",".join(sorted(alerts)) or ".",sep="\t",file=out)
if not n: sys.exit("VCF sans variants")
with open("annotation_impacts.tsv","w") as out:
    print("impact_max","sites","pourcentage",sep="\t",file=out)
    for k in levels: print(k,counts[k],round(100*counts[k]/n,2),sep="\t",file=out)
print("Sites vérifiés",n,counts,"Effets",effects,"Alertes",flags)
PYANN
    mv variants.annotated.partial.vcf variants.annotated.vcf
    printf 'VCF annoté : %s/variants.annotated.vcf\n' "$out" >&3
}

if [[ ${1:-} == --annoter ]]; then
    [[ $# == 3 ]] || fail "Usage : --annoter SORTIE GFF3"
    out=$(cd "$2" && pwd)
    annotation=$(cd "$(dirname "$3")" && pwd)/$(basename "$3")
    [[ -s "$annotation" ]] || fail "GFF3 absent ou vide."
    mkdir -p "$LOG_DIR"
    cd "$out"
    reference=reference/reference.fa
    [[ -s variants.vcf && -s "$reference" && -s "$reference.fai" ]] || fail "VCF ou référence indexée absent."
    [[ ! -e variants.annotated.vcf ]] || fail "VCF annoté déjà présent."
    exec 3>&2
    exec >>"$LOG_DIR/annotation.log" 2>&1
    step() { echo "$(date) — $1"; }
    trap 'echo "Échec de l’annotation. Consulter log/annotation.log" >&3' ERR
    echo "$(date) — $annotation"
    command -v snpEff
    command -v bcftools
    command -v python3
    snpEff -version
    set -x
    annoter
    set +x
    echo "$(date) — Annotation terminée"
    exit 0
fi
if [[ ${1:-} == --rapport ]]; then
    mkdir -p "$LOG_DIR"
    dossier=${2:-$RESULTS_DIR}
    journal=${3:-$LOG_DIR/pipeline.log}
    if [[ $# -lt 3 && -f "$dossier/journal.log" ]]; then journal="$dossier/journal.log"; fi
    [[ "$journal" == /* ]] || journal="$PWD/$journal"
    echo "Journal MultiQC : $LOG_DIR/multiqc.log"
    rapport "$dossier" "$journal" 2>>"$LOG_DIR/multiqc.log"
    exit 0
fi
if [[ ${1:-} == --help || ${1:-} == -h ]]; then usage; exit 0; fi
if (( $# == 0 )); then
    shopt -s nullglob
    fq=("$DATA_DIR"/*.{fq,fastq}{,.gz})
    tables=("$DATA_DIR"/*.{txt,tsv})
    refs=("$DATA_DIR"/*.{fa,fasta,fna}{,.gz})
    shopt -u nullglob
    (( ${#fq[@]} == 1 && ${#tables[@]} == 1 && ${#refs[@]} == 1 )) ||
        fail "Entrées absentes ou ambiguës dans data/. Indiquer les quatre chemins (voir --help)."
    set -- "${fq[0]}" "${tables[0]}" "${refs[0]}" "$RESULTS_DIR"
elif (( $# < 4 || $# > 9 )); then
    usage >&2
    exit 2
fi

# Résoudre les chemins des entrées avant de changer de répertoire.
absolute() {
    case "$1" in
        /*) printf '%s\n' "$1" ;;
        *) printf '%s/%s\n' "$PWD" "$1" ;;
    esac
}

reads=$(absolute "$1")
barcode_table=$(absolute "$2")
reference_input=$(absolute "$3")
out=$(absolute "$4")
adapter=${5:-$ADAPTATEUR}
cpu=${6:-$CPU}
quality=${7:-$PHRED}
min_length=${8:-$LONGUEUR_MIN}
ploidy=${9:-$PLOIDIE}

mkdir -p "$LOG_DIR" "$out"
if [[ -n "${ANNOTATION_GFF3:-}" ]]; then ANNOTATION_GFF3=$(absolute "$ANNOTATION_GFF3"); fi
if [[ -n "${INDEX_BWA:-}" ]]; then INDEX_BWA=$(absolute "$INDEX_BWA"); fi
run="GBS_$(date +%Y%m%d_%H%M%S)_$$"
if [[ -n "$(ls -A "$out" | grep -v '^\.DS_Store$' || true)" ]]; then
    out="$out/$run"
    mkdir "$out"
fi
journal="$LOG_DIR/pipeline.log"
[[ ! -e "$journal" ]] || journal="$LOG_DIR/$run.log"
cd "$out"
exec 3>&2
printf 'Sortie : %s\nJournal : %s\n' "$out" "$journal" >&3
exec >"$journal" 2>&1
stage=initialisation
horodate() { date '+%Y-%m-%d %H:%M:%S %Z'; }
step() {
    stage=$1
    printf '\n[%s] %s\n' "$(horodate)" "$stage"
    printf '%s\n' "$stage" >&3
}
fin() {
    local rc=$?
    set +x
    if (( rc != 0 )); then
        printf '[%s] ÉCHEC (%s) — %s. Vérifier la dernière commande et le guide de dépannage du README.\n' "$(horodate)" "$rc" "$stage"
        printf 'Échec (%s) — %s. Voir %s\n' "$rc" "$stage" "$journal" >&3
    else
        printf '[%s] SUCCÈS — durée totale %s s\n' "$(horodate)" "$SECONDS"
    fi
}
trap fin EXIT
ln "$journal" journal.log || ln -s "$journal" journal.log
step "Vérification des entrées et des logiciels"
printf 'Sortie : %s\n' "$out"
# Journaliser les commandes développées sans enregistrer le contenu des lectures.
PS4='+ ligne ${LINENO} | '
set -x

[[ "$cpu" =~ ^[1-9][0-9]*$ && "$quality" =~ ^[0-9]+$ &&
   "$min_length" =~ ^[1-9][0-9]*$ && "$ploidy" =~ ^[12]$ ]] ||
    fail "CPU et longueur doivent être positifs, Phred entier, ploïdie 1 ou 2."

# Sur un serveur HPC, charger les modules si la commande est disponible.
tools=(python3 sabre fastqc cutadapt bwa samtools bcftools multiqc)
annotation=
if [[ -n "${ANNOTATION_GFF3:-}" ]]; then
    annotation="$ANNOTATION_GFF3"
    [[ -f "$annotation" && -r "$annotation" && -s "$annotation" ]] ||
        fail "Annotation GFF3 manquante, vide ou illisible : $annotation"
    tools+=(snpEff)
fi
for tool in "${tools[@]}"; do
    if ! command -v "$tool" >/dev/null && command -v module >/dev/null; then
        module load "$tool" || fail "Chargement du module $tool impossible."
    fi
    command -v "$tool" >/dev/null || fail "$tool est introuvable dans le PATH."
done
for input in "$reads" "$barcode_table" "$reference_input"; do
    [[ -f "$input" && -r "$input" && -s "$input" ]] || fail "Entrée manquante, vide ou illisible : $input"
done

mkdir fastqc_pre_trim fastqc_post_trim demultiplexed trimmed_reads alignment reference
printf 'FASTQ : %s\nTable : %s\nRéférence : %s\n' "$reads" "$barcode_table" "$reference_input"
printf 'Adaptateur=%s | CPU=%s | Phred=%s | Longueur minimale=%s | Ploïdie=%s\n' \
    "$adapter" "$cpu" "$quality" "$min_length" "$ploidy"

# 1. Préparer la table utilisée par Sabre et la liste des échantillons.
# Seul le nom du fichier d’origine sert à nommer l’échantillon.
step "Validation de la table de barcodes"
awk '
function reject(message) {
    printf "Table de barcodes, ligne %d : %s\n", NR, message > "/dev/stderr"
    exit 1
}
{ sub(/\r$/, "") }
/^[[:space:]]*($|#)/ { next }
{
    barcode = toupper($1)
    if (NF != 2 || barcode !~ /^[ACGT]+$/)
        reject("format attendu : BARCODE fichier.fastq")
    sample = $2
    sub(/^.*\//, "", sample)
    if (!sub(/\.(fastq|fq)(\.gz)?$/, "", sample) || sample !~ /^[A-Za-z0-9][A-Za-z0-9_.-]*$/)
        reject("nom de fichier FASTQ invalide")
    if (seen_barcode[barcode]++ || seen_sample[sample]++)
        reject("barcode ou nom d’échantillon en double")
    printf "%s\t%s\n", barcode, sample
}
' "$barcode_table" >samples.tsv
if [[ ! -s samples.tsv ]]; then
    echo "Table sans échantillons."
    false
fi
awk '{printf "%s\tdemultiplexed/%s.fastq\n", $1, $2}' samples.tsv >sabre_barcodes.tsv

# 2. Contrôler les lectures brutes et démultiplexer par correspondance exacte.
# Normaliser avant FastQC et BWA pour que tous les outils lisent les mêmes scores.
step "Contrôle des scores FASTQ et normalisation en Phred+33"
mkdir -p qc
base=${PHRED_BASE:-auto}
normalise="qc/$(basename "${reads%.gz}")"
python3 - "$reads" "$base" "$normalise" <<'PYQC'
import gzip, sys
from pathlib import Path

source, choix, cible = sys.argv[1:]
if choix not in ("auto", "33", "64"):
    sys.exit("PHRED_BASE doit être auto, 33 ou 64.")
def lectures():
    ouvrir = gzip.open if source.endswith(".gz") else open
    with ouvrir(source, "rb") as f:
        for i, titre in enumerate(f, 1):
            seq, sep, q = (f.readline().rstrip(b"\r\n") for _ in range(3))
            if not (titre.startswith(b"@") and sep.startswith(b"+") and seq and len(seq)==len(q)):
                sys.exit(f"FASTQ invalide à la lecture {i}. Vérifier les quatre lignes.")
            yield titre.rstrip(b"\r\n"), seq, sep, q
lo, hi, n = 127, 0, 0
for *_, q in lectures():
    lo, hi, n = min(lo,min(q)), max(hi,max(q)), n+1
print(f"{n} lectures, codes ASCII de {lo} à {hi}.")
if not n or lo<33 or hi>126:
    sys.exit("FASTQ vide ou scores hors plage.")
if choix=="auto" and lo>=64:
    sys.exit("Encodage ambigu. Préciser PHRED_BASE=33 ou PHRED_BASE=64 selon la provenance.")
base = 33 if choix=="auto" else int(choix)
if lo<base:
    sys.exit("Encodage incompatible avec les scores observés.")
print(f"Entrée Phred+{base}, Q{lo-base} à Q{hi-base}. Sortie Phred+33.")
Path("qc/encodage.tsv").write_text(f"lectures\tascii_min\tascii_max\tbase_entree\tbase_sortie\n{n}\t{lo}\t{hi}\t{base}\t33\n")
if base==64:
    table = bytes.maketrans(bytes(range(64,127)),bytes(range(33,96)))
    with open(cible,"xb") as out:
        for titre,seq,sep,q in lectures():
            out.write(b"\n".join((titre,seq,sep,q.translate(table)))+b"\n")
PYQC
if [[ "$base" == 64 ]]; then reads="$normalise"; fi
step "FastQC des lectures brutes"
fastqc --outdir fastqc_pre_trim "$reads"
cp fastqc_pre_trim/*_fastqc.html .
step "Démultiplexage avec Sabre"
sabre se -f "$reads" -b sabre_barcodes.tsv -u unknown.fastq
awk 'END {printf "Lectures non attribuées : %d. Vérifier la couverture de la table et l’orientation des codes.\n",NR/4}' unknown.fastq

# 3. Préparer une copie indexée du FASTA dans le dossier de sortie.
step "Indexation de la référence"
reference=reference/reference.fa
if [[ "$reference_input" == *.gz ]]; then
    gzip -dc "$reference_input" >"$reference"
else
    cp "$reference_input" "$reference"
fi
# Un index local peut être réutilisé uniquement si le FASTA est identique.
if [[ -n "${INDEX_BWA:-}" ]]; then
    cmp -s "$INDEX_BWA" "$reference" || fail "FASTA de l’index différent de la référence."
    for ext in amb ann bwt pac sa; do
        [[ -s "$INDEX_BWA.$ext" ]] || fail "Index incomplet : $ext"
        cp "$INDEX_BWA.$ext" "$reference.$ext"
    done
else
    bwa index "$reference"
fi
samtools faidx "$reference"

# 4. Découper, contrôler et aligner les lectures de chaque échantillon.
bam_list=alignment/bams.txt
: >"$bam_list"
printf 'echantillon\tstatut\n' >echantillons.tsv
while IFS=$'\t' read -r _ sample <&4; do
    raw="demultiplexed/$sample.fastq"
    trimmed="trimmed_reads/$sample.fastq"
    bam="alignment/$sample.sorted.bam"

    step "$sample — retrait de l’adaptateur, filtrage et contrôle FastQC"
    if [[ ! -s "$raw" ]]; then
        printf '%s\taucune_lecture_attribuee\n' "$sample" >>echantillons.tsv
        echo "AVERTISSEMENT — $sample exclu. Voir echantillons.tsv."
        continue
    fi
    cutadapt --quality-base=33 -j "$cpu" -a "$adapter" -q "$quality" -m "$min_length" -o "$trimmed" "$raw"
    if [[ ! -s "$trimmed" ]]; then
        printf '%s\taucune_lecture_apres_decoupage\n' "$sample" >>echantillons.tsv
        echo "AVERTISSEMENT — $sample exclu. Voir echantillons.tsv."
        continue
    fi
    fastqc --outdir fastqc_post_trim "$trimmed"
    step "$sample — alignement BWA, tri, contrôle et indexation du BAM"
    read_group="@RG\tID:$sample\tSM:$sample"
    bwa mem -t "$cpu" -R "$read_group" "$reference" "$trimmed" |
        samtools sort -o "$bam" -
    samtools quickcheck -v "$bam"
    samtools index -c "$bam"
    samtools flagstat "$bam" >"alignment/$sample.flagstat.txt"
    mapped=$(samtools view -c -F 2308 "$bam")
    if [[ "$mapped" == 0 ]]; then
        printf '%s\taucun_alignement_primaire\n' "$sample" >>echantillons.tsv
        echo "AVERTISSEMENT — $sample exclu. Voir echantillons.tsv."
        continue
    fi
    printf '%s\n' "$bam" >>"$bam_list"
    printf '%s\tinclus\n' "$sample" >>echantillons.tsv
done 4<samples.tsv </dev/null

# Rapport commun après découpage. Seul FastQC utilise la copie regroupée.
if [[ -s "$bam_list" ]]; then
    step "FastQC global après découpage"
    (
        tmp_qc=$(mktemp -d "$PWD/.fastqc.XXXXXX")
        trap 'rm -f "$tmp_qc/trimmed.fastq"; rmdir "$tmp_qc"' EXIT
        cat trimmed_reads/*.fastq >"$tmp_qc/trimmed.fastq"
        fastqc --outdir . "$tmp_qc/trimmed.fastq"
        test -s trimmed_fastqc.html
    )
fi

# 5. Appeler conjointement les SNP et indels. Publier le VCF après lecture de contrôle.
step "Appel de variants multi-échantillons"
if [[ ! -s "$bam_list" ]]; then
    echo "Aucun échantillon exploitable. Voir echantillons.tsv."
    false
fi
printf '*\t*\t*\tM\t%s\n*\t*\t*\tF\t%s\n' "$ploidy" "$ploidy" >reference/ploidie.tsv
bcftools mpileup -Ou -f "$reference" -b "$bam_list" |
    bcftools call -mv --ploidy-file reference/ploidie.tsv -Ov -o variants.partial.vcf
bcftools stats variants.partial.vcf >variants.stats.txt
mv variants.partial.vcf variants.vcf

# 6. Annoter le VCF avec le GFF3 correspondant à la référence.
if [[ -n "$annotation" ]]; then
    annoter
fi
step "Rapport global MultiQC"
rapport "$out" "$journal"
set +x
step "Bilan de l’analyse"
awk -F '\t' 'NR>1 {n++; if ($2=="inclus") ok++} END {print "Échantillons inclus :",ok+0,"sur",n}' echantillons.tsv
cat qc/sabre_mqc.tsv
grep '^SN' variants.stats.txt
printf 'Rapport : %s/multiqc_report.html\n' "$out" >&3
printf 'VCF : %s/variants.vcf\nJournal : %s\n' "$out" "$journal" >&3
