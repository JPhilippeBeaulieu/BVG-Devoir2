# 🌱 Appel de variants chez le soja

**BVG-7003 · Devoir 2 — Génotypage par séquençage chez *Glycine max***

Le [script Bash](codes/pipeline_gbs.sh) transforme un lot de lectures FASTQ en un fichier VCF commun aux échantillons. Sabre sépare les lectures par code-barres. FastQC et Cutadapt contrôlent leur qualité et retirent les adaptateurs. BWA et SAMtools produisent les alignements triés et indexés. BCFtools détecte les variants et MultiQC regroupe les contrôles dans un rapport HTML.

**Résultat principal — 6 023 variants chez 48 échantillons**, dont 4 946 SNP et 1 077 indels. L’analyse repose sur l’hypothèse Phred+64. L’encodage d’origine reste à confirmer avant toute interprétation biologique définitive.

[Wiki et journal de bord](WIKI.md) · [Rapport SnpEff](results/snpeff.html) · [VCF annoté](results/variants.annotated.vcf) · [Rapport MultiQC](results/multiqc_report.html) · [Fichier VCF](results/variants.vcf) · [Statistiques](results/variants.stats.txt) · [Journal](log/pipeline.log)

Pour consulter les rapports HTML depuis GitHub, télécharger les fichiers puis les ouvrir dans un navigateur. Le FASTQ est inclus et le FASTA est suivi par Git LFS. Après clonage, exécuter `bash data/recuperer_reference.sh` pour vérifier ou récupérer le [FASTA original](https://github.com/JPhilippeBeaulieu/BVG-Devoir2/releases/download/reference-v1/Gmax_275_v2.0.fa) et vérifier son empreinte. Le test synthétique est autonome.

[FastQC avant découpage](results/FC20150701_1_fastqc.html) · [FastQC après découpage](results/trimmed_fastqc.html) · [48 rapports individuels](results/fastqc_post_trim/)

## Sommaire

| Parcours | Accès direct |
|---|---|
| 1. Découvrir le projet | [Structure du dépôt](#structure-du-dépôt-github) · [Étapes du pipeline](#étapes-du-pipeline) |
| 2. Installer le pipeline | [Prérequis](#prérequis) · [Plateformes](#installation-par-plateforme) · [Clonage](#cloner-le-dépôt-github) · [Logiciels](#installation-des-logiciels) · [Test rapide](#test-rapide) |
| 3. Lancer une analyse | [Données](#données-dentrée) · [Commande du devoir](#reproduire-lanalyse-du-soja) · [Paramètres](#paramètres-de-traitement) · [Autre jeu de données](#adapter-le-script-à-un-autre-jeu-de-données) |
| 4. Lire les résultats | [Fichiers produits](#résultats-et-fichiers-produits) · [Interprétation](#interprétation-des-résultats) · [Contrôles qualité](#qualité-des-données-et-contrôles) |
| 5. Consulter l’aide | [Dépannage](#journal-et-dépannage) · [Versions](#environnement-utilisé) · [Références](#documentation-des-outils) · [Utilisation de l’IA](#utilisation-de-lia) |

## 1. Découvrir le projet

### Structure du dépôt GitHub

L’arborescence présente les fichiers de la remise et les données à ajouter localement pour reproduire l’analyse.

```text
Devoir2/
├── README.md                         # Documentation complète du projet
├── WIKI.md                           # Étapes, avertissements et contrôles
├── environment.yml                   # Dépendances de l’environnement Conda
├── codes/
│   └── pipeline_gbs.sh               # Pipeline automatisé
├── data/
│   ├── README.md                     # Accès aux données
│   ├── recuperer_reference.sh         # Téléchargement et contrôle du FASTA
│   ├── FC20150701_1.fq.gz            # Lectures brutes du soja
│   ├── FC20150701_1.txt              # Table des 48 codes-barres
│   ├── Wm82.a2.v1.gff3.gz            # Modèles de gènes adaptés au FASTA
│   ├── annotation/ordre_reference.txt # Ordre des séquences du FASTA du devoir
│   ├── annotation/identifiants.tsv   # Correspondance des séquences
│   ├── glyma.Wm82.gnm2.ann1.RVB6.gene_models_main.gff3.gz  # GFF3 source
│   ├── Gmax_275_v2.0.fa              # FASTA original (Git LFS)
│   ├── Gmax_275_v2.0.fa.amb          # Index d’origine
│   ├── Gmax_275_v2.0.fa.ann          # Index d’origine
│   ├── Gmax_275_v2.0.fa.fai          # Index d’origine
│   ├── Gmax_275_v2.0.fa.pac          # Index d’origine (Git LFS)
│   └── Gmax_275_v2.0.fa.sa           # Index d’origine (Git LFS)
├── exemples/
│   ├── entrees/
│   │   ├── test.fastq                # 40 lectures synthétiques
│   │   ├── lots.tsv                  # Codes-barres des deux lots
│   │   └── mini.fa                   # Référence miniature
│   └── sortie/
│       ├── variants.vcf              # SNP attendu à la position 501
│       └── journal.log               # Exécution du test
├── log/
│   ├── fastqc_global.log             # Contrôle global après découpage
│   ├── annotation.log                # Exécution de SnpEff
│   └── pipeline.log                  # Journal détaillé de l’analyse du soja
└── results/
    ├── FC20150701_1_fastqc.html      # Qualité du lot brut
    ├── trimmed_fastqc.html           # Qualité des 97 201 lectures conservées
    ├── fastqc_pre_trim/              # Rapport initial et archive FastQC
    ├── fastqc_post_trim/             # 48 rapports individuels et leurs archives
    ├── alignment/                    # Statistiques flagstat des 48 échantillons
    ├── multiqc_report_data/          # Données détaillées du rapport
    ├── qc/                           # Encodage et bilan de démultiplexage
    ├── multiqc_report.html           # Synthèse des contrôles qualité
    ├── echantillons.tsv              # Statut des 48 échantillons
    ├── variants.vcf                  # Appel conjoint des variants
    ├── variants.annotated.vcf        # Prédictions par allèle et transcrit
    ├── variants.annotated.stats.txt  # Statistiques du VCF annoté
    ├── annotation_variants.tsv       # Impact maximal par site
    ├── annotation_impacts.tsv        # Répartition des impacts
    ├── snpeff.html                   # Rapport fonctionnel
    ├── snpeff.genes.txt              # Synthèse par gène
    └── variants.stats.txt            # Statistiques du VCF
```

Le jeu synthétique permet de tester le pipeline indépendamment des données du cours. Pour reproduire l’analyse du soja, placer les fichiers indiqués dans la section [Données d’entrée](#données-dentrée) dans `data/`.

Les environnements locaux, les index reconstruits par le pipeline, les lectures intermédiaires, les BAM et les anciennes exécutions restent sur le poste de travail. Le pipeline recrée les fichiers d’analyse lors de son exécution.

### Cas d’utilisation

- **Reproduire l’analyse du soja** avec les 250 000 lectures du lot de soja fourni.
- **Analyser un autre lot GBS** en indiquant les trois fichiers d’entrée, le dossier de sortie et les paramètres adaptés à la librairie.
- **Contrôler une analyse existante** en consultant le statut des échantillons ou en régénérant MultiQC sans répéter l’alignement.

Le script traite des lectures simples (*single-end*) avec un code-barres au début de chaque lecture. Il ne prend pas en charge les paires de fichiers R1/R2 ni les index fournis dans un fichier séparé.

### Étapes du pipeline

| Étape | Traitement et vérification | Sortie |
|---|---|---|
| 1. Validation | Vérifier les dépendances, les entrées, les noms et l’unicité des codes-barres. | `samples.tsv` |
| 2. Qualité initiale | FastQC mesure notamment la qualité par base, le GC et les séquences surreprésentées. | `fastqc_pre_trim/` et copie HTML à la racine |
| 3. Démultiplexage | Sabre attribue chaque lecture par correspondance exacte et retire son code-barres. | `demultiplexed/`, `unknown.fastq` |
| 4. Référence | BWA et SAMtools préparent les index nécessaires à l'alignement et à l'appel. | `reference/` |
| 5. Découpage | Cutadapt retire l'adaptateur, coupe les bases de faible qualité et filtre les lectures courtes. FastQC contrôle chaque lot retenu et produit un rapport global distinct. Seul ce dernier contrôle regroupe les lectures, sans modifier les alignements. | `trimmed_reads/`, `fastqc_post_trim/` |
| 6. Alignement | BWA-MEM attribue un groupe de lectures à chaque échantillon. SAMtools trie, contrôle, indexe et compte les alignements. | `alignment/*.sorted.bam`, `.csi`, `.flagstat.txt` |
| 7. Appel conjoint | BCFtools mpileup et call produisent les SNP et indels. BCFtools stats relit le VCF avant sa publication. | `variants.vcf`, `variants.stats.txt`, `echantillons.tsv` |
| 8. Synthèse | MultiQC réunit les contrôles FastQC, les statistiques flagstat et les comptes de Sabre. | `multiqc_report.html`, `multiqc_report_data/` |

Le pipeline conserve les doublons. En GBS, des fragments indépendants peuvent avoir la même position de départ aux sites de restriction. Le VCF contient les appels bruts avant filtrage supplémentaire. Un échantillon sans lecture exploitable ou sans alignement primaire est exclu et son statut figure dans `echantillons.tsv`.

## 2. Installer le pipeline

### Prérequis

Avant de télécharger le projet, ouvrir Terminal sous macOS, Bash sous Linux ou Ubuntu sous Windows avec WSL2. Sur un serveur universitaire, vérifier d’abord les [modules disponibles](#serveur-de-calcul).

| À installer | Pourquoi | Comment |
|---|---|---|
| Git | Télécharger le projet et les sources de Sabre | Sur Mac, installer les outils Xcode avec `xcode-select --install`. Sous Ubuntu, utiliser `sudo apt install git`. |
| Conda ou Miniforge | Créer un environnement propre au devoir | Suivre les instructions pour [macOS](#macos-apple-silicon-et-intel), [Linux](#linux) ou [Windows avec WSL2](#windows-avec-wsl2). |
| Compilateur C, Make et zlib | Compiler Sabre | Outils Xcode sous macOS ou paquets `build-essential` et `zlib1g-dev` sous Ubuntu. |
| Python, Java, FastQC, Cutadapt, BWA, SAMtools, BCFtools et MultiQC | Exécuter le pipeline | Installer l’ensemble avec [environment.yml](environment.yml) après le clonage. |
| Sabre | Démultiplexer les lectures | Suivre la [compilation de Sabre](#installer-sabre) après activation de Conda. |
| SnpEff | Annoter les variants, en option | Inclus dans Conda. Voir les [résultats du bonus](#annotation-fonctionnelle-facultative). |

Vérifier que Git et Conda sont accessibles avant de poursuivre.

```bash
git --version
conda --version
```

### Installation par plateforme

**Choisir une seule plateforme**, puis [cloner le dépôt](#cloner-le-dépôt-github). Si le projet est déjà sur la machine, ouvrir un terminal dans `Devoir2` et passer à [l’installation des logiciels](#installation-des-logiciels). Les noms `codes`, `data`, `results` et `log` sont en minuscules.

| Plateforme | Terminal | État de la vérification |
|---|---|---|
| [macOS Apple Silicon et Intel](#macos-apple-silicon-et-intel) | Terminal, zsh ou Bash | Analyses réalisées sur Apple Silicon. Intel à tester. |
| [Linux](#linux) | Bash | Procédure proposée pour Ubuntu ou Debian |
| [Windows avec WSL2](#windows-avec-wsl2) | PowerShell pour WSL, puis Ubuntu | Procédure à tester sous Windows |
| [Serveur de calcul](#serveur-de-calcul) | Session SSH et ordonnanceur du serveur | Noms des modules et ressources à adapter au site |

Le projet utilise Bash, Python 3 pour le contrôle FASTQ, Java pour FastQC et éventuellement SnpEff, ainsi que les utilitaires Unix `awk`, `gzip`, `cmp`, `grep` et `tee`. Le [fichier Conda](environment.yml) fixe les versions principales. Il ne verrouille pas toutes les dépendances transitives. Le fichier a été installé dans un environnement Conda neuf sous macOS Apple Silicon. Sabre a été recompilé séparément. Le [Wiki](WIKI.md) décrit les vérifications effectuées.

#### macOS Apple Silicon et Intel

1. Ouvrir Terminal et identifier l’architecture avec `uname -m`. Choisir **arm64** pour Apple Silicon ou **x86_64** pour Intel. Sur Apple Silicon, utiliser un terminal natif pour éviter de mélanger des exécutables Intel et ARM.
2. Vérifier les outils de compilation avec `xcode-select -p`. S’ils sont absents, lancer `xcode-select --install` et terminer l’installation proposée par macOS.
3. Si `conda --version` fonctionne, conserver cette installation. Sinon, télécharger l’installateur **MacOSX** correspondant sur la [page officielle de Miniforge](https://github.com/conda-forge/miniforge#install). Après téléchargement, exécuter la commande suivante depuis le dossier qui contient le fichier.

```bash
bash "Miniforge3-MacOSX-$(uname -m).sh"
```

Accepter l’initialisation du shell, puis rouvrir Terminal. Si le projet se trouve sur le Bureau du Mac, rejoindre sa racine avec `cd "$HOME/Desktop/Devoir2"`. Vérifier `conda --version` avant de poursuivre.

#### Linux

Sous Ubuntu ou Debian, installer les outils de compilation et les bibliothèques nécessaires à Sabre si les droits d’administration sont disponibles.

```bash
sudo apt update
sudo apt install build-essential git zlib1g-dev gzip ca-certificates
```

Si Conda est absent, télécharger l’installateur Linux correspondant à `uname -m` depuis [Miniforge](https://github.com/conda-forge/miniforge#install). Dans le répertoire de téléchargement, lancer la commande suivante, puis rouvrir le terminal après l’initialisation du shell.

```bash
bash "Miniforge3-Linux-$(uname -m).sh"
```

Revenir dans le dossier du projet. Pour une autre distribution, utiliser les paquets équivalents de son gestionnaire.

#### Windows avec WSL2

Dans **PowerShell en mode administrateur**, suivre le [guide Microsoft pour WSL](https://learn.microsoft.com/fr-fr/windows/wsl/install). Sur un poste où WSL est absent, lancer la première commande, redémarrer si demandé et créer le compte Linux. La seconde commande permet de vérifier que la version indiquée pour Ubuntu est 2.

```powershell
wsl --install -d Ubuntu
wsl --list --verbose
```

Si Ubuntu est déjà en version 1, utiliser `wsl --set-version Ubuntu 2` en adaptant le nom à celui affiché. Ouvrir ensuite **Ubuntu**. Installer les outils et Miniforge en suivant la section [Linux](#linux) dans ce terminal. Utiliser les versions Linux de Java et de Conda.

Pour travailler dans le système de fichiers Linux, copier le projet sous `~/Devoir2`. Un dossier situé sur le disque C est accessible depuis `/mnt/c/`. Dans VS Code, enregistrer le script avec des fins de ligne **LF**. Pour ouvrir le dossier des résultats dans l’Explorateur depuis Ubuntu, utiliser `explorer.exe results`.

#### Serveur de calcul

Consulter la documentation du centre avant d’installer des paquets ou de soumettre un travail. Sur un serveur géré, utiliser les modules fournis ou un environnement utilisateur autorisé. Le script tente de charger les outils manquants avec `module load` lorsque cette commande existe, mais le nom exact des modules dépend du serveur.

```bash
module avail
module list
```

Si les modules portent ces noms sur le serveur, voici un exemple de chargement.

```bash
module load python java sabre fastqc cutadapt bwa samtools bcftools multiqc
```

Vérifier les chemins avec `command -v`. Si tout est disponible, [récupérer le projet](#cloner-le-dépôt-github) puis passer au [test rapide](#test-rapide). Pour un serveur utilisant Slurm, voici un exemple à enregistrer dans `analyse.slurm` à la racine du projet. Adapter le compte, la partition, le temps et la mémoire aux règles du centre. Les valeurs proposées sont des demandes de ressources indicatives.

```bash
#!/usr/bin/env bash
#SBATCH --job-name=gbs
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=02:00:00
#SBATCH --output=log/slurm-%j.out
set -eo pipefail
cd "$SLURM_SUBMIT_DIR"
# Adapter ce chargement aux modules disponibles sur le site.
module load python java sabre fastqc cutadapt bwa samtools bcftools multiqc
# Exemple pour l’analyse principale du devoir.
PHRED_BASE=64 bash codes/pipeline_gbs.sh \
  data/FC20150701_1.fq.gz data/FC20150701_1.txt data/Gmax_275_v2.0.fa \
  "results/slurm_${SLURM_JOB_ID}" AGATCGGAA "$SLURM_CPUS_PER_TASK" 20 50 2
```

Créer le dossier de sortie de Slurm avant la soumission. Conserver l’identifiant retourné par [sbatch](https://slurm.schedmd.com/sbatch.html).

```bash
mkdir -p log
sbatch analyse.slurm
squeue -u "$USER"
```

### Cloner le dépôt GitHub

Si le dossier `Devoir2` est déjà présent sur l’ordinateur, ouvrir un terminal à sa racine et passer à [l’installation des logiciels](#installation-des-logiciels).

Pour récupérer tous les fichiers, installer [Git LFS](https://git-lfs.com/) puis exécuter `git lfs install` avant de cloner le dépôt. Si le dépôt est déjà cloné, exécuter `git lfs pull` à sa racine. Les trois fichiers LFS représentent environ 1,61 Gio. Sans Git LFS, la commande de secours ci-dessous suffit pour récupérer le FASTA nécessaire à l’analyse.

```bash
git clone https://github.com/JPhilippeBeaulieu/BVG-Devoir2.git Devoir2
cd Devoir2
```

Vérifier que le dossier contient le script et la configuration de l’environnement.

```bash
pwd
ls README.md environment.yml codes/pipeline_gbs.sh
```

Le [dossier data](data/README.md) décrit les fichiers du clone et les anciens index à ne pas réutiliser. Le [FASTA original de 949 Mio](https://github.com/JPhilippeBeaulieu/BVG-Devoir2/releases/download/reference-v1/Gmax_275_v2.0.fa) est hébergé sur GitHub dans la Release `reference-v1`. Depuis la racine du projet, avec Python 3 et curl disponibles, lancer cette commande avant l’analyse du soja.

```bash
bash data/recuperer_reference.sh
```

Cette commande conserve un FASTA existant et remplace uniquement un pointeur LFS correspondant à la référence attendue après validation du téléchargement. Le test synthétique reste autonome.

### Installation des logiciels

#### Créer et activer l’environnement

Depuis la racine du projet, vérifier que les deux fichiers nécessaires sont visibles. Créer l’environnement une seule fois, puis le réactiver dans chaque nouveau terminal.

```bash
ls README.md environment.yml codes/pipeline_gbs.sh
conda env create -f environment.yml
conda activate devoir2-gbs
conda info --envs
```

Si `devoir2-gbs` existe déjà, commencer par `conda activate devoir2-gbs`. Pour conserver une ancienne installation tout en testant une nouvelle configuration, créer un environnement distinct avec `conda env create -n devoir2-test -f environment.yml`, puis activer ce nom. Voir le [guide Conda](https://docs.conda.io/projects/conda/en/latest/user-guide/tasks/manage-environments.html).

#### Installer Sabre

Sabre doit être installé séparément. Si `command -v sabre` pointe déjà vers le démultiplexeur de Najoshi, passer à la vérification. Sinon, activer l’environnement Conda du projet et compiler [Sabre](https://github.com/najoshi/sabre) à partir de la révision du dossier source local. Cette opération télécharge le logiciel dans un répertoire temporaire et place son exécutable dans l’environnement actif.

```bash
(
  set -e
  : "${CONDA_PREFIX:?Activer d’abord l’environnement Conda du projet}"
  src=$(mktemp -d)
  git clone https://github.com/najoshi/sabre.git "$src/sabre"
  git -C "$src/sabre" checkout 039a55e500ba07b7e6432ea6ec2ddcfb3471d949
  make -C "$src/sabre"
  install -m 755 "$src/sabre/sabre" "$CONDA_PREFIX/bin/sabre"
)
```

#### Vérifier les exécutables

```bash
for outil in bash python3 java sabre fastqc cutadapt bwa samtools bcftools multiqc
do
  command -v "$outil" || echo "Introuvable — $outil"
done
java -version
fastqc --version
cutadapt --version
samtools --version | head -n 1
bcftools --version | head -n 1
multiqc --version
bash -n codes/pipeline_gbs.sh
bash codes/pipeline_gbs.sh --help
```

Chaque outil doit afficher son chemin. Une vérification de syntaxe réussie avec `bash -n` reste silencieuse. Le test suivant vérifie que les programmes fonctionnent ensemble.

**Environnement local.** Le script recherche les exécutables dans `.outils/bin` avant de consulter les autres dossiers du PATH. Les raccourcis de ce répertoire sont propres à la machine utilisée. Sur un autre poste, installer les dépendances sans transférer les dossiers `.outils/` et `.multiqc/`.

### Test rapide

L'[exemple synthétique](exemples/entrees/) contient 40 lectures réparties en deux lots. Cette commande construit aussi l'index de la petite référence.

```bash
essai=$(mktemp -d)
PHRED_BASE=33 bash codes/pipeline_gbs.sh exemples/entrees/test.fastq exemples/entrees/lots.tsv \
  exemples/entrees/mini.fa "$essai"
```

Résultat attendu dans le [VCF témoin](exemples/sortie/variants.vcf) — un seul SNP sur `mini` à la position 501, de T vers A. Les génotypes attendus sont `0/0` pour Lot_A et `1/1` pour Lot_B. Le [journal témoin](exemples/sortie/journal.log) permet de comparer les étapes.

Dans le même terminal, vérifier le résultat avant d’analyser les données du cours.

```bash
bcftools query -l "$essai/variants.vcf"
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$essai/variants.vcf"
samtools quickcheck -v "$essai"/alignment/*.bam
tail -n 1 "$essai/journal.log"
```

```text
Lot_A
Lot_B
mini    501    T    A    0/0    1/1
```

Le contrôle des BAM reste silencieux en cas de succès et la dernière ligne du journal doit indiquer `SUCCÈS`. Le test utilise un répertoire temporaire vide. Le chemin est affiché avec `echo "$essai"`. Les résultats témoins fournis restent intacts. Pour refaire uniquement le rapport de ce test, utiliser `bash codes/pipeline_gbs.sh --rapport "$essai"`.

Le test a reproduit le génotype attendu pour chaque lot dans un environnement Conda neuf, sans les dossiers locaux `.outils/` et `.multiqc/`. Il vérifie le fonctionnement du pipeline sur un cas connu, sans valider l’encodage des données de soja.

## 3. Lancer une analyse

### Données d’entrée

| Fichier du devoir | Contenu |
|---|---|
| `data/FC20150701_1.fq.gz` | 250 000 lectures brutes compressées |
| `data/FC20150701_1.txt` | 48 associations entre codes-barres et échantillons |
| `data/Gmax_275_v2.0.fa` | Génome de référence du soja utilisé pour l’alignement |

#### Préparer les fichiers du cours

**Utiliser en priorité les fichiers de `data/`.** Le FASTQ et la table proviennent du lot GBS du cours BVG-7003. Conserver le FASTQ compressé. Pour le bonus, utiliser également `data/Wm82.a2.v1.gff3.gz`. Le script peut reconstruire les index à partir du FASTA.

L’archive d’index du cours ne contient pas le génome FASTA. Elle n’est pas utilisée pour l’analyse. Si `data/Gmax_275_v2.0.fa` est déjà présent, passer directement au contrôle des empreintes.

<details>
<summary>Solution de repli via NCBI si la Release GitHub est inaccessible</summary>

Le [génome NCBI GCA_000004515.4](https://www.ncbi.nlm.nih.gov/datasets/genome/GCA_000004515.4/) contient les mêmes 1 190 séquences que la référence locale. Le nom du fichier du cours diffère du nom de l’assemblage NCBI. La procédure ci-dessous reproduit les identifiants, l’ordre et les lignes de 60 bases du FASTA local. Elle a été testée dans un dossier indépendant. Le fichier reconstruit n’a pas servi à l’analyse du devoir.

Depuis la racine du projet, conserver [la liste ordonnée des séquences](data/annotation/ordre_reference.txt). Télécharger la référence hors de `data/` pour ne pas perturber la détection automatique. Le script vérifie l’empreinte avant de publier le FASTA et refuse de remplacer une référence existante.

```bash
curl -fLsS 'https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/004/515/GCA_000004515.4_Glycine_max_v2.1/GCA_000004515.4_Glycine_max_v2.1_genomic.fna.gz' -o soja.fna.gz
python3 - <<'PYREF'
import gzip, hashlib
from pathlib import Path
def records(f):
    seq = []
    for line in f:
        if line.startswith(">"):
            if seq:
                yield name, "".join(seq)
            code = line[1:].split(".")[0]
            name = f"Chr{int(code[2:])-833:02d}" if code.startswith("CM") else code
            seq = []
        else:
            seq.append(line.strip().upper())
    if seq:
        yield name, "".join(seq)
dest = Path("data/Gmax_275_v2.0.fa")
if dest.exists():
    raise SystemExit("Le FASTA existe déjà. Aucun fichier remplacé.")
digest = hashlib.sha256()
order = Path("data/annotation/ordre_reference.txt").read_text().splitlines()
rest = {}
with gzip.open("soja.fna.gz","rt") as f, dest.with_suffix(".partial").open("xb") as out:
    for name, seq in records(f):
        block = (">"+name+"\n"+"\n".join(seq[i:i+60] for i in range(0,len(seq),60))+"\n").encode()
        if name.startswith("Chr"):
            out.write(block)
            digest.update(block)
        else:
            rest[name] = block
    for name in order[20:]:
        out.write(rest[name])
        digest.update(rest[name])
if digest.hexdigest() != "8637435d46409d46d0ae4920738f85f478c574c21fdb77d4e131abccf9360fbf":
    raise SystemExit("Empreinte différente. Vérifier la version du génome.")
dest.with_suffix(".partial").rename(dest)
print("Référence vérifiée", dest)
PYREF
```

</details>

Le répertoire de sortie de l’analyse du soja occupait environ **2,7 Gio**, en plus des données d’entrée et des logiciels. Réserver de l’espace supplémentaire pour les fichiers temporaires et les essais successifs. Vérifier la place disponible et l’intégrité du FASTQ avant le lancement.

```bash
df -h .
gzip -t data/FC20150701_1.fq.gz
head -n 3 data/FC20150701_1.txt
head -n 1 data/Gmax_275_v2.0.fa
```

<details>
<summary>Vérifier les empreintes SHA-256 des trois fichiers originaux</summary>

Sous macOS, utiliser la commande suivante. Sous Linux ou WSL, remplacer `shasum -a 256` par `sha256sum` si nécessaire.

```bash
shasum -a 256 data/FC20150701_1.fq.gz data/FC20150701_1.txt data/Gmax_275_v2.0.fa
```

```text
87da9cd5774b7fa056bf93b8bbd16ce8710a57f976e7c7b1b942af5212a41d7c  data/FC20150701_1.fq.gz
7f57267e2a5eb3513c367bc2a5656fb0891afb6ad04a5fd52715a4f8e3c5e423  data/FC20150701_1.txt
8637435d46409d46d0ae4920738f85f478c574c21fdb77d4e131abccf9360fbf  data/Gmax_275_v2.0.fa
```

Une recompression du FASTQ ou un changement des fins de ligne peut modifier l’empreinte sans modifier les séquences. Ces empreintes identifient les fichiers exacts de cette analyse.

</details>

#### Formats acceptés

| Entrée | Format attendu |
|---|---|
| Lectures | FASTQ de lectures simples (*single-end*), avec le code-barres au début de chaque lecture. Extensions `.fq` ou `.fastq`, compression gzip acceptée. |
| Codes-barres | TXT ou TSV sans en-tête. Deux champs séparés par des espaces ou tabulations. Chaque code A/C/G/T et chaque nom d'échantillon doivent être uniques. |
| Référence | FASTA avec identifiants de séquences uniques, extension `.fa`, `.fasta` ou `.fna`, compression gzip acceptée. |
| Sortie | Dossier existant ou à créer. Prévoir de la place pour une copie du génome, ses index, les FASTQ et les BAM. |

Exemple de table. La deuxième colonne donne le nom à attribuer. Aucun FASTQ individuel ne doit exister au préalable.

```text
AACCTA  Lot_A.fq
GGTTAC  Lot_B.fq
```

Les lignes vides et les commentaires commençant par `#` sont ignorés. Utiliser des noms sans espaces, composés de lettres, chiffres, points, tirets ou traits de soulignement. Le premier caractère doit être une lettre ou un chiffre. Les noms et codes en double provoquent un arrêt. Les séquences et les scores d’une lecture doivent tenir chacun sur une ligne de même longueur.

### Exécuter le pipeline

#### Reproduire l’analyse du soja

Depuis la racine du projet, lancer le pipeline dans un nouveau dossier afin de conserver les fichiers fournis.

```bash
PHRED_BASE=64 bash codes/pipeline_gbs.sh data/FC20150701_1.fq.gz \
  data/FC20150701_1.txt data/Gmax_275_v2.0.fa results/reprise
```

#### Détection automatique des fichiers

Depuis la racine du projet, la commande suivante reproduit les paramètres retenus pour le lot de soja.

```bash
PHRED_BASE=64 bash codes/pipeline_gbs.sh
```

Le script recherche dans `data/` un seul FASTQ, une seule table de codes-barres et un seul FASTA. En cas d’ambiguïté, utiliser les quatre chemins explicites de la commande précédente.

Le terminal indique où lire le journal et les résultats. Si le dossier de sortie contient déjà une analyse, le script crée un sous-dossier daté pour la nouvelle exécution. Chaque analyse conserve son propre fichier `journal.log`.

#### Contrôle de l’encodage et filtrage des lectures

Le script vérifie que chaque lecture FASTQ comporte autant de scores de qualité que de nucléotides. Il enregistre la plage des codes ASCII observés dans `qc/encodage.tsv`.

Dans les 250 000 lectures de soja, les codes ASCII de 68 à 99 correspondent à des scores de Q4 à Q35 en Phred+64 ou de Q35 à Q66 en Phred+33. La première plage paraît plus plausible pour ce lot. L’analyse repose donc sur l’hypothèse Phred+64, qui reste à confirmer auprès du fournisseur.

Avec `PHRED_BASE=64`, le script convertit les scores en Phred+33 dans une copie du FASTQ avant le contrôle qualité. Il conserve les séquences et le fichier d’origine. Cutadapt retire l’adaptateur `AGATCGGAA`, applique un seuil de qualité **Q20** à l’extrémité 3′ et élimine les lectures de moins de **50 nucléotides** après découpage.

#### Paramètres de traitement

Les quatre chemins peuvent être suivis de cinq paramètres positionnels, dans cet ordre.

| Paramètre | Défaut | Rôle |
|---|---|---|
| Adaptateur | `AGATCGGAA` | Séquence 3′ recherchée par Cutadapt. Vérifier le protocole de librairie. |
| Fils | 4 | Parallélisme de Cutadapt et BWA. |
| Qualité | 20 | Seuil de découpage à l'extrémité 3′. Q20 correspond à une probabilité d'erreur estimée de 1 %. |
| Longueur minimale | 50 | Nombre minimal de bases conservées après découpage. |
| Ploïdie | 2 | 1 pour un appel haploïde, 2 pour un appel diploïde uniforme. |

```bash
bash codes/pipeline_gbs.sh --help
```

### Adapter le script à un autre jeu de données

Pour un autre lot GBS de lectures simples, les noms des fichiers et le nombre d’échantillons peuvent changer. Les arguments de la commande suffisent pour la plupart des adaptations.

1. Préparer un FASTQ contenant les lectures multiplexées, une table sans en-tête et le FASTA de l’espèce étudiée. Vérifier les [formats acceptés](#formats-acceptés).
2. Déterminer l’encodage des qualités et l’adaptateur 3′ à partir du protocole de séquençage. Ne pas reprendre automatiquement les valeurs du soja.
3. Choisir un dossier de sortie propre au lot. Adapter les ressources, les seuils et la ploïdie.
4. Vérifier le statut de chaque échantillon dans `echantillons.tsv`, puis comparer les effectifs au nombre de colonnes d’échantillons dans le VCF.

#### Exemple avec des paramètres personnalisés

Cet exemple suppose un autre lot en Phred+33, un adaptateur `AGATCGGAA`, deux fils de calcul, un seuil Q20, une longueur minimale de 60 bases et un organisme diploïde. Remplacer les chemins et les valeurs selon le protocole du lot.

```bash
lectures="data/lot_B.fastq.gz"
codes="data/lot_B.tsv"
reference="data/genome_B.fa"
sortie="results/lot_B"
adaptateur="AGATCGGAA"

PHRED_BASE=33 bash codes/pipeline_gbs.sh \
  "$lectures" "$codes" "$reference" "$sortie" \
  "$adaptateur" 2 20 60 2
```

Les paramètres sont positionnels. Pour modifier uniquement la longueur minimale, fournir aussi l’adaptateur, le nombre de fils et le seuil de qualité qui la précèdent. La ploïdie finale peut être omise si elle vaut 2.

#### Modifier les valeurs par défaut

Pour réutiliser les mêmes paramètres sur plusieurs lots, modifier le bloc situé au début de [pipeline_gbs.sh](codes/pipeline_gbs.sh). Les arguments passés au lancement ont priorité sur ces valeurs.

```bash
ADAPTATEUR=AGATCGGAA
CPU=4
PHRED=20
LONGUEUR_MIN=50
PLOIDIE=2
```

Pour un autre lot, indiquer l’encodage documenté au lancement avec `PHRED_BASE=33` ou `PHRED_BASE=64`. En mode automatique, le script interrompt le traitement si les caractères observés sont compatibles avec les deux encodages. Après toute modification du script, vérifier sa syntaxe avec `bash -n codes/pipeline_gbs.sh` et répéter le [test rapide](#test-rapide).

Les données appariées R1/R2, les échantillons déjà séparés sans codes-barres et les organismes de ploïdie supérieure à deux nécessitent des changements dans le traitement.

### Annotation fonctionnelle facultative

SnpEff 5.4c a servi à prédire les conséquences fonctionnelles des variants. Le [VCF annoté](results/variants.annotated.vcf) conserve les 6 023 sites et les génotypes des 48 échantillons du VCF original. Le champ `ANN` décrit les effets prédits pour les allèles et les transcrits concernés.

#### Résultats de l’annotation

Chaque site est compté une seule fois selon son impact prédit le plus élevé, tous allèles et transcrits confondus. Les annotations de même niveau sont conservées dans le [tableau par site](results/annotation_variants.tsv). Le [rapport SnpEff](results/snpeff.html) peut compter plusieurs effets pour un même site.

| Impact maximal | Sites | Part des sites | Interprétation |
|---|---:|---:|---|
| HIGH | 509 | 8,45 % | Altération potentiellement importante, par exemple un décalage du cadre de lecture |
| MODERATE | 676 | 11,22 % | Changement possible de la séquence protéique, par exemple une substitution d’acide aminé |
| LOW | 550 | 9,13 % | Effet prédit limité, notamment une substitution synonyme |
| MODIFIER | 4 288 | 71,19 % | Conséquence fonctionnelle difficile à prédire, souvent hors séquence codante |
| **Total** | **6 023** | **100 %** | Pourcentages arrondis |

Parmi les 509 sites classés HIGH, 484 ont au moins une prédiction de décalage du cadre de lecture. À la position 48 176 468 de Chr01, le changement C → A est associé à un codon stop prématuré prédit pour le transcrit `Glyma.01G146500.1`. Ces prédictions demandent une vérification des alignements et de la profondeur de lecture avant toute conclusion sur la fonction des gènes ou le phénotype.

[Répartition des impacts](results/annotation_impacts.tsv) · [Détail par gène](results/snpeff.genes.txt) · [Statistiques du VCF annoté](results/variants.annotated.stats.txt) · [Journal SnpEff](log/annotation.log)

#### Origine et contrôle des données

Les [modèles de gènes de LegumeInfo](https://data.legumeinfo.org/Glycine/max/annotations/Wm82.gnm2.ann1.RVB6/) proviennent de Phytozome, version Williams 82 **Wm82.a2.v1**. Le GFF3 comprend 56 044 gènes et 88 647 transcrits. Référence bibliographique associée à la ressource — [Schmutz et coll., 2010, Nature](https://doi.org/10.1038/nature08670).

La comparaison du [génome LegumeInfo](https://data.legumeinfo.org/Glycine/max/genomes/Wm82.gnm2.DTC4/) au FASTA utilisé pour les alignements a confirmé 1 185 séquences identiques sur 1 190 après passage en majuscules. Pour Chr08, Chr15, Chr20 et KZ847138, les longueurs concordent et les différences observées ne chevauchent aucune région du GFF3. Le fragment restant, scaffold_1455, ne contient aucun modèle dans ce fichier. La [table de correspondance](data/annotation/identifiants.tsv) permet de réécrire la première colonne du GFF3 sans déplacer les coordonnées. Les entrées sans empreinte identique portent la mention `longueur_identique`.

**Limites.** SnpEff indique zéro erreur dans son rapport. Des avertissements de codon de départ ou de fin absent concernent au moins un transcrit pour 1 310 sites. Les alertes de limites d’exons du journal concernent des transcrits associés à 40 sites, dont 8 classés HIGH. Ces deux groupes peuvent se recouper. Les contrôles externes des séquences CDS et protéiques ont été désactivés. L’incertitude sur l’encodage Phred et l’absence de filtrage supplémentaire du VCF demeurent pertinentes.

#### Reproduire l’annotation

SnpEff est inclus dans [environment.yml](environment.yml). Pour cette analyse, SnpEff a été installé dans un environnement Conda distinct. Pour une installation existante sans SnpEff, utiliser `conda install -c conda-forge -c bioconda snpeff=5.4.0c`. La mémoire maximale de la machine virtuelle Java est réglée à 6 Gio.

Pour une nouvelle analyse complète, utiliser le [GFF3 harmonisé](data/Wm82.a2.v1.gff3.gz) et le FASTA du devoir.

```bash
PHRED_BASE=64 ANNOTATION_GFF3=data/Wm82.a2.v1.gff3.gz bash codes/pipeline_gbs.sh \
  data/FC20150701_1.fq.gz data/FC20150701_1.txt data/Gmax_275_v2.0.fa results/avec_annotation
```

Pour annoter seulement une exécution antérieure, son dossier doit contenir `variants.vcf`, `reference/reference.fa` et `reference/reference.fa.fai`. La commande suivante cible la reprise décrite plus haut. Elle refuse de remplacer un VCF annoté existant.

```bash
bash codes/pipeline_gbs.sh --annoter results/reprise data/Wm82.a2.v1.gff3.gz
```

Le mode autonome écrit dans `log/annotation.log`. Lors d’une exécution complète, l’annotation est consignée dans le journal du pipeline.

## 4. Lire et vérifier les résultats

### Résultats et fichiers produits

Les décomptes proviennent du [journal](log/pipeline.log), des fichiers flagstat et des [statistiques BCFtools](results/variants.stats.txt).

| Étape | Nombre | Proportion |
|---|---:|---|
| Lectures brutes | 250 000 | 100 % du lot |
| Lectures sans code reconnu | 141 672 | 56,67 % du lot |
| Lectures attribuées | 108 328 | 43,33 % du lot |
| Lectures trop courtes après découpage | 11 127 | 10,27 % des lectures attribuées |
| Lectures conservées | 97 201 | 89,73 % des lectures attribuées |
| Lectures avec alignement primaire | 94 565 | 97,29 % des lectures conservées |

Les 48 échantillons ont contribué à l’appel conjoint. Les 6 023 enregistrements du VCF comprennent 4 946 SNP et 1 077 indels. Les 36 sites multialléliques sont déjà compris dans ce total.

#### Fichiers à consulter

- [FastQC du lot brut](results/FC20150701_1_fastqc.html) et [FastQC global après découpage](results/trimmed_fastqc.html). Le premier porte sur 250 000 lectures et le second sur les 97 201 lectures attribuées et conservées. La différence inclut donc le démultiplexage et le filtrage.
- [Rapports par échantillon](results/fastqc_post_trim/), [statistiques d’alignement](results/alignment/), [données MultiQC](results/multiqc_report_data/) et [contrôles](results/qc/).
- [Rapport MultiQC](results/multiqc_report.html) pour comparer les échantillons et consulter le bilan de démultiplexage. Ouvrir le fichier HTML dans un navigateur.
- [Statut des échantillons](results/echantillons.tsv) pour vérifier les inclusions et exclusions.
- [VCF du soja](results/variants.vcf) pour consulter les positions, les allèles de référence et alternatifs ainsi que les génotypes des 48 échantillons.

### Interprétation des résultats

La perte principale survient au démultiplexage. Plus de la moitié des lectures n’ont pas trouvé de code-barres correspondant. Le taux d’alignement de 97,29 % concerne les lectures conservées après découpage. Les 94 565 lectures avec un alignement primaire représentent **37,83 % du lot initial**.

Les variants décrivent les régions couvertes par le GBS. SnpEff fournit des prédictions fonctionnelles dont la validation biologique reste à effectuer.

**Analyse de sensibilité.** À paramètres de traitement identiques, l’interprétation des scores en Phred+33 a conduit à 11 228 appels de variants, contre 6 023 en Phred+64. Cet écart souligne la sensibilité des résultats à [l’encodage des scores](#contrôle-de-lencodage-et-filtrage-des-lectures). Le nombre de variants détectés ne permet pas à lui seul de déterminer l’encodage d’origine.

### Qualité des données et contrôles

- **Démultiplexage.** Sabre exige une correspondance exacte. La proportion de lectures sans code reconnu justifie de vérifier la couverture de la table et l’orientation des codes. Les fichiers produits ne suffisent pas à attribuer cette perte à une cause précise.
- **Qualité des bases.** Après découpage, les 48 rapports FastQC valident le contrôle des adaptateurs. Tous signalent un avertissement pour la qualité par base et par lecture. Ces avertissements doivent être pris en compte lors de l’interprétation.

- **Comparaison avant et après découpage.** Le rapport regroupe un contrôle initial du lot complet et 48 contrôles individuels après traitement. Il ne fournit donc pas une comparaison appariée avant et après pour chaque échantillon.
- **Intégrité.** Les 48 BAM ont passé `samtools quickcheck`. L’index BWA a été réutilisé après comparaison des deux fichiers FASTA.

- **Essai indépendant.** Le test synthétique a retrouvé le SNP prévu à la position 501 avec les génotypes attendus. Le test a été répété avec le choix explicite Phred+33. En mode automatique, le contrôle a bien signalé l’ambiguïté de ce jeu synthétique.

### Vérifier une analyse complète

Utiliser le chemin **Sortie** affiché au lancement. Dans cet exemple, `dossier` désigne l’analyse principale conservé localement. Pour une nouvelle exécution, remplacer ce chemin par celui de la nouvelle analyse. Les contrôles des BAM nécessitent les fichiers intermédiaires locaux.

```bash
dossier=results
tail -n 20 "$dossier/journal.log"
cat "$dossier/qc/encodage.tsv"
cat "$dossier/qc/sabre_mqc.tsv"
awk -F '\t' 'NR>1 {n[$2]++} END {for (s in n) print s,n[s]}' "$dossier/echantillons.tsv"
samtools quickcheck -v "$dossier"/alignment/*.bam
bcftools query -l "$dossier/variants.vcf" | wc -l
bcftools view -H "$dossier/variants.vcf" | wc -l
grep '^SN' "$dossier/variants.stats.txt"
```

Pour le lot fourni, vérifier que le statut `inclus` concerne 48 échantillons et que le VCF contient 48 colonnes d’échantillons. Le nombre de lignes de variants doit correspondre à `number of records`. Le contrôle `quickcheck` détecte notamment un en-tête invalide ou une fin de fichier manquante. Il ne vérifie pas chaque alignement.

#### Lire les génotypes

```bash
bcftools query -f '%CHROM\t%POS\t%REF\t%ALT[\t%GT]\n' "$dossier/variants.vcf" | sed -n '1,3p'
```

Les premières colonnes donnent le chromosome, la position à partir de 1, la séquence de référence et les allèles alternatifs. L’ordre des génotypes suit celui de `bcftools query -l`. Pour un site biallélique diploïde, `0/0` indique deux copies de la référence, `0/1` un hétérozygote, `1/1` deux copies de l’allèle alternatif et `./.` un génotype manquant. Le champ FILTER égal à `.` ne garantit pas que le site a passé un filtre de qualité.

#### Conserver la trace d’une exécution

Dans un environnement Conda activé, ces commandes enregistrent les versions réellement utilisées pour une nouvelle analyse. Les exports sont propres à la machine et peuvent contenir des chemins ou des adresses de canaux privés. Les relire avant tout partage.

```bash
conda list --explicit > "$dossier/conda-explicit.txt"
python3 -m pip freeze > "$dossier/pip-freeze.txt"
```

Conserver le journal, les paramètres, la référence exacte, la table des codes-barres et le VCF avec ses statistiques. Les commandes du journal peuvent contenir des chemins personnels.

## 5. Dépannage et références

### Journal et dépannage

Le [Wiki](WIKI.md) reprend les étapes et interprète les avertissements du [journal détaillé](log/pipeline.log). Le fichier `journal.log` de chaque analyse donne accès au journal conservé dans `log/`. Les titres horodatés indiquent l'étape et l'échantillon. Les lignes précédées de `+ ligne` montrent les commandes exécutées. Lire le bilan final, puis remonter à la dernière étape concernée. Les erreurs de syntaxe des arguments ou de détection automatique apparaissent directement dans le terminal.

| Symptôme | Vérification ou action |
|---|---|
| Entrées absentes ou ambiguës | Fournir les quatre chemins explicitement et vérifier les extensions. |
| Outil introuvable ou erreur Java | Activer l'environnement, vérifier `command -v` et `java -version`. |
| Code ou nom en double | Corriger la ligne signalée dans la table et vérifier les noms après retrait des extensions. |
| Beaucoup de lectures non attribuées | Vérifier que la table couvre le lot, que les codes sont en tête de lecture et que leur orientation concorde. Examiner `unknown.fastq`. |
| Avertissement Phred de FastQC | Confirmer l'encodage auprès du fournisseur avant de changer les paramètres. Vérifier les scores du FASTQ source avant conversion. |
| Échantillon exclu | Consulter `echantillons.tsv`, le résumé Cutadapt et le fichier flagstat du lot. |
| Échec de MultiQC | Consulter `log/multiqc.log` pour le mode rapport seul ou le journal principal pour une exécution complète. Vérifier les ZIP, les flagstat et les comptes Sabre. |
| `conda activate` échoue | Initialiser le shell approprié avec `conda init zsh` ou `conda init bash`, puis rouvrir le terminal. |
| Conda ne résout pas les versions | Vérifier `conda info` et l’architecture. Un paquet peut manquer pour la plateforme. Consigner tout changement de version et refaire le test rapide. |
| `zlib.h` absent pendant la compilation | Vérifier les outils Xcode sous macOS ou installer `zlib1g-dev` sous Ubuntu. |
| Erreur liée à `^M` sous Linux | Réenregistrer le script avec des fins de ligne LF et lancer `bash -n codes/pipeline_gbs.sh`. |
| `Encodage ambigu` | Indiquer `PHRED_BASE=33` ou `PHRED_BASE=64` selon la documentation de la plateforme de séquençage. |
| Index incomplet ou FASTA différent | Exécuter `unset INDEX_BWA` avant de relancer pour reconstruire l’index. |
| Espace disque insuffisant | Vérifier `df -h .`, le quota du serveur et la destination des fichiers temporaires. |
| Travail Slurm interrompu | Consulter `log/slurm-<identifiant>.out`, le journal du pipeline et les limites de temps ou de mémoire. |
| Présence de `variants.partial.vcf` | Vérifier l’étape BCFtools et les BAM. Le fichier partiel ne doit pas être utilisé comme résultat final. |

#### Réutiliser les résultats existants

Pour régénérer uniquement le rapport, conserver les archives ZIP FastQC, les fichiers flagstat et le journal d'origine. Cette commande remplace le rapport MultiQC du dossier indiqué.

```bash
bash codes/pipeline_gbs.sh --rapport results
```

Pour réutiliser un index BWA complet et fiable, définir `INDEX_BWA` avec le chemin du FASTA indexé. Le script compare les FASTA octet par octet et vérifie la présence des cinq fichiers d'index. Sans cette variable, il reconstruit l'index.

#### Reprendre après une interruption

Le script ne reprend pas automatiquement au milieu d’un traitement. Si seule la synthèse MultiQC a échoué, conserver les rapports FastQC ZIP, les statistiques flagstat et le journal de cette exécution. Relancer le mode rapport en indiquant les deux chemins si nécessaire.

```bash
bash codes/pipeline_gbs.sh --rapport results log/pipeline.log
```

Pour une erreur plus tôt dans la chaîne, corriger sa cause puis relancer dans un dossier neuf. Si un fichier `variants.vcf` est présent après une erreur de rapport ou d’annotation, vérifier son contenu et ses statistiques avant de le réutiliser.

### Environnement utilisé

L’analyse a été exécutée sous macOS sur un Mac Apple Silicon avec Bash. Le tableau indique les versions relevées dans l’environnement local.

| Outil | Version | Fonction |
|---|---|---|
| [Sabre](https://github.com/najoshi/sabre) | Compilation locale | Démultiplexage |
| [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) | 0.13.0 | Contrôle qualité |
| [Cutadapt](https://cutadapt.readthedocs.io/) | 5.2 | Découpage et filtrage |
| [BWA](https://bio-bwa.sourceforge.net/) | 0.7.19-r1273 | Alignement |
| [SAMtools](https://www.htslib.org/) | 1.25 | Traitement et contrôle des BAM |
| [BCFtools](https://www.htslib.org/) | 1.25 | Appel conjoint et statistiques |
| MultiQC | 1.35 | Rapport global |

### Documentation des outils

- [FastQC](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/) et [MultiQC](https://docs.seqera.io/multiqc/) pour la lecture des rapports.
- [Sabre](https://github.com/najoshi/sabre) et [guide Cutadapt](https://cutadapt.readthedocs.io/en/stable/guide.html) pour le démultiplexage et le découpage.
- [BWA](https://bio-bwa.sourceforge.net/bwa.shtml), [SAMtools](https://www.htslib.org/doc/samtools.html) et [BCFtools](https://www.htslib.org/doc/bcftools.html) pour l’alignement et l’appel de variants.
- [SnpEff](https://pcingola.github.io/SnpEff/) pour l’annotation facultative.

### Utilisation de l’IA

L’assistant Codex a contribué à la révision du script Bash, à la configuration des outils, à la résolution des problèmes de compatibilité avec FastQC et Java, à l’intégration de MultiQC et à la rédaction de ce README. Il a également harmonisé les identifiants du GFF3, réalisé l’annotation SnpEff, exécuté les analyses, préparé le jeu synthétique et comparé les sorties. Les chiffres du soja proviennent des fichiers produits par les logiciels d’analyse. Les données synthétiques servent uniquement à tester le fonctionnement du pipeline.
