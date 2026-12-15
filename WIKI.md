# Journal de bord du pipeline GBS

**BVG-7003 · Devoir 2 · Soja (*Glycine max*) · 15 décembre 2026**

[README](README.md) · [Journal du pipeline](log/pipeline.log) · [Journal de SnpEff](log/annotation.log) · [Rapport MultiQC](results/multiqc_report.html) · [Rapport SnpEff](results/snpeff.html)

## Provenance des données

L’analyse principale et sa vérification utilisent les fichiers de `data/`. Aucune lecture synthétique ne figure dans le VCF du soja.

| Fichier source | Rôle |
|---|---|
| `FC20150701_1.fq.gz` | 250 000 lectures de séquençage |
| `FC20150701_1.txt` | Codes-barres des 48 échantillons |
| `Gmax_275_v2.0.fa` | Référence utilisée pour les alignements et l’appel conjoint |
| `Wm82.a2.v1.gff3.gz` | Modèles de gènes harmonisés avec les identifiants du FASTA pour SnpEff |

Les chemins absolus consignés dans les journaux correspondent à l’emplacement des fichiers au moment du calcul. Le dossier de sortie initial `results/phred64/` a ensuite été renommé `results/`. Les journaux d’origine sont conservés localement. Dans les copies publiées, le chemin personnel du projet est remplacé par un point.

## Chronologie de l’analyse principale

Les heures locales proviennent des deux journaux d’exécution. L’annotation a été réalisée séparément sur le VCF obtenu à 10 h 26.

| Heure | Étape et objectif | Résultat observé |
|---|---|---|
| 10 h 24 min 37 s | Contrôler les entrées et la table | 48 associations code-barres–échantillon acceptées |
| 10 h 24 min 37 s | Examiner la qualité du FASTQ | ASCII 68 à 99. Conversion d’une copie de Phred+64 vers Phred+33 |
| 10 h 24 min 38 s | Évaluer le lot brut avec FastQC | Un rapport avant démultiplexage |
| 10 h 24 min 40 s | Séparer les lectures avec Sabre | 108 328 attribuées et 141 672 non attribuées |
| 10 h 24 min 41 s | Préparer la référence | FASTA local vérifié avant réutilisation de l’index BWA |
| 10 h 24 min 47 s | Découper et filtrer avec Cutadapt, puis contrôler chaque lot | 97 201 lectures conservées après application de Q20 et du minimum de 50 bases |
| À partir de 10 h 24 min 49 s | Aligner avec BWA-MEM, trier, contrôler et indexer avec SAMtools | 94 565 alignements primaires, 48 BAM et leurs index CSI |
| 10 h 26 min 25 s | Appeler les variants diploïdes avec BCFtools | 4 946 SNP et 1 077 indels dans le [VCF](results/variants.vcf) |
| 10 h 26 min 36 s | Regrouper les contrôles avec MultiQC | 49 rapports FastQC, 48 rapports flagstat et le bilan Sabre |
| 10 h 26 min 37 s | Vérifier le bilan | 48 échantillons inclus, 6 023 sites, durée de 120 s |
| 11 h 06 min 04 s à 11 h 07 min 07 s | Construire la base SnpEff et annoter le VCF | 6 023 sites annotés. Les génotypes et l’ordre des échantillons ont été conservés |

## Avertissements et interprétation

| Observation | Interprétation et contrôle à effectuer |
|---|---|
| Encodage non documenté | Les scores correspondent à Q4–Q35 avec Phred+64 et à Q35–Q66 avec Phred+33. Les documents disponibles ne confirment pas le décalage. Consulter les métadonnées de production avant de conclure. |
| 56,67 % de lectures non attribuées | Sabre exige une correspondance exacte. Vérifier la couverture du lot par la table, le début des lectures et l’orientation des codes. Conserver `unknown.fastq` pour l’examen. |
| Adaptateur souvent précédé de G | Cutadapt signale une possible séquence incomplète pour les 48 lots. L’adaptateur du cours, `AGATCGGAA`, a été conservé. Vérifier le protocole de préparation avant de modifier sa séquence. |
| FastQC après découpage | Les 48 lots passent le contrôle des adaptateurs. Tous déclenchent un avertissement de qualité par base et par lecture. Le contrôle de composition par position échoue pour 48 lots et celui des séquences surreprésentées pour 46. Examiner les profils et la spécificité de la librairie GBS. |
| Contrôle de l’alignement | 97,29 % des lectures conservées ont un alignement primaire. Ce taux représente 37,83 % du lot brut. Un contrôle d’intégrité du BAM ne garantit pas l’exactitude de chaque alignement. |
| Modèles de transcrits | 1 310 sites concernent au moins un transcrit sans codon de départ ou de fin identifié. Les avertissements de limites d’exons touchent 40 sites. Ces catégories peuvent se recouper. |
| 509 sites classés HIGH | Il s’agit d’impacts prédits sur des appels bruts. Examiner la profondeur, les alignements et les modèles de gènes avant une interprétation fonctionnelle. |

### Contrôle complémentaire de l’encodage

Un contrôle exploratoire sur le FASTQ d’origine a comparé les sept bases disponibles après la première occurrence exacte de `AGATCGGAA` à la suite présumée `GAGCGGG`, position par position. Les proportions de discordances diminuent quand le score augmente.

| Codes ASCII | Bases différentes / bases comparées | Proportion |
|---|---:|---:|
| 68–78 | 4 592 / 37 964 | 12,10 % |
| 79–88 | 5 236 / 276 936 | 1,89 % |
| 89–99 | 1 554 / 450 835 | 0,34 % |

Ce constat est compatible avec l’hypothèse Phred+64. Le motif peut aussi apparaître hors de l’adaptateur et sa séquence complète n’a pas été certifiée. Ces discordances ne constituent donc pas une mesure directe du taux d’erreur. La comparaison des deux encodages est présentée dans le [README](README.md#interprétation-des-résultats).

## Diagnostic en cas d’échec

1. Relever dans le terminal le chemin de la sortie et du journal de l’exécution concernée. Le journal racine peut correspondre à une exécution antérieure.
2. Rechercher le dernier titre horodaté et la commande qui précède le message d’erreur. Les lignes `+ ligne` sont des traces Bash. Le libellé Cutadapt `No. of allowed errors` indique une tolérance de correspondance.
3. Vérifier le [statut des échantillons](results/echantillons.tsv) et les [statistiques du VCF](results/variants.stats.txt). Un VCF portant le suffixe `.partial.vcf` est provisoire.
4. Pour une erreur de synthèse, réutiliser les rapports existants avec `--rapport`. Pour une erreur d’annotation, contrôler les noms de séquences et les coordonnées du GFF3 avant de relancer `--annoter`. Les autres erreurs nécessitent une nouvelle exécution dans un dossier distinct.

Les [instructions de dépannage](README.md#journal-et-dépannage) précisent les commandes et les prérequis de chaque reprise.

## Vérification de la reproductibilité

Le 15 décembre 2026, une nouvelle installation a été créée depuis [environment.yml](environment.yml) sous macOS Apple Silicon. Sabre a été recompilé à partir de la révision indiquée dans le README. Le script a été copié seul dans un dossier de test, sans `.outils/` ni `.multiqc/`. Le PATH initial était limité aux utilitaires système avant activation de Conda. Les paquets Python personnels ont été désactivés.

| Contrôle | Résultat |
|---|---|
| Test synthétique indépendant | Un SNP T → A à la position 501, génotypes 0/0 et 1/1. Index BWA reconstruit. |
| Données du soja | Comparaison octet par octet réussie pour les quatre copies provenant de `data/` et pour le FASTA de travail. |
| Index du soja | Réutilisation de l’index BWA déjà produit dans `results/reference/` après comparaison du FASTA. Aucun index extrait de l’archive du cours. |
| Exécution intégrée | Du FASTQ à MultiQC, annotation SnpEff comprise, de 11 h 14 min 06 s à 11 h 17 min 12 s, soit 186 s. |
| Alignements | 48 BAM vérifiés avec SAMtools, 48 rapports FastQC après découpage. |
| Comparaison des VCF | Pour chacun des deux VCF, la ligne des noms de colonnes et les 6 023 enregistrements sont identiques à ceux de la remise. Les lignes de métadonnées commençant par `##` ont été exclues. |
| Autres sorties | Tableaux d’impacts et d’annotations, statuts des échantillons, contrôle d’encodage et bilan Sabre identiques. Rapports MultiQC et SnpEff générés. |

La reproduction confirme que les mêmes entrées et paramètres donnent les mêmes appels sur le Mac testé. Elle ne permet pas de déduire l’encodage d’origine ni de garantir une installation sur un autre système d’exploitation.

## Contrôle global complémentaire

Le [FastQC après découpage](results/trimmed_fastqc.html) a été généré à partir des 48 fichiers de lectures filtrées de l’analyse principale. Il réunit 97 201 lectures de 50 à 185 bases. Le [journal complémentaire](log/fastqc_global.log) consigne ce calcul réalisé après l’exécution initiale. Le script le reproduit désormais automatiquement. Ce rapport reste séparé de MultiQC pour éviter de compter deux fois les mêmes lectures.
