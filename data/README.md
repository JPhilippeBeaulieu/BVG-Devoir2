# Données du soja — BVG-7003

**[Télécharger Gmax_275_v2.0.fa (949 Mio)](https://github.com/JPhilippeBeaulieu/BVG-Devoir2/releases/download/reference-v1/Gmax_275_v2.0.fa)** · [Release GitHub](https://github.com/JPhilippeBeaulieu/BVG-Devoir2/releases/tag/reference-v1)

Le FASTA dépasse la taille admise pour un fichier Git ordinaire. Le fichier de la Release est celui de l’analyse originale. Depuis la racine du dépôt, la commande suivante le place dans `data/` et vérifie son empreinte SHA-256 avec Python 3.

```bash
bash data/recuperer_reference.sh
```

Le clone contient déjà les autres entrées nécessaires.

| Fichier | Utilisation |
|---|---|
| [FC20150701_1.fq.gz](FC20150701_1.fq.gz) | 250 000 lectures brutes, à conserver compressées |
| [FC20150701_1.txt](FC20150701_1.txt) | Codes-barres des 48 échantillons |
| [Wm82.a2.v1.gff3.gz](Wm82.a2.v1.gff3.gz) | Modèles de gènes pour SnpEff adaptés aux identifiants du FASTA |

Les index sont reconstruits par le pipeline. Pour reproduire le traitement avec annotation, installer les [dépendances](../README.md#installation-des-logiciels), puis lancer depuis la racine du dépôt la commande suivante.

```bash
PHRED_BASE=64 ANNOTATION_GFF3=data/Wm82.a2.v1.gff3.gz bash codes/pipeline_gbs.sh
```

L’encodage Phred+64 reste une hypothèse. Voir le [journal de bord](../WIKI.md).
