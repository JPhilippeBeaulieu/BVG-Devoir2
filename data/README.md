# Données du soja — BVG-7003

**[Télécharger Gmax_275_v2.0.fa (949 Mio)](https://github.com/JPhilippeBeaulieu/BVG-Devoir2/releases/download/reference-v1/Gmax_275_v2.0.fa)** · [Release GitHub](https://github.com/JPhilippeBeaulieu/BVG-Devoir2/releases/tag/reference-v1)

Le FASTA et les index `.pac` et `.sa` sont suivis par [Git LFS](https://git-lfs.com/). Pour récupérer les trois fichiers, installer Git LFS et exécuter `git lfs pull` à la racine du clone. Sans Git LFS, le script suivant remplace le pointeur du FASTA par le fichier vérifié. Le fichier de la Release est celui de l’analyse originale. Depuis la racine du dépôt, la commande suivante le place dans `data/` et vérifie son empreinte SHA-256 avec Python 3.

```bash
bash data/recuperer_reference.sh
```

Le clone contient déjà les autres entrées nécessaires.

| Fichier | Utilisation |
|---|---|
| [FC20150701_1.fq.gz](FC20150701_1.fq.gz) | 250 000 lectures brutes, à conserver compressées |
| [FC20150701_1.txt](FC20150701_1.txt) | Codes-barres des 48 échantillons |
| [Wm82.a2.v1.gff3.gz](Wm82.a2.v1.gff3.gz) | Modèles de gènes pour SnpEff adaptés aux identifiants du FASTA |

### Fichiers sources supplémentaires

- [GFF3 original LegumeInfo](glyma.Wm82.gnm2.ann1.RVB6.gene_models_main.gff3.gz) et [correspondance des identifiants](annotation/identifiants.tsv). SnpEff utilise la copie harmonisée `Wm82.a2.v1.gff3.gz`.
- [Génome FASTA](Gmax_275_v2.0.fa) et index fournis à l’origine [AMB](Gmax_275_v2.0.fa.amb), [ANN](Gmax_275_v2.0.fa.ann), [FAI](Gmax_275_v2.0.fa.fai), [PAC](Gmax_275_v2.0.fa.pac) et [SA](Gmax_275_v2.0.fa.sa).

**Ne pas utiliser les cinq anciens index pour analyser ce FASTA.** L’index FAI indique 80 bases par ligne au lieu de 60 et l’index ANN indique 978 495 272 bases au lieu de 978 491 270. Les fichiers sont conservés pour documenter les données reçues. Le pipeline copie le FASTA seul puis reconstruit les index dans la sortie de l’analyse. Ne pas définir `INDEX_BWA` avec le chemin du FASTA de `data/`.

 Pour reproduire le traitement avec annotation, installer les [dépendances](../README.md#installation-des-logiciels), puis lancer depuis la racine du dépôt la commande suivante.

```bash
PHRED_BASE=64 ANNOTATION_GFF3=data/Wm82.a2.v1.gff3.gz bash codes/pipeline_gbs.sh
```

L’encodage Phred+64 reste une hypothèse. Voir le [journal de bord](../WIKI.md).
