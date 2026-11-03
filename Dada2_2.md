SUBRA Ileana Script Dada2/ Phyloseq
================

``` r
library(dada2) # On charge Dada2
```

    ## Loading required package: Rcpp

``` r
path <- "~/Dada2/MiSeq_SOP" # On défini le chemin où se trouve nos données.
list.files(path) # Pour afficher nos fichiers.
```

    ##  [1] "F3D0_S188_L001_R1_001.fastq"   "F3D0_S188_L001_R2_001.fastq"  
    ##  [3] "F3D1_S189_L001_R1_001.fastq"   "F3D1_S189_L001_R2_001.fastq"  
    ##  [5] "F3D141_S207_L001_R1_001.fastq" "F3D141_S207_L001_R2_001.fastq"
    ##  [7] "F3D142_S208_L001_R1_001.fastq" "F3D142_S208_L001_R2_001.fastq"
    ##  [9] "F3D143_S209_L001_R1_001.fastq" "F3D143_S209_L001_R2_001.fastq"
    ## [11] "F3D144_S210_L001_R1_001.fastq" "F3D144_S210_L001_R2_001.fastq"
    ## [13] "F3D145_S211_L001_R1_001.fastq" "F3D145_S211_L001_R2_001.fastq"
    ## [15] "F3D146_S212_L001_R1_001.fastq" "F3D146_S212_L001_R2_001.fastq"
    ## [17] "F3D147_S213_L001_R1_001.fastq" "F3D147_S213_L001_R2_001.fastq"
    ## [19] "F3D148_S214_L001_R1_001.fastq" "F3D148_S214_L001_R2_001.fastq"
    ## [21] "F3D149_S215_L001_R1_001.fastq" "F3D149_S215_L001_R2_001.fastq"
    ## [23] "F3D150_S216_L001_R1_001.fastq" "F3D150_S216_L001_R2_001.fastq"
    ## [25] "F3D2_S190_L001_R1_001.fastq"   "F3D2_S190_L001_R2_001.fastq"  
    ## [27] "F3D3_S191_L001_R1_001.fastq"   "F3D3_S191_L001_R2_001.fastq"  
    ## [29] "F3D5_S193_L001_R1_001.fastq"   "F3D5_S193_L001_R2_001.fastq"  
    ## [31] "F3D6_S194_L001_R1_001.fastq"   "F3D6_S194_L001_R2_001.fastq"  
    ## [33] "F3D7_S195_L001_R1_001.fastq"   "F3D7_S195_L001_R2_001.fastq"  
    ## [35] "F3D8_S196_L001_R1_001.fastq"   "F3D8_S196_L001_R2_001.fastq"  
    ## [37] "F3D9_S197_L001_R1_001.fastq"   "F3D9_S197_L001_R2_001.fastq"  
    ## [39] "filtered"                      "HMP_MOCK.v35.fasta"           
    ## [41] "Mock_S280_L001_R1_001.fastq"   "Mock_S280_L001_R2_001.fastq"  
    ## [43] "mouse.dpw.metadata"            "mouse.time.design"            
    ## [45] "stability.batch"               "stability.files"

On définit nos reads Forwards et Reverse dans les fichiers fastq

``` r
# Pour les fichiers Forward
fnFs <- sort(list.files(path, pattern="_R1_001.fastq", full.names = TRUE))

# Pour les fichiers Reverse
fnRs <- sort(list.files(path, pattern="_R2_001.fastq", full.names = TRUE))

# Extract sample names, assuming filenames have format: SAMPLENAME_XXX.fastq
sample.names <- sapply(strsplit(basename(fnFs), "_"), `[`, 1)
```

On réalise des graphiques pour déterminer la qualité des séquences :
ligne verte = moyenne des scores de qualité pour les 7793 séquences pour
chaque position. Généralement on prends la limite à 30, ce qui
correspond à une probabilité d’erreur de 0.1%. En dessous le risque
d’erreur de séquençage augmente trop (20=1%).

``` r
# Pour les séquences Forward
plotQualityProfile(fnFs[1:2])
```

![](Dada2_2_files/figure-gfm/unnamed-chunk-4-1.png)<!-- -->

``` r
# Pour les séquences Reverse
plotQualityProfile(fnRs[1:2])
```

![](Dada2_2_files/figure-gfm/unnamed-chunk-4-2.png)<!-- -->

On se sert de nos scores de qualité pour réaliser une troncature de nos
séquences de sortes à ce qu’elles se chevauchent et que la probabilité
d’erreur soit peu élevée.

``` r
# On crée un chemin qui mène au dossier où sont les fichiers filtrés.
filtFs <- file.path(path, "filtered", paste0(sample.names, "_F_filt.fastq.gz"))
filtRs <- file.path(path, "filtered", paste0(sample.names, "_R_filt.fastq.gz"))

# On identifie les fichiers filtrés selon qu'ils correspondent aux séquences Forward ou Reverse.
names(filtFs) <- sample.names
names(filtRs) <- sample.names
```

``` r
# On crée le filtre pour nos séquences avec les longueurs déterminées grâce aux scores de qualité.
out <- filterAndTrim(fnFs, filtFs, fnRs, filtRs, truncLen=c(240,160),
              maxN=0, maxEE=c(2,2), truncQ=2, rm.phix=TRUE,
              compress=TRUE, multithread=FALSE) # On Windows set multithread=FALSE (only needed for filterAndTrim)
head(out)
```

    ##                               reads.in reads.out
    ## F3D0_S188_L001_R1_001.fastq       7793      7113
    ## F3D1_S189_L001_R1_001.fastq       5869      5299
    ## F3D141_S207_L001_R1_001.fastq     5958      5463
    ## F3D142_S208_L001_R1_001.fastq     3183      2914
    ## F3D143_S209_L001_R1_001.fastq     3178      2941
    ## F3D144_S210_L001_R1_001.fastq     4827      4312

``` r
# Nos fichiers retenus sont alors envoyés dans la dossier filtré.
```

On se sert de Dada2 pour estimer les erreurs de séquençage sur les
fichiers filtrés. Cela permet de faire la différence entre des erreurs
de séquençage et de vraies différences biologiques.

``` r
# Pour les fichiers Forward
errF <- learnErrors(filtFs, multithread=TRUE)
```

    ## 33514080 total bases in 139642 reads from 20 samples will be used for learning the error rates.

``` r
# Pour les fichiers Reverse
errR <- learnErrors(filtRs, multithread=TRUE)
```

    ## 22342720 total bases in 139642 reads from 20 samples will be used for learning the error rates.

On peut ensuite visualiser les résultats du modèle d’erreurs.

``` r
plotErrors(errF, nominalQ=TRUE)
```

    ## Warning in scale_y_log10(): log-10 transformation introduced infinite values.

    ## Warning: Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).
    ## Removed 164 rows containing missing values or values outside the scale range
    ## (`geom_line()`).

![](Dada2_2_files/figure-gfm/unnamed-chunk-9-1.png)<!-- -->

On applique alors le modèle à nos données

``` r
# Pour les séquences Forward
dadaFs <- dada(filtFs, err=errF, multithread=TRUE)
```

    ## Sample 1 - 7113 reads in 1979 unique sequences.
    ## Sample 2 - 5299 reads in 1639 unique sequences.
    ## Sample 3 - 5463 reads in 1477 unique sequences.
    ## Sample 4 - 2914 reads in 904 unique sequences.
    ## Sample 5 - 2941 reads in 939 unique sequences.
    ## Sample 6 - 4312 reads in 1267 unique sequences.
    ## Sample 7 - 6741 reads in 1756 unique sequences.
    ## Sample 8 - 4560 reads in 1438 unique sequences.
    ## Sample 9 - 15637 reads in 3590 unique sequences.
    ## Sample 10 - 11413 reads in 2762 unique sequences.
    ## Sample 11 - 12017 reads in 3021 unique sequences.
    ## Sample 12 - 5032 reads in 1566 unique sequences.
    ## Sample 13 - 18075 reads in 3707 unique sequences.
    ## Sample 14 - 6250 reads in 1479 unique sequences.
    ## Sample 15 - 4052 reads in 1195 unique sequences.
    ## Sample 16 - 7369 reads in 1832 unique sequences.
    ## Sample 17 - 4765 reads in 1183 unique sequences.
    ## Sample 18 - 4871 reads in 1382 unique sequences.
    ## Sample 19 - 6504 reads in 1709 unique sequences.
    ## Sample 20 - 4314 reads in 897 unique sequences.

``` r
# Pour les séquences Reverse
dadaRs <- dada(filtRs, err=errR, multithread=TRUE)
```

    ## Sample 1 - 7113 reads in 1660 unique sequences.
    ## Sample 2 - 5299 reads in 1349 unique sequences.
    ## Sample 3 - 5463 reads in 1335 unique sequences.
    ## Sample 4 - 2914 reads in 853 unique sequences.
    ## Sample 5 - 2941 reads in 880 unique sequences.
    ## Sample 6 - 4312 reads in 1286 unique sequences.
    ## Sample 7 - 6741 reads in 1803 unique sequences.
    ## Sample 8 - 4560 reads in 1265 unique sequences.
    ## Sample 9 - 15637 reads in 3414 unique sequences.
    ## Sample 10 - 11413 reads in 2522 unique sequences.
    ## Sample 11 - 12017 reads in 2771 unique sequences.
    ## Sample 12 - 5032 reads in 1415 unique sequences.
    ## Sample 13 - 18075 reads in 3290 unique sequences.
    ## Sample 14 - 6250 reads in 1390 unique sequences.
    ## Sample 15 - 4052 reads in 1134 unique sequences.
    ## Sample 16 - 7369 reads in 1635 unique sequences.
    ## Sample 17 - 4765 reads in 1084 unique sequences.
    ## Sample 18 - 4871 reads in 1161 unique sequences.
    ## Sample 19 - 6504 reads in 1502 unique sequences.
    ## Sample 20 - 4314 reads in 732 unique sequences.

``` r
# Nous permet de regarder le résultat du premier échantillon
dadaFs[[1]]
```

    ## dada-class: object describing DADA2 denoising results
    ## 128 sequence variants were inferred from 1979 input unique sequences.
    ## Key parameters: OMEGA_A = 1e-40, OMEGA_C = 1e-40, BAND_SIZE = 16

On peut alors fuisonner les séquences Forward et Reverse filtrées selon
leurs régions de chevauchement.

``` r
mergers <- mergePairs(dadaFs, filtFs, dadaRs, filtRs, verbose=TRUE)
```

    ## 6540 paired-reads (in 107 unique pairings) successfully merged out of 6891 (in 197 pairings) input.

    ## 5028 paired-reads (in 101 unique pairings) successfully merged out of 5190 (in 157 pairings) input.

    ## 4986 paired-reads (in 81 unique pairings) successfully merged out of 5267 (in 166 pairings) input.

    ## 2595 paired-reads (in 52 unique pairings) successfully merged out of 2754 (in 108 pairings) input.

    ## 2553 paired-reads (in 60 unique pairings) successfully merged out of 2785 (in 119 pairings) input.

    ## 3646 paired-reads (in 55 unique pairings) successfully merged out of 4109 (in 157 pairings) input.

    ## 6079 paired-reads (in 81 unique pairings) successfully merged out of 6514 (in 198 pairings) input.

    ## 3968 paired-reads (in 91 unique pairings) successfully merged out of 4388 (in 187 pairings) input.

    ## 14233 paired-reads (in 143 unique pairings) successfully merged out of 15355 (in 352 pairings) input.

    ## 10528 paired-reads (in 120 unique pairings) successfully merged out of 11165 (in 278 pairings) input.

    ## 11154 paired-reads (in 137 unique pairings) successfully merged out of 11797 (in 298 pairings) input.

    ## 4349 paired-reads (in 85 unique pairings) successfully merged out of 4802 (in 179 pairings) input.

    ## 17431 paired-reads (in 153 unique pairings) successfully merged out of 17812 (in 272 pairings) input.

    ## 5850 paired-reads (in 81 unique pairings) successfully merged out of 6095 (in 159 pairings) input.

    ## 3716 paired-reads (in 86 unique pairings) successfully merged out of 3894 (in 147 pairings) input.

    ## 6865 paired-reads (in 99 unique pairings) successfully merged out of 7191 (in 187 pairings) input.

    ## 4426 paired-reads (in 67 unique pairings) successfully merged out of 4603 (in 127 pairings) input.

    ## 4576 paired-reads (in 101 unique pairings) successfully merged out of 4739 (in 174 pairings) input.

    ## 6092 paired-reads (in 109 unique pairings) successfully merged out of 6315 (in 173 pairings) input.

    ## 4269 paired-reads (in 20 unique pairings) successfully merged out of 4281 (in 28 pairings) input.

``` r
# On peut observer le résultat pour le premier échantillon
head(mergers[[1]])
```

    ##                                                                                                                                                                                                                                                       sequence
    ## 1 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGCAGGCGGAAGATCAAGTCAGCGGTAAAATTGAGAGGCTCAACCTCTTCGAGCCGTTGAAACTGGTTTTCTTGAGTGAGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCATACCGGCGCTCAACTGACGCTCATGCACGAAAGTGTGGGTATCGAACAGG
    ## 2 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGCCTGCCAAGTCAGCGGTAAAATTGCGGGGCTCAACCCCGTACAGCCGTTGAAACTGCCGGGCTCGAGTGGGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACCCCGATTGCGAAGGCAGCATACCGGCGCCCTACTGACGCTGAGGCACGAAAGTGCGGGGATCAAACAGG
    ## 3 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGGCTGTTAAGTCAGCGGTCAAATGTCGGGGCTCAACCCCGGCCTGCCGTTGAAACTGGCGGCCTCGAGTGGGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCATACCGGCGCCCGACTGACGCTGAGGCACGAAAGCGTGGGTATCGAACAGG
    ## 4 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGGCTTTTAAGTCAGCGGTAAAAATTCGGGGCTCAACCCCGTCCGGCCGTTGAAACTGGGGGCCTTGAGTGGGCGAGAAGAAGGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACCCCGATTGCGAAGGCAGCCTTCCGGCGCCCTACTGACGCTGAGGCACGAAAGTGCGGGGATCGAACAGG
    ## 5 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGCAGGCGGACTCTCAAGTCAGCGGTCAAATCGCGGGGCTCAACCCCGTTCCGCCGTTGAAACTGGGAGCCTTGAGTGCGCGAGAAGTAGGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCCTACCGGCGCGCAACTGACGCTCATGCACGAAAGCGTGGGTATCGAACAGG
    ## 6 TACGGAGGATGCGAGCGTTATCCGGATTTATTGGGTTTAAAGGGTGCGTAGGCGGGATGCCAAGTCAGCGGTAAAAAAGCGGTGCTCAACGCCGTCGAGCCGTTGAAACTGGCGTTCTTGAGTGGGCGAGAAGTATGCGGAATGCGTGGTGTAGCGGTGAAATGCATAGATATCACGCAGAACTCCGATTGCGAAGGCAGCATACCGGCGCCCTACTGACGCTGAGGCACGAAAGCGTGGGTATCGAACAGG
    ##   abundance forward reverse nmatch nmismatch nindel prefer accept
    ## 1       579       1       1    148         0      0      1   TRUE
    ## 2       470       2       2    148         0      0      2   TRUE
    ## 3       449       3       4    148         0      0      1   TRUE
    ## 4       430       4       3    148         0      0      2   TRUE
    ## 5       345       5       6    148         0      0      1   TRUE
    ## 6       282       6       5    148         0      0      2   TRUE

On crée alors un tableau de séquences pour voir le nombre lecture de
chacune des séquences pour chaque échantillon.

``` r
seqtab <- makeSequenceTable(mergers)

# On regarde alors les dimensions du tableau 
dim(seqtab)
```

    ## [1]  20 293

``` r
# On regarde la distribution de la longueur des séquence, c'est-à-dire le nombre de séquence pour chaque longueur obtenue
table(nchar(getSequences(seqtab)))
```

    ## 
    ## 251 252 253 254 255 
    ##   1  88 196   6   2

On peut retirer les chimères produite lors de la PCR. Elles sont
identifiée par la méthode consensus qui compare les résultats des
échantillons entre eux.

``` r
seqtab.nochim <- removeBimeraDenovo(seqtab, method="consensus", multithread=TRUE, verbose=TRUE)
```

    ## Identified 61 bimeras out of 293 input sequences.

``` r
dim(seqtab.nochim)
```

    ## [1]  20 232

On calcul alors la proportion de séquences conservées après élimination
des chimères. Plus une valeur est proche de 1 plus les séquences ont été
conservées et donc moins de chimères ont été détectées.

``` r
sum(seqtab.nochim)/sum(seqtab)
```

    ## [1] 0.9640374

``` r
#Ici notre score est de 0.9627 soit 96.27% donc peut de chimères ont été détectées.
```

On extrait le nombre de séquences uniques détectées dans Dada2

``` r
getN <- function(x) sum(getUniques(x))

# On réalise un tableau répertoriant les différentes séquences conervées au fur et à mesure des différents tests. Cela nous permet de voir si nos coniditions n'étaient pas trop strictes par exemple.
track <- cbind(out, sapply(dadaFs, getN), sapply(dadaRs, getN), sapply(mergers, getN), rowSums(seqtab.nochim))

# Chaque colonne comporte le nom du "test" (séquences de base = input, séquences filtrées= filtered...)

colnames(track) <- c("input", "filtered", "denoisedF", "denoisedR", "merged", "nonchim")
# Chaque ligne aura le nom de la séquence concernée
rownames(track) <- sample.names

# on affiche les premières lignes du tableau
head(track)
```

    ##        input filtered denoisedF denoisedR merged nonchim
    ## F3D0    7793     7113      6976      6979   6540    6528
    ## F3D1    5869     5299      5227      5239   5028    5017
    ## F3D141  5958     5463      5331      5357   4986    4863
    ## F3D142  3183     2914      2799      2830   2595    2521
    ## F3D143  3178     2941      2822      2868   2553    2519
    ## F3D144  4827     4312      4151      4228   3646    3507

On télécharge ensuite la base Silva pour attribuer un genre à nos
échantillons.

``` bash
wget https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz
```

    ## --2026-11-03 07:37:14--  https://zenodo.org/records/14169026/files/silva_nr99_v138.2_toGenus_trainset.fa.gz
    ## Resolving zenodo.org (zenodo.org)... 188.185.40.132, 188.185.42.113, 188.185.51.60, ...
    ## Connecting to zenodo.org (zenodo.org)|188.185.40.132|:443... connected.
    ## HTTP request sent, awaiting response... 200 OK
    ## Length: 139996892 (134M) [application/octet-stream]
    ## Saving to: ‘silva_nr99_v138.2_toGenus_trainset.fa.gz.13’
    ## 
    ##      0K .......... .......... .......... .......... ..........  0% 1.70M 78s
    ##     50K .......... .......... .......... .......... ..........  0% 16.1M 43s
    ##    100K .......... .......... .......... .......... ..........  0% 30.3M 30s
    ##    150K .......... .......... .......... .......... ..........  0% 20.3M 24s
    ##    200K .......... .......... .......... .......... ..........  0% 14.5M 21s
    ##    250K .......... .......... .......... .......... ..........  0% 46.1M 18s
    ##    300K .......... .......... .......... .......... ..........  0% 13.1M 17s
    ##    350K .......... .......... .......... .......... ..........  0% 23.4M 16s
    ##    400K .......... .......... .......... .......... ..........  0% 29.1M 14s
    ##    450K .......... .......... .......... .......... ..........  0% 16.7M 14s
    ##    500K .......... .......... .......... .......... ..........  0% 87.3M 13s
    ##    550K .......... .......... .......... .......... ..........  0% 14.6M 12s
    ##    600K .......... .......... .......... .......... ..........  0% 13.1M 12s
    ##    650K .......... .......... .......... .......... ..........  0% 16.2M 12s
    ##    700K .......... .......... .......... .......... ..........  0% 15.0M 12s
    ##    750K .......... .......... .......... .......... ..........  0% 75.3M 11s
    ##    800K .......... .......... .......... .......... ..........  0% 11.6M 11s
    ##    850K .......... .......... .......... .......... ..........  0%  102M 11s
    ##    900K .......... .......... .......... .......... ..........  0% 14.6M 10s
    ##    950K .......... .......... .......... .......... ..........  0% 14.6M 10s
    ##   1000K .......... .......... .......... .......... ..........  0% 37.1M 10s
    ##   1050K .......... .......... .......... .......... ..........  0% 17.8M 10s
    ##   1100K .......... .......... .......... .......... ..........  0% 54.6M 10s
    ##   1150K .......... .......... .......... .......... ..........  0% 15.1M 10s
    ##   1200K .......... .......... .......... .......... ..........  0% 53.5M 9s
    ##   1250K .......... .......... .......... .......... ..........  0% 17.4M 9s
    ##   1300K .......... .......... .......... .......... ..........  0% 55.2M 9s
    ##   1350K .......... .......... .......... .......... ..........  1% 14.2M 9s
    ##   1400K .......... .......... .......... .......... ..........  1% 53.2M 9s
    ##   1450K .......... .......... .......... .......... ..........  1% 16.3M 9s
    ##   1500K .......... .......... .......... .......... ..........  1% 14.4M 9s
    ##   1550K .......... .......... .......... .......... ..........  1% 53.7M 9s
    ##   1600K .......... .......... .......... .......... ..........  1% 14.0M 9s
    ##   1650K .......... .......... .......... .......... ..........  1% 14.7M 9s
    ##   1700K .......... .......... .......... .......... ..........  1% 70.7M 8s
    ##   1750K .......... .......... .......... .......... ..........  1% 17.2M 8s
    ##   1800K .......... .......... .......... .......... ..........  1% 12.7M 8s
    ##   1850K .......... .......... .......... .......... ..........  1% 68.8M 8s
    ##   1900K .......... .......... .......... .......... ..........  1% 15.2M 8s
    ##   1950K .......... .......... .......... .......... ..........  1% 15.4M 8s
    ##   2000K .......... .......... .......... .......... ..........  1% 72.3M 8s
    ##   2050K .......... .......... .......... .......... ..........  1% 14.7M 8s
    ##   2100K .......... .......... .......... .......... ..........  1% 14.3M 8s
    ##   2150K .......... .......... .......... .......... ..........  1% 49.7M 8s
    ##   2200K .......... .......... .......... .......... ..........  1% 16.8M 8s
    ##   2250K .......... .......... .......... .......... ..........  1% 36.5M 8s
    ##   2300K .......... .......... .......... .......... ..........  1% 14.5M 8s
    ##   2350K .......... .......... .......... .......... ..........  1% 50.9M 8s
    ##   2400K .......... .......... .......... .......... ..........  1% 16.4M 8s
    ##   2450K .......... .......... .......... .......... ..........  1% 64.5M 8s
    ##   2500K .......... .......... .......... .......... ..........  1% 13.4M 8s
    ##   2550K .......... .......... .......... .......... ..........  1% 99.4M 8s
    ##   2600K .......... .......... .......... .......... ..........  1% 15.1M 8s
    ##   2650K .......... .......... .......... .......... ..........  1% 13.1M 8s
    ##   2700K .......... .......... .......... .......... ..........  2% 76.4M 8s
    ##   2750K .......... .......... .......... .......... ..........  2% 11.6M 8s
    ##   2800K .......... .......... .......... .......... ..........  2%  100M 7s
    ##   2850K .......... .......... .......... .......... ..........  2% 13.1M 8s
    ##   2900K .......... .......... .......... .......... ..........  2% 98.5M 7s
    ##   2950K .......... .......... .......... .......... ..........  2% 10.5M 7s
    ##   3000K .......... .......... .......... .......... ..........  2% 58.7M 7s
    ##   3050K .......... .......... .......... .......... ..........  2% 11.2M 7s
    ##   3100K .......... .......... .......... .......... ..........  2% 68.8M 7s
    ##   3150K .......... .......... .......... .......... ..........  2% 14.3M 7s
    ##   3200K .......... .......... .......... .......... ..........  2% 66.3M 7s
    ##   3250K .......... .......... .......... .......... ..........  2% 14.3M 7s
    ##   3300K .......... .......... .......... .......... ..........  2% 68.9M 7s
    ##   3350K .......... .......... .......... .......... ..........  2% 11.8M 7s
    ##   3400K .......... .......... .......... .......... ..........  2% 59.2M 7s
    ##   3450K .......... .......... .......... .......... ..........  2% 16.2M 7s
    ##   3500K .......... .......... .......... .......... ..........  2% 15.8M 7s
    ##   3550K .......... .......... .......... .......... ..........  2% 17.4M 7s
    ##   3600K .......... .......... .......... .......... ..........  2% 41.0M 7s
    ##   3650K .......... .......... .......... .......... ..........  2% 15.0M 7s
    ##   3700K .......... .......... .......... .......... ..........  2% 70.4M 7s
    ##   3750K .......... .......... .......... .......... ..........  2% 14.7M 7s
    ##   3800K .......... .......... .......... .......... ..........  2% 13.7M 7s
    ##   3850K .......... .......... .......... .......... ..........  2% 16.2M 7s
    ##   3900K .......... .......... .......... .......... ..........  2% 55.3M 7s
    ##   3950K .......... .......... .......... .......... ..........  2% 14.5M 7s
    ##   4000K .......... .......... .......... .......... ..........  2% 16.5M 7s
    ##   4050K .......... .......... .......... .......... ..........  2% 45.5M 7s
    ##   4100K .......... .......... .......... .......... ..........  3% 14.3M 7s
    ##   4150K .......... .......... .......... .......... ..........  3% 54.0M 7s
    ##   4200K .......... .......... .......... .......... ..........  3% 13.0M 7s
    ##   4250K .......... .......... .......... .......... ..........  3% 86.5M 7s
    ##   4300K .......... .......... .......... .......... ..........  3% 13.5M 7s
    ##   4350K .......... .......... .......... .......... ..........  3% 60.3M 7s
    ##   4400K .......... .......... .......... .......... ..........  3% 98.1M 7s
    ##   4450K .......... .......... .......... .......... ..........  3% 15.3M 7s
    ##   4500K .......... .......... .......... .......... ..........  3% 92.6M 7s
    ##   4550K .......... .......... .......... .......... ..........  3% 12.9M 7s
    ##   4600K .......... .......... .......... .......... ..........  3% 15.5M 7s
    ##   4650K .......... .......... .......... .......... ..........  3% 70.2M 7s
    ##   4700K .......... .......... .......... .......... ..........  3% 19.6M 7s
    ##   4750K .......... .......... .......... .......... ..........  3% 39.5M 7s
    ##   4800K .......... .......... .......... .......... ..........  3% 17.0M 7s
    ##   4850K .......... .......... .......... .......... ..........  3% 50.7M 7s
    ##   4900K .......... .......... .......... .......... ..........  3% 15.1M 7s
    ##   4950K .......... .......... .......... .......... ..........  3% 13.0M 7s
    ##   5000K .......... .......... .......... .......... ..........  3% 60.4M 7s
    ##   5050K .......... .......... .......... .......... ..........  3% 14.3M 7s
    ##   5100K .......... .......... .......... .......... ..........  3% 63.6M 7s
    ##   5150K .......... .......... .......... .......... ..........  3% 13.8M 7s
    ##   5200K .......... .......... .......... .......... ..........  3% 58.9M 7s
    ##   5250K .......... .......... .......... .......... ..........  3% 16.7M 7s
    ##   5300K .......... .......... .......... .......... ..........  3% 38.3M 7s
    ##   5350K .......... .......... .......... .......... ..........  3% 57.0M 7s
    ##   5400K .......... .......... .......... .......... ..........  3% 15.7M 7s
    ##   5450K .......... .......... .......... .......... ..........  4% 14.7M 7s
    ##   5500K .......... .......... .......... .......... ..........  4% 15.4M 7s
    ##   5550K .......... .......... .......... .......... ..........  4% 71.7M 7s
    ##   5600K .......... .......... .......... .......... ..........  4% 10.7M 7s
    ##   5650K .......... .......... .......... .......... ..........  4%  101M 7s
    ##   5700K .......... .......... .......... .......... ..........  4% 12.0M 7s
    ##   5750K .......... .......... .......... .......... ..........  4% 15.4M 7s
    ##   5800K .......... .......... .......... .......... ..........  4% 55.2M 7s
    ##   5850K .......... .......... .......... .......... ..........  4% 14.8M 7s
    ##   5900K .......... .......... .......... .......... ..........  4% 56.3M 7s
    ##   5950K .......... .......... .......... .......... ..........  4% 14.9M 7s
    ##   6000K .......... .......... .......... .......... ..........  4% 62.9M 7s
    ##   6050K .......... .......... .......... .......... ..........  4% 14.6M 7s
    ##   6100K .......... .......... .......... .......... ..........  4% 40.2M 7s
    ##   6150K .......... .......... .......... .......... ..........  4% 14.7M 7s
    ##   6200K .......... .......... .......... .......... ..........  4% 15.5M 7s
    ##   6250K .......... .......... .......... .......... ..........  4% 65.9M 7s
    ##   6300K .......... .......... .......... .......... ..........  4% 14.9M 7s
    ##   6350K .......... .......... .......... .......... ..........  4% 13.6M 7s
    ##   6400K .......... .......... .......... .......... ..........  4% 72.5M 7s
    ##   6450K .......... .......... .......... .......... ..........  4% 16.8M 7s
    ##   6500K .......... .......... .......... .......... ..........  4% 15.6M 7s
    ##   6550K .......... .......... .......... .......... ..........  4% 14.5M 7s
    ##   6600K .......... .......... .......... .......... ..........  4% 74.4M 7s
    ##   6650K .......... .......... .......... .......... ..........  4% 16.2M 7s
    ##   6700K .......... .......... .......... .......... ..........  4% 72.7M 7s
    ##   6750K .......... .......... .......... .......... ..........  4% 13.2M 7s
    ##   6800K .......... .......... .......... .......... ..........  5% 12.6M 7s
    ##   6850K .......... .......... .......... .......... ..........  5% 54.3M 7s
    ##   6900K .......... .......... .......... .......... ..........  5% 13.2M 7s
    ##   6950K .......... .......... .......... .......... ..........  5% 72.8M 7s
    ##   7000K .......... .......... .......... .......... ..........  5% 14.9M 7s
    ##   7050K .......... .......... .......... .......... ..........  5% 15.0M 7s
    ##   7100K .......... .......... .......... .......... ..........  5% 68.9M 6s
    ##   7150K .......... .......... .......... .......... ..........  5% 15.0M 7s
    ##   7200K .......... .......... .......... .......... ..........  5% 13.5M 7s
    ##   7250K .......... .......... .......... .......... ..........  5% 66.1M 6s
    ##   7300K .......... .......... .......... .......... ..........  5% 13.4M 7s
    ##   7350K .......... .......... .......... .......... ..........  5% 88.8M 6s
    ##   7400K .......... .......... .......... .......... ..........  5% 16.0M 6s
    ##   7450K .......... .......... .......... .......... ..........  5% 71.6M 6s
    ##   7500K .......... .......... .......... .......... ..........  5% 13.2M 6s
    ##   7550K .......... .......... .......... .......... ..........  5% 90.3M 6s
    ##   7600K .......... .......... .......... .......... ..........  5% 13.0M 6s
    ##   7650K .......... .......... .......... .......... ..........  5% 14.3M 6s
    ##   7700K .......... .......... .......... .......... ..........  5% 55.8M 6s
    ##   7750K .......... .......... .......... .......... ..........  5% 15.2M 6s
    ##   7800K .......... .......... .......... .......... ..........  5% 54.1M 6s
    ##   7850K .......... .......... .......... .......... ..........  5% 14.6M 6s
    ##   7900K .......... .......... .......... .......... ..........  5% 66.0M 6s
    ##   7950K .......... .......... .......... .......... ..........  5% 13.8M 6s
    ##   8000K .......... .......... .......... .......... ..........  5% 54.6M 6s
    ##   8050K .......... .......... .......... .......... ..........  5% 12.9M 6s
    ##   8100K .......... .......... .......... .......... ..........  5% 88.6M 6s
    ##   8150K .......... .......... .......... .......... ..........  5% 14.1M 6s
    ##   8200K .......... .......... .......... .......... ..........  6% 56.3M 6s
    ##   8250K .......... .......... .......... .......... ..........  6% 77.3M 6s
    ##   8300K .......... .......... .......... .......... ..........  6% 14.6M 6s
    ##   8350K .......... .......... .......... .......... ..........  6% 75.5M 6s
    ##   8400K .......... .......... .......... .......... ..........  6% 12.2M 6s
    ##   8450K .......... .......... .......... .......... ..........  6% 15.2M 6s
    ##   8500K .......... .......... .......... .......... ..........  6% 54.5M 6s
    ##   8550K .......... .......... .......... .......... ..........  6% 14.1M 6s
    ##   8600K .......... .......... .......... .......... ..........  6% 59.5M 6s
    ##   8650K .......... .......... .......... .......... ..........  6% 15.0M 6s
    ##   8700K .......... .......... .......... .......... ..........  6% 53.8M 6s
    ##   8750K .......... .......... .......... .......... ..........  6% 12.9M 6s
    ##   8800K .......... .......... .......... .......... ..........  6% 91.4M 6s
    ##   8850K .......... .......... .......... .......... ..........  6% 13.3M 6s
    ##   8900K .......... .......... .......... .......... ..........  6% 56.9M 6s
    ##   8950K .......... .......... .......... .......... ..........  6% 78.9M 6s
    ##   9000K .......... .......... .......... .......... ..........  6% 20.7M 6s
    ##   9050K .......... .......... .......... .......... ..........  6% 46.7M 6s
    ##   9100K .......... .......... .......... .......... ..........  6% 16.4M 6s
    ##   9150K .......... .......... .......... .......... ..........  6% 43.2M 6s
    ##   9200K .......... .......... .......... .......... ..........  6% 15.3M 6s
    ##   9250K .......... .......... .......... .......... ..........  6% 12.9M 6s
    ##   9300K .......... .......... .......... .......... ..........  6% 79.8M 6s
    ##   9350K .......... .......... .......... .......... ..........  6% 13.8M 6s
    ##   9400K .......... .......... .......... .......... ..........  6% 61.0M 6s
    ##   9450K .......... .......... .......... .......... ..........  6% 14.2M 6s
    ##   9500K .......... .......... .......... .......... ..........  6% 57.0M 6s
    ##   9550K .......... .......... .......... .......... ..........  7% 16.7M 6s
    ##   9600K .......... .......... .......... .......... ..........  7% 60.4M 6s
    ##   9650K .......... .......... .......... .......... ..........  7% 13.9M 6s
    ##   9700K .......... .......... .......... .......... ..........  7% 51.3M 6s
    ##   9750K .......... .......... .......... .......... ..........  7% 18.1M 6s
    ##   9800K .......... .......... .......... .......... ..........  7% 45.8M 6s
    ##   9850K .......... .......... .......... .......... ..........  7% 16.3M 6s
    ##   9900K .......... .......... .......... .......... ..........  7% 40.8M 6s
    ##   9950K .......... .......... .......... .......... ..........  7% 15.7M 6s
    ##  10000K .......... .......... .......... .......... ..........  7% 49.5M 6s
    ##  10050K .......... .......... .......... .......... ..........  7% 13.6M 6s
    ##  10100K .......... .......... .......... .......... ..........  7% 52.2M 6s
    ##  10150K .......... .......... .......... .......... ..........  7% 9.57M 6s
    ##  10200K .......... .......... .......... .......... ..........  7% 51.3M 6s
    ##  10250K .......... .......... .......... .......... ..........  7% 16.0M 6s
    ##  10300K .......... .......... .......... .......... ..........  7% 37.6M 6s
    ##  10350K .......... .......... .......... .......... ..........  7% 14.4M 6s
    ##  10400K .......... .......... .......... .......... ..........  7% 72.9M 6s
    ##  10450K .......... .......... .......... .......... ..........  7% 13.8M 6s
    ##  10500K .......... .......... .......... .......... ..........  7% 14.6M 6s
    ##  10550K .......... .......... .......... .......... ..........  7% 15.3M 6s
    ##  10600K .......... .......... .......... .......... ..........  7% 78.2M 6s
    ##  10650K .......... .......... .......... .......... ..........  7% 14.9M 6s
    ##  10700K .......... .......... .......... .......... ..........  7% 13.8M 6s
    ##  10750K .......... .......... .......... .......... ..........  7% 89.5M 6s
    ##  10800K .......... .......... .......... .......... ..........  7% 13.9M 6s
    ##  10850K .......... .......... .......... .......... ..........  7% 85.3M 6s
    ##  10900K .......... .......... .......... .......... ..........  8% 13.5M 6s
    ##  10950K .......... .......... .......... .......... ..........  8% 93.0M 6s
    ##  11000K .......... .......... .......... .......... ..........  8% 13.0M 6s
    ##  11050K .......... .......... .......... .......... ..........  8% 63.2M 6s
    ##  11100K .......... .......... .......... .......... ..........  8% 18.3M 6s
    ##  11150K .......... .......... .......... .......... ..........  8% 14.6M 6s
    ##  11200K .......... .......... .......... .......... ..........  8% 77.6M 6s
    ##  11250K .......... .......... .......... .......... ..........  8% 14.4M 6s
    ##  11300K .......... .......... .......... .......... ..........  8% 16.9M 6s
    ##  11350K .......... .......... .......... .......... ..........  8% 15.8M 6s
    ##  11400K .......... .......... .......... .......... ..........  8% 56.7M 6s
    ##  11450K .......... .......... .......... .......... ..........  8% 13.0M 6s
    ##  11500K .......... .......... .......... .......... ..........  8% 14.9M 6s
    ##  11550K .......... .......... .......... .......... ..........  8% 42.4M 6s
    ##  11600K .......... .......... .......... .......... ..........  8% 86.5M 6s
    ##  11650K .......... .......... .......... .......... ..........  8% 13.8M 6s
    ##  11700K .......... .......... .......... .......... ..........  8% 89.2M 6s
    ##  11750K .......... .......... .......... .......... ..........  8% 15.9M 6s
    ##  11800K .......... .......... .......... .......... ..........  8% 46.6M 6s
    ##  11850K .......... .......... .......... .......... ..........  8% 12.6M 6s
    ##  11900K .......... .......... .......... .......... ..........  8% 10.1M 6s
    ##  11950K .......... .......... .......... .......... ..........  8% 98.2M 6s
    ##  12000K .......... .......... .......... .......... ..........  8% 11.3M 6s
    ##  12050K .......... .......... .......... .......... ..........  8% 97.6M 6s
    ##  12100K .......... .......... .......... .......... ..........  8% 11.7M 6s
    ##  12150K .......... .......... .......... .......... ..........  8% 97.8M 6s
    ##  12200K .......... .......... .......... .......... ..........  8% 11.3M 6s
    ##  12250K .......... .......... .......... .......... ..........  8% 92.7M 6s
    ##  12300K .......... .......... .......... .......... ..........  9% 10.2M 6s
    ##  12350K .......... .......... .......... .......... ..........  9% 99.9M 6s
    ##  12400K .......... .......... .......... .......... ..........  9% 12.8M 6s
    ##  12450K .......... .......... .......... .......... ..........  9% 87.8M 6s
    ##  12500K .......... .......... .......... .......... ..........  9% 14.8M 6s
    ##  12550K .......... .......... .......... .......... ..........  9% 72.8M 6s
    ##  12600K .......... .......... .......... .......... ..........  9% 14.4M 6s
    ##  12650K .......... .......... .......... .......... ..........  9% 78.2M 6s
    ##  12700K .......... .......... .......... .......... ..........  9% 14.4M 6s
    ##  12750K .......... .......... .......... .......... ..........  9% 72.6M 6s
    ##  12800K .......... .......... .......... .......... ..........  9% 15.3M 6s
    ##  12850K .......... .......... .......... .......... ..........  9% 15.7M 6s
    ##  12900K .......... .......... .......... .......... ..........  9% 87.0M 6s
    ##  12950K .......... .......... .......... .......... ..........  9% 2.90M 6s
    ##  13000K .......... .......... .......... .......... ..........  9% 14.5M 6s
    ##  13050K .......... .......... .......... .......... ..........  9% 16.6M 6s
    ##  13100K .......... .......... .......... .......... ..........  9% 16.0M 6s
    ##  13150K .......... .......... .......... .......... ..........  9% 60.0M 6s
    ##  13200K .......... .......... .......... .......... ..........  9% 15.8M 6s
    ##  13250K .......... .......... .......... .......... ..........  9% 16.1M 6s
    ##  13300K .......... .......... .......... .......... ..........  9% 46.5M 6s
    ##  13350K .......... .......... .......... .......... ..........  9% 13.7M 6s
    ##  13400K .......... .......... .......... .......... ..........  9% 47.3M 6s
    ##  13450K .......... .......... .......... .......... ..........  9% 17.7M 6s
    ##  13500K .......... .......... .......... .......... ..........  9% 63.9M 6s
    ##  13550K .......... .......... .......... .......... ..........  9% 16.6M 6s
    ##  13600K .......... .......... .......... .......... ..........  9% 17.4M 6s
    ##  13650K .......... .......... .......... .......... .......... 10% 43.2M 6s
    ##  13700K .......... .......... .......... .......... .......... 10% 16.6M 6s
    ##  13750K .......... .......... .......... .......... .......... 10% 38.3M 6s
    ##  13800K .......... .......... .......... .......... .......... 10% 99.2M 6s
    ##  13850K .......... .......... .......... .......... .......... 10% 13.4M 6s
    ##  13900K .......... .......... .......... .......... .......... 10% 68.6M 6s
    ##  13950K .......... .......... .......... .......... .......... 10% 15.9M 6s
    ##  14000K .......... .......... .......... .......... .......... 10% 76.8M 6s
    ##  14050K .......... .......... .......... .......... .......... 10% 13.6M 6s
    ##  14100K .......... .......... .......... .......... .......... 10% 88.9M 6s
    ##  14150K .......... .......... .......... .......... .......... 10% 15.5M 6s
    ##  14200K .......... .......... .......... .......... .......... 10% 16.8M 6s
    ##  14250K .......... .......... .......... .......... .......... 10% 33.3M 6s
    ##  14300K .......... .......... .......... .......... .......... 10% 98.9M 6s
    ##  14350K .......... .......... .......... .......... .......... 10% 13.8M 6s
    ##  14400K .......... .......... .......... .......... .......... 10%  100M 6s
    ##  14450K .......... .......... .......... .......... .......... 10% 14.1M 6s
    ##  14500K .......... .......... .......... .......... .......... 10% 88.4M 6s
    ##  14550K .......... .......... .......... .......... .......... 10% 16.0M 6s
    ##  14600K .......... .......... .......... .......... .......... 10% 13.9M 6s
    ##  14650K .......... .......... .......... .......... .......... 10% 75.4M 6s
    ##  14700K .......... .......... .......... .......... .......... 10% 14.2M 6s
    ##  14750K .......... .......... .......... .......... .......... 10%  109M 6s
    ##  14800K .......... .......... .......... .......... .......... 10% 13.2M 6s
    ##  14850K .......... .......... .......... .......... .......... 10% 87.4M 6s
    ##  14900K .......... .......... .......... .......... .......... 10% 13.2M 6s
    ##  14950K .......... .......... .......... .......... .......... 10%  102M 6s
    ##  15000K .......... .......... .......... .......... .......... 11% 15.2M 6s
    ##  15050K .......... .......... .......... .......... .......... 11% 13.6M 6s
    ##  15100K .......... .......... .......... .......... .......... 11%  111M 6s
    ##  15150K .......... .......... .......... .......... .......... 11% 14.2M 6s
    ##  15200K .......... .......... .......... .......... .......... 11%  101M 6s
    ##  15250K .......... .......... .......... .......... .......... 11% 13.7M 6s
    ##  15300K .......... .......... .......... .......... .......... 11%  111M 6s
    ##  15350K .......... .......... .......... .......... .......... 11% 13.6M 6s
    ##  15400K .......... .......... .......... .......... .......... 11% 13.9M 6s
    ##  15450K .......... .......... .......... .......... .......... 11% 66.4M 6s
    ##  15500K .......... .......... .......... .......... .......... 11% 15.5M 6s
    ##  15550K .......... .......... .......... .......... .......... 11% 69.9M 6s
    ##  15600K .......... .......... .......... .......... .......... 11% 14.5M 6s
    ##  15650K .......... .......... .......... .......... .......... 11% 77.4M 6s
    ##  15700K .......... .......... .......... .......... .......... 11% 14.6M 6s
    ##  15750K .......... .......... .......... .......... .......... 11% 60.5M 6s
    ##  15800K .......... .......... .......... .......... .......... 11% 14.3M 6s
    ##  15850K .......... .......... .......... .......... .......... 11% 87.0M 6s
    ##  15900K .......... .......... .......... .......... .......... 11% 15.7M 6s
    ##  15950K .......... .......... .......... .......... .......... 11% 11.7M 6s
    ##  16000K .......... .......... .......... .......... .......... 11% 68.4M 6s
    ##  16050K .......... .......... .......... .......... .......... 11% 15.3M 6s
    ##  16100K .......... .......... .......... .......... .......... 11% 86.5M 6s
    ##  16150K .......... .......... .......... .......... .......... 11% 14.3M 6s
    ##  16200K .......... .......... .......... .......... .......... 11% 16.1M 6s
    ##  16250K .......... .......... .......... .......... .......... 11% 17.1M 6s
    ##  16300K .......... .......... .......... .......... .......... 11% 16.8M 6s
    ##  16350K .......... .......... .......... .......... .......... 11% 38.0M 6s
    ##  16400K .......... .......... .......... .......... .......... 12% 89.4M 6s
    ##  16450K .......... .......... .......... .......... .......... 12% 15.1M 6s
    ##  16500K .......... .......... .......... .......... .......... 12% 14.2M 6s
    ##  16550K .......... .......... .......... .......... .......... 12% 48.1M 6s
    ##  16600K .......... .......... .......... .......... .......... 12% 14.7M 6s
    ##  16650K .......... .......... .......... .......... .......... 12% 91.3M 6s
    ##  16700K .......... .......... .......... .......... .......... 12% 13.8M 6s
    ##  16750K .......... .......... .......... .......... .......... 12% 77.8M 6s
    ##  16800K .......... .......... .......... .......... .......... 12%  102M 6s
    ##  16850K .......... .......... .......... .......... .......... 12% 15.4M 6s
    ##  16900K .......... .......... .......... .......... .......... 12% 54.0M 6s
    ##  16950K .......... .......... .......... .......... .......... 12% 14.9M 6s
    ##  17000K .......... .......... .......... .......... .......... 12% 84.6M 6s
    ##  17050K .......... .......... .......... .......... .......... 12% 16.0M 6s
    ##  17100K .......... .......... .......... .......... .......... 12% 17.8M 6s
    ##  17150K .......... .......... .......... .......... .......... 12%  296K 7s
    ##  17200K .......... .......... .......... .......... .......... 12% 15.6M 7s
    ##  17250K .......... .......... .......... .......... .......... 12% 16.2M 7s
    ##  17300K .......... .......... .......... .......... .......... 12% 48.5M 7s
    ##  17350K .......... .......... .......... .......... .......... 12% 16.5M 7s
    ##  17400K .......... .......... .......... .......... .......... 12% 42.3M 7s
    ##  17450K .......... .......... .......... .......... .......... 12% 16.7M 7s
    ##  17500K .......... .......... .......... .......... .......... 12% 50.7M 7s
    ##  17550K .......... .......... .......... .......... .......... 12% 16.1M 7s
    ##  17600K .......... .......... .......... .......... .......... 12% 41.4M 7s
    ##  17650K .......... .......... .......... .......... .......... 12% 23.4M 7s
    ##  17700K .......... .......... .......... .......... .......... 12% 14.9M 7s
    ##  17750K .......... .......... .......... .......... .......... 13% 74.6M 7s
    ##  17800K .......... .......... .......... .......... .......... 13% 12.0M 7s
    ##  17850K .......... .......... .......... .......... .......... 13% 21.5M 7s
    ##  17900K .......... .......... .......... .......... .......... 13% 15.5M 7s
    ##  17950K .......... .......... .......... .......... .......... 13% 14.2M 7s
    ##  18000K .......... .......... .......... .......... .......... 13% 64.5M 7s
    ##  18050K .......... .......... .......... .......... .......... 13% 18.0M 7s
    ##  18100K .......... .......... .......... .......... .......... 13% 43.5M 7s
    ##  18150K .......... .......... .......... .......... .......... 13% 17.0M 7s
    ##  18200K .......... .......... .......... .......... .......... 13% 37.7M 7s
    ##  18250K .......... .......... .......... .......... .......... 13% 74.5M 7s
    ##  18300K .......... .......... .......... .......... .......... 13% 14.5M 7s
    ##  18350K .......... .......... .......... .......... .......... 13% 12.8M 7s
    ##  18400K .......... .......... .......... .......... .......... 13%  104M 7s
    ##  18450K .......... .......... .......... .......... .......... 13% 13.9M 7s
    ##  18500K .......... .......... .......... .......... .......... 13% 98.2M 7s
    ##  18550K .......... .......... .......... .......... .......... 13% 15.7M 7s
    ##  18600K .......... .......... .......... .......... .......... 13% 73.8M 7s
    ##  18650K .......... .......... .......... .......... .......... 13% 14.5M 7s
    ##  18700K .......... .......... .......... .......... .......... 13% 15.6M 7s
    ##  18750K .......... .......... .......... .......... .......... 13% 17.1M 7s
    ##  18800K .......... .......... .......... .......... .......... 13% 56.8M 7s
    ##  18850K .......... .......... .......... .......... .......... 13% 15.5M 7s
    ##  18900K .......... .......... .......... .......... .......... 13% 15.7M 7s
    ##  18950K .......... .......... .......... .......... .......... 13% 91.9M 7s
    ##  19000K .......... .......... .......... .......... .......... 13% 13.6M 7s
    ##  19050K .......... .......... .......... .......... .......... 13% 13.8M 7s
    ##  19100K .......... .......... .......... .......... .......... 14% 73.6M 7s
    ##  19150K .......... .......... .......... .......... .......... 14% 14.1M 7s
    ##  19200K .......... .......... .......... .......... .......... 14% 70.9M 7s
    ##  19250K .......... .......... .......... .......... .......... 14% 93.9M 7s
    ##  19300K .......... .......... .......... .......... .......... 14% 18.6M 7s
    ##  19350K .......... .......... .......... .......... .......... 14% 14.2M 7s
    ##  19400K .......... .......... .......... .......... .......... 14% 55.6M 7s
    ##  19450K .......... .......... .......... .......... .......... 14% 14.8M 7s
    ##  19500K .......... .......... .......... .......... .......... 14% 15.0M 7s
    ##  19550K .......... .......... .......... .......... .......... 14% 78.8M 7s
    ##  19600K .......... .......... .......... .......... .......... 14% 13.9M 7s
    ##  19650K .......... .......... .......... .......... .......... 14% 14.1M 7s
    ##  19700K .......... .......... .......... .......... .......... 14% 75.7M 6s
    ##  19750K .......... .......... .......... .......... .......... 14% 18.4M 6s
    ##  19800K .......... .......... .......... .......... .......... 14% 2.72M 7s
    ##  19850K .......... .......... .......... .......... .......... 14% 16.6M 7s
    ##  19900K .......... .......... .......... .......... .......... 14% 16.5M 7s
    ##  19950K .......... .......... .......... .......... .......... 14% 36.1M 7s
    ##  20000K .......... .......... .......... .......... .......... 14% 12.0M 7s
    ##  20050K .......... .......... .......... .......... .......... 14% 13.4M 7s
    ##  20100K .......... .......... .......... .......... .......... 14%  110M 7s
    ##  20150K .......... .......... .......... .......... .......... 14% 15.2M 7s
    ##  20200K .......... .......... .......... .......... .......... 14% 22.2M 7s
    ##  20250K .......... .......... .......... .......... .......... 14% 39.7M 7s
    ##  20300K .......... .......... .......... .......... .......... 14% 14.4M 7s
    ##  20350K .......... .......... .......... .......... .......... 14% 18.4M 7s
    ##  20400K .......... .......... .......... .......... .......... 14% 14.2M 7s
    ##  20450K .......... .......... .......... .......... .......... 14% 14.9M 7s
    ##  20500K .......... .......... .......... .......... .......... 15% 16.0M 7s
    ##  20550K .......... .......... .......... .......... .......... 15% 79.9M 7s
    ##  20600K .......... .......... .......... .......... .......... 15% 13.5M 7s
    ##  20650K .......... .......... .......... .......... .......... 15% 97.6M 7s
    ##  20700K .......... .......... .......... .......... .......... 15% 13.6M 7s
    ##  20750K .......... .......... .......... .......... .......... 15% 75.8M 6s
    ##  20800K .......... .......... .......... .......... .......... 15% 15.2M 6s
    ##  20850K .......... .......... .......... .......... .......... 15% 15.2M 6s
    ##  20900K .......... .......... .......... .......... .......... 15% 14.0M 6s
    ##  20950K .......... .......... .......... .......... .......... 15% 81.0M 6s
    ##  21000K .......... .......... .......... .......... .......... 15% 15.2M 6s
    ##  21050K .......... .......... .......... .......... .......... 15% 14.5M 6s
    ##  21100K .......... .......... .......... .......... .......... 15% 81.2M 6s
    ##  21150K .......... .......... .......... .......... .......... 15% 15.1M 6s
    ##  21200K .......... .......... .......... .......... .......... 15% 15.4M 6s
    ##  21250K .......... .......... .......... .......... .......... 15% 14.1M 6s
    ##  21300K .......... .......... .......... .......... .......... 15% 14.6M 6s
    ##  21350K .......... .......... .......... .......... .......... 15% 83.2M 6s
    ##  21400K .......... .......... .......... .......... .......... 15% 16.2M 6s
    ##  21450K .......... .......... .......... .......... .......... 15% 15.0M 6s
    ##  21500K .......... .......... .......... .......... .......... 15% 15.5M 6s
    ##  21550K .......... .......... .......... .......... .......... 15% 88.0M 6s
    ##  21600K .......... .......... .......... .......... .......... 15% 13.8M 6s
    ##  21650K .......... .......... .......... .......... .......... 15% 13.1M 6s
    ##  21700K .......... .......... .......... .......... .......... 15% 19.1M 6s
    ##  21750K .......... .......... .......... .......... .......... 15% 49.6M 6s
    ##  21800K .......... .......... .......... .......... .......... 15% 16.6M 6s
    ##  21850K .......... .......... .......... .......... .......... 16% 52.0M 6s
    ##  21900K .......... .......... .......... .......... .......... 16% 16.1M 6s
    ##  21950K .......... .......... .......... .......... .......... 16% 12.0M 6s
    ##  22000K .......... .......... .......... .......... .......... 16% 51.9M 6s
    ##  22050K .......... .......... .......... .......... .......... 16% 16.2M 6s
    ##  22100K .......... .......... .......... .......... .......... 16% 17.0M 6s
    ##  22150K .......... .......... .......... .......... .......... 16% 38.7M 6s
    ##  22200K .......... .......... .......... .......... .......... 16% 89.0M 6s
    ##  22250K .......... .......... .......... .......... .......... 16% 14.7M 6s
    ##  22300K .......... .......... .......... .......... .......... 16% 75.7M 6s
    ##  22350K .......... .......... .......... .......... .......... 16% 14.6M 6s
    ##  22400K .......... .......... .......... .......... .......... 16% 62.9M 6s
    ##  22450K .......... .......... .......... .......... .......... 16% 15.5M 6s
    ##  22500K .......... .......... .......... .......... .......... 16% 10.3M 6s
    ##  22550K .......... .......... .......... .......... .......... 16% 98.1M 6s
    ##  22600K .......... .......... .......... .......... .......... 16% 15.7M 6s
    ##  22650K .......... .......... .......... .......... .......... 16% 16.7M 6s
    ##  22700K .......... .......... .......... .......... .......... 16% 71.7M 6s
    ##  22750K .......... .......... .......... .......... .......... 16% 13.0M 6s
    ##  22800K .......... .......... .......... .......... .......... 16% 15.9M 6s
    ##  22850K .......... .......... .......... .......... .......... 16% 16.1M 6s
    ##  22900K .......... .......... .......... .......... .......... 16% 15.5M 6s
    ##  22950K .......... .......... .......... .......... .......... 16% 91.1M 6s
    ##  23000K .......... .......... .......... .......... .......... 16% 13.4M 6s
    ##  23050K .......... .......... .......... .......... .......... 16% 92.8M 6s
    ##  23100K .......... .......... .......... .......... .......... 16% 13.9M 6s
    ##  23150K .......... .......... .......... .......... .......... 16% 15.2M 6s
    ##  23200K .......... .......... .......... .......... .......... 17% 85.5M 6s
    ##  23250K .......... .......... .......... .......... .......... 17% 15.8M 6s
    ##  23300K .......... .......... .......... .......... .......... 17% 13.7M 6s
    ##  23350K .......... .......... .......... .......... .......... 17% 84.1M 6s
    ##  23400K .......... .......... .......... .......... .......... 17% 13.8M 6s
    ##  23450K .......... .......... .......... .......... .......... 17% 60.4M 6s
    ##  23500K .......... .......... .......... .......... .......... 17% 16.3M 6s
    ##  23550K .......... .......... .......... .......... .......... 17% 35.4M 6s
    ##  23600K .......... .......... .......... .......... .......... 17% 14.5M 6s
    ##  23650K .......... .......... .......... .......... .......... 17% 66.7M 6s
    ##  23700K .......... .......... .......... .......... .......... 17% 14.0M 6s
    ##  23750K .......... .......... .......... .......... .......... 17% 73.2M 6s
    ##  23800K .......... .......... .......... .......... .......... 17% 94.6M 6s
    ##  23850K .......... .......... .......... .......... .......... 17% 15.9M 6s
    ##  23900K .......... .......... .......... .......... .......... 17% 14.9M 6s
    ##  23950K .......... .......... .......... .......... .......... 17% 15.0M 6s
    ##  24000K .......... .......... .......... .......... .......... 17% 90.9M 6s
    ##  24050K .......... .......... .......... .......... .......... 17% 15.0M 6s
    ##  24100K .......... .......... .......... .......... .......... 17% 81.6M 6s
    ##  24150K .......... .......... .......... .......... .......... 17% 14.5M 6s
    ##  24200K .......... .......... .......... .......... .......... 17% 82.2M 6s
    ##  24250K .......... .......... .......... .......... .......... 17% 15.1M 6s
    ##  24300K .......... .......... .......... .......... .......... 17% 14.9M 6s
    ##  24350K .......... .......... .......... .......... .......... 17% 79.3M 6s
    ##  24400K .......... .......... .......... .......... .......... 17% 15.7M 6s
    ##  24450K .......... .......... .......... .......... .......... 17% 15.7M 6s
    ##  24500K .......... .......... .......... .......... .......... 17% 15.1M 6s
    ##  24550K .......... .......... .......... .......... .......... 17% 77.6M 6s
    ##  24600K .......... .......... .......... .......... .......... 18% 14.9M 6s
    ##  24650K .......... .......... .......... .......... .......... 18% 15.1M 6s
    ##  24700K .......... .......... .......... .......... .......... 18% 14.0M 6s
    ##  24750K .......... .......... .......... .......... .......... 18% 15.4M 6s
    ##  24800K .......... .......... .......... .......... .......... 18% 87.5M 6s
    ##  24850K .......... .......... .......... .......... .......... 18% 13.8M 6s
    ##  24900K .......... .......... .......... .......... .......... 18% 90.9M 6s
    ##  24950K .......... .......... .......... .......... .......... 18% 14.0M 6s
    ##  25000K .......... .......... .......... .......... .......... 18%  102M 6s
    ##  25050K .......... .......... .......... .......... .......... 18% 13.1M 6s
    ##  25100K .......... .......... .......... .......... .......... 18% 16.6M 6s
    ##  25150K .......... .......... .......... .......... .......... 18% 57.8M 6s
    ##  25200K .......... .......... .......... .......... .......... 18% 12.7M 6s
    ##  25250K .......... .......... .......... .......... .......... 18% 67.4M 6s
    ##  25300K .......... .......... .......... .......... .......... 18% 13.3M 6s
    ##  25350K .......... .......... .......... .......... .......... 18% 57.3M 6s
    ##  25400K .......... .......... .......... .......... .......... 18% 15.8M 6s
    ##  25450K .......... .......... .......... .......... .......... 18% 45.5M 6s
    ##  25500K .......... .......... .......... .......... .......... 18% 16.5M 6s
    ##  25550K .......... .......... .......... .......... .......... 18% 16.8M 6s
    ##  25600K .......... .......... .......... .......... .......... 18% 37.7M 6s
    ##  25650K .......... .......... .......... .......... .......... 18% 77.2M 6s
    ##  25700K .......... .......... .......... .......... .......... 18% 14.6M 6s
    ##  25750K .......... .......... .......... .......... .......... 18% 95.8M 6s
    ##  25800K .......... .......... .......... .......... .......... 18% 12.8M 6s
    ##  25850K .......... .......... .......... .......... .......... 18%  105M 6s
    ##  25900K .......... .......... .......... .......... .......... 18% 14.5M 6s
    ##  25950K .......... .......... .......... .......... .......... 19%  111M 6s
    ##  26000K .......... .......... .......... .......... .......... 19% 15.4M 6s
    ##  26050K .......... .......... .......... .......... .......... 19% 13.7M 6s
    ##  26100K .......... .......... .......... .......... .......... 19% 95.7M 6s
    ##  26150K .......... .......... .......... .......... .......... 19% 15.3M 6s
    ##  26200K .......... .......... .......... .......... .......... 19% 14.4M 6s
    ##  26250K .......... .......... .......... .......... .......... 19% 14.2M 6s
    ##  26300K .......... .......... .......... .......... .......... 19% 75.1M 6s
    ##  26350K .......... .......... .......... .......... .......... 19% 14.1M 6s
    ##  26400K .......... .......... .......... .......... .......... 19% 61.3M 6s
    ##  26450K .......... .......... .......... .......... .......... 19% 95.4M 6s
    ##  26500K .......... .......... .......... .......... .......... 19% 16.5M 6s
    ##  26550K .......... .......... .......... .......... .......... 19% 95.1M 6s
    ##  26600K .......... .......... .......... .......... .......... 19% 14.2M 6s
    ##  26650K .......... .......... .......... .......... .......... 19% 72.2M 6s
    ##  26700K .......... .......... .......... .......... .......... 19% 16.0M 6s
    ##  26750K .......... .......... .......... .......... .......... 19% 16.6M 6s
    ##  26800K .......... .......... .......... .......... .......... 19% 66.2M 6s
    ##  26850K .......... .......... .......... .......... .......... 19% 15.9M 6s
    ##  26900K .......... .......... .......... .......... .......... 19% 14.0M 6s
    ##  26950K .......... .......... .......... .......... .......... 19% 68.4M 6s
    ##  27000K .......... .......... .......... .......... .......... 19% 14.2M 6s
    ##  27050K .......... .......... .......... .......... .......... 19%  108M 6s
    ##  27100K .......... .......... .......... .......... .......... 19% 14.1M 6s
    ##  27150K .......... .......... .......... .......... .......... 19% 82.4M 6s
    ##  27200K .......... .......... .......... .......... .......... 19%  293K 7s
    ##  27250K .......... .......... .......... .......... .......... 19% 14.5M 7s
    ##  27300K .......... .......... .......... .......... .......... 20% 21.1M 7s
    ##  27350K .......... .......... .......... .......... .......... 20% 9.12M 7s
    ##  27400K .......... .......... .......... .......... .......... 20% 68.3M 7s
    ##  27450K .......... .......... .......... .......... .......... 20% 8.14M 7s
    ##  27500K .......... .......... .......... .......... .......... 20% 75.5M 7s
    ##  27550K .......... .......... .......... .......... .......... 20% 12.5M 7s
    ##  27600K .......... .......... .......... .......... .......... 20% 81.6M 7s
    ##  27650K .......... .......... .......... .......... .......... 20% 14.7M 7s
    ##  27700K .......... .......... .......... .......... .......... 20% 68.6M 7s
    ##  27750K .......... .......... .......... .......... .......... 20% 14.6M 7s
    ##  27800K .......... .......... .......... .......... .......... 20% 67.8M 6s
    ##  27850K .......... .......... .......... .......... .......... 20% 13.1M 6s
    ##  27900K .......... .......... .......... .......... .......... 20%  114M 6s
    ##  27950K .......... .......... .......... .......... .......... 20% 19.5M 6s
    ##  28000K .......... .......... .......... .......... .......... 20% 32.9M 6s
    ##  28050K .......... .......... .......... .......... .......... 20% 16.7M 6s
    ##  28100K .......... .......... .......... .......... .......... 20% 34.6M 6s
    ##  28150K .......... .......... .......... .......... .......... 20% 82.5M 6s
    ##  28200K .......... .......... .......... .......... .......... 20% 15.2M 6s
    ##  28250K .......... .......... .......... .......... .......... 20% 47.2M 6s
    ##  28300K .......... .......... .......... .......... .......... 20% 14.2M 6s
    ##  28350K .......... .......... .......... .......... .......... 20% 92.4M 6s
    ##  28400K .......... .......... .......... .......... .......... 20% 18.6M 6s
    ##  28450K .......... .......... .......... .......... .......... 20% 41.6M 6s
    ##  28500K .......... .......... .......... .......... .......... 20% 14.3M 6s
    ##  28550K .......... .......... .......... .......... .......... 20% 14.3M 6s
    ##  28600K .......... .......... .......... .......... .......... 20% 52.6M 6s
    ##  28650K .......... .......... .......... .......... .......... 20% 14.9M 6s
    ##  28700K .......... .......... .......... .......... .......... 21% 16.0M 6s
    ##  28750K .......... .......... .......... .......... .......... 21% 72.6M 6s
    ##  28800K .......... .......... .......... .......... .......... 21% 15.0M 6s
    ##  28850K .......... .......... .......... .......... .......... 21% 16.9M 6s
    ##  28900K .......... .......... .......... .......... .......... 21% 77.1M 6s
    ##  28950K .......... .......... .......... .......... .......... 21% 14.8M 6s
    ##  29000K .......... .......... .......... .......... .......... 21% 12.1M 6s
    ##  29050K .......... .......... .......... .......... .......... 21% 45.1M 6s
    ##  29100K .......... .......... .......... .......... .......... 21% 13.2M 6s
    ##  29150K .......... .......... .......... .......... .......... 21% 57.9M 6s
    ##  29200K .......... .......... .......... .......... .......... 21% 14.9M 6s
    ##  29250K .......... .......... .......... .......... .......... 21% 13.7M 6s
    ##  29300K .......... .......... .......... .......... .......... 21% 54.3M 6s
    ##  29350K .......... .......... .......... .......... .......... 21% 16.9M 6s
    ##  29400K .......... .......... .......... .......... .......... 21% 51.8M 6s
    ##  29450K .......... .......... .......... .......... .......... 21% 16.6M 6s
    ##  29500K .......... .......... .......... .......... .......... 21% 42.3M 6s
    ##  29550K .......... .......... .......... .......... .......... 21% 14.8M 6s
    ##  29600K .......... .......... .......... .......... .......... 21% 15.6M 6s
    ##  29650K .......... .......... .......... .......... .......... 21% 92.8M 6s
    ##  29700K .......... .......... .......... .......... .......... 21% 14.4M 6s
    ##  29750K .......... .......... .......... .......... .......... 21% 15.3M 6s
    ##  29800K .......... .......... .......... .......... .......... 21% 16.9M 6s
    ##  29850K .......... .......... .......... .......... .......... 21% 13.5M 6s
    ##  29900K .......... .......... .......... .......... .......... 21% 65.9M 6s
    ##  29950K .......... .......... .......... .......... .......... 21% 15.4M 6s
    ##  30000K .......... .......... .......... .......... .......... 21% 16.5M 6s
    ##  30050K .......... .......... .......... .......... .......... 22% 71.6M 6s
    ##  30100K .......... .......... .......... .......... .......... 22% 84.4M 6s
    ##  30150K .......... .......... .......... .......... .......... 22% 16.0M 6s
    ##  30200K .......... .......... .......... .......... .......... 22% 13.8M 6s
    ##  30250K .......... .......... .......... .......... .......... 22% 13.2M 6s
    ##  30300K .......... .......... .......... .......... .......... 22% 77.0M 6s
    ##  30350K .......... .......... .......... .......... .......... 22% 15.4M 6s
    ##  30400K .......... .......... .......... .......... .......... 22% 84.5M 6s
    ##  30450K .......... .......... .......... .......... .......... 22% 15.3M 6s
    ##  30500K .......... .......... .......... .......... .......... 22% 79.6M 6s
    ##  30550K .......... .......... .......... .......... .......... 22% 13.4M 6s
    ##  30600K .......... .......... .......... .......... .......... 22% 80.0M 6s
    ##  30650K .......... .......... .......... .......... .......... 22% 13.0M 6s
    ##  30700K .......... .......... .......... .......... .......... 22% 86.9M 6s
    ##  30750K .......... .......... .......... .......... .......... 22% 11.3M 6s
    ##  30800K .......... .......... .......... .......... .......... 22% 58.7M 6s
    ##  30850K .......... .......... .......... .......... .......... 22% 15.7M 6s
    ##  30900K .......... .......... .......... .......... .......... 22% 14.1M 6s
    ##  30950K .......... .......... .......... .......... .......... 22% 72.2M 6s
    ##  31000K .......... .......... .......... .......... .......... 22% 11.6M 6s
    ##  31050K .......... .......... .......... .......... .......... 22% 74.6M 6s
    ##  31100K .......... .......... .......... .......... .......... 22%  111M 6s
    ##  31150K .......... .......... .......... .......... .......... 22% 17.3M 6s
    ##  31200K .......... .......... .......... .......... .......... 22% 14.9M 6s
    ##  31250K .......... .......... .......... .......... .......... 22% 13.2M 6s
    ##  31300K .......... .......... .......... .......... .......... 22% 59.9M 6s
    ##  31350K .......... .......... .......... .......... .......... 22%  103M 6s
    ##  31400K .......... .......... .......... .......... .......... 23% 14.3M 6s
    ##  31450K .......... .......... .......... .......... .......... 23% 15.5M 6s
    ##  31500K .......... .......... .......... .......... .......... 23% 77.2M 6s
    ##  31550K .......... .......... .......... .......... .......... 23% 17.9M 6s
    ##  31600K .......... .......... .......... .......... .......... 23% 39.5M 6s
    ##  31650K .......... .......... .......... .......... .......... 23% 84.6M 6s
    ##  31700K .......... .......... .......... .......... .......... 23% 15.0M 6s
    ##  31750K .......... .......... .......... .......... .......... 23% 14.6M 6s
    ##  31800K .......... .......... .......... .......... .......... 23%  298K 7s
    ##  31850K .......... .......... .......... .......... .......... 23% 15.0M 7s
    ##  31900K .......... .......... .......... .......... .......... 23% 16.4M 7s
    ##  31950K .......... .......... .......... .......... .......... 23% 34.3M 7s
    ##  32000K .......... .......... .......... .......... .......... 23% 14.7M 7s
    ##  32050K .......... .......... .......... .......... .......... 23% 34.8M 7s
    ##  32100K .......... .......... .......... .......... .......... 23% 19.5M 7s
    ##  32150K .......... .......... .......... .......... .......... 23% 13.1M 7s
    ##  32200K .......... .......... .......... .......... .......... 23% 16.5M 7s
    ##  32250K .......... .......... .......... .......... .......... 23% 17.6M 7s
    ##  32300K .......... .......... .......... .......... .......... 23% 39.0M 7s
    ##  32350K .......... .......... .......... .......... .......... 23% 14.8M 7s
    ##  32400K .......... .......... .......... .......... .......... 23% 15.1M 7s
    ##  32450K .......... .......... .......... .......... .......... 23% 11.2M 7s
    ##  32500K .......... .......... .......... .......... .......... 23% 36.2M 7s
    ##  32550K .......... .......... .......... .......... .......... 23% 21.4M 7s
    ##  32600K .......... .......... .......... .......... .......... 23% 14.4M 7s
    ##  32650K .......... .......... .......... .......... .......... 23% 34.8M 7s
    ##  32700K .......... .......... .......... .......... .......... 23% 15.2M 7s
    ##  32750K .......... .......... .......... .......... .......... 23% 17.2M 7s
    ##  32800K .......... .......... .......... .......... .......... 24% 27.1M 7s
    ##  32850K .......... .......... .......... .......... .......... 24% 17.5M 7s
    ##  32900K .......... .......... .......... .......... .......... 24% 84.1M 6s
    ##  32950K .......... .......... .......... .......... .......... 24% 14.2M 6s
    ##  33000K .......... .......... .......... .......... .......... 24% 87.0M 6s
    ##  33050K .......... .......... .......... .......... .......... 24% 14.6M 6s
    ##  33100K .......... .......... .......... .......... .......... 24% 14.1M 6s
    ##  33150K .......... .......... .......... .......... .......... 24% 67.0M 6s
    ##  33200K .......... .......... .......... .......... .......... 24% 14.3M 6s
    ##  33250K .......... .......... .......... .......... .......... 24% 66.4M 6s
    ##  33300K .......... .......... .......... .......... .......... 24% 13.8M 6s
    ##  33350K .......... .......... .......... .......... .......... 24% 68.7M 6s
    ##  33400K .......... .......... .......... .......... .......... 24% 13.7M 6s
    ##  33450K .......... .......... .......... .......... .......... 24% 71.6M 6s
    ##  33500K .......... .......... .......... .......... .......... 24% 17.7M 6s
    ##  33550K .......... .......... .......... .......... .......... 24% 29.9M 6s
    ##  33600K .......... .......... .......... .......... .......... 24% 82.0M 6s
    ##  33650K .......... .......... .......... .......... .......... 24% 14.7M 6s
    ##  33700K .......... .......... .......... .......... .......... 24% 14.2M 6s
    ##  33750K .......... .......... .......... .......... .......... 24% 76.6M 6s
    ##  33800K .......... .......... .......... .......... .......... 24% 15.0M 6s
    ##  33850K .......... .......... .......... .......... .......... 24% 14.4M 6s
    ##  33900K .......... .......... .......... .......... .......... 24% 14.9M 6s
    ##  33950K .......... .......... .......... .......... .......... 24% 16.8M 6s
    ##  34000K .......... .......... .......... .......... .......... 24% 34.5M 6s
    ##  34050K .......... .......... .......... .......... .......... 24% 63.7M 6s
    ##  34100K .......... .......... .......... .......... .......... 24% 15.0M 6s
    ##  34150K .......... .......... .......... .......... .......... 25% 13.6M 6s
    ##  34200K .......... .......... .......... .......... .......... 25% 73.4M 6s
    ##  34250K .......... .......... .......... .......... .......... 25% 16.8M 6s
    ##  34300K .......... .......... .......... .......... .......... 25% 34.7M 6s
    ##  34350K .......... .......... .......... .......... .......... 25% 82.7M 6s
    ##  34400K .......... .......... .......... .......... .......... 25% 13.4M 6s
    ##  34450K .......... .......... .......... .......... .......... 25% 89.1M 6s
    ##  34500K .......... .......... .......... .......... .......... 25% 14.6M 6s
    ##  34550K .......... .......... .......... .......... .......... 25% 16.4M 6s
    ##  34600K .......... .......... .......... .......... .......... 25% 62.4M 6s
    ##  34650K .......... .......... .......... .......... .......... 25% 15.6M 6s
    ##  34700K .......... .......... .......... .......... .......... 25% 15.3M 6s
    ##  34750K .......... .......... .......... .......... .......... 25% 15.1M 6s
    ##  34800K .......... .......... .......... .......... .......... 25% 65.3M 6s
    ##  34850K .......... .......... .......... .......... .......... 25% 14.7M 6s
    ##  34900K .......... .......... .......... .......... .......... 25% 17.0M 6s
    ##  34950K .......... .......... .......... .......... .......... 25% 34.4M 6s
    ##  35000K .......... .......... .......... .......... .......... 25% 13.2M 6s
    ##  35050K .......... .......... .......... .......... .......... 25% 55.1M 6s
    ##  35100K .......... .......... .......... .......... .......... 25% 18.7M 6s
    ##  35150K .......... .......... .......... .......... .......... 25% 36.5M 6s
    ##  35200K .......... .......... .......... .......... .......... 25% 16.9M 6s
    ##  35250K .......... .......... .......... .......... .......... 25% 53.6M 6s
    ##  35300K .......... .......... .......... .......... .......... 25% 15.9M 6s
    ##  35350K .......... .......... .......... .......... .......... 25% 15.2M 6s
    ##  35400K .......... .......... .......... .......... .......... 25% 14.8M 6s
    ##  35450K .......... .......... .......... .......... .......... 25% 16.2M 6s
    ##  35500K .......... .......... .......... .......... .......... 26% 75.1M 6s
    ##  35550K .......... .......... .......... .......... .......... 26% 13.7M 6s
    ##  35600K .......... .......... .......... .......... .......... 26% 15.2M 6s
    ##  35650K .......... .......... .......... .......... .......... 26% 14.1M 6s
    ##  35700K .......... .......... .......... .......... .......... 26% 45.1M 6s
    ##  35750K .......... .......... .......... .......... .......... 26% 16.0M 6s
    ##  35800K .......... .......... .......... .......... .......... 26% 37.6M 6s
    ##  35850K .......... .......... .......... .......... .......... 26% 16.8M 6s
    ##  35900K .......... .......... .......... .......... .......... 26% 55.1M 6s
    ##  35950K .......... .......... .......... .......... .......... 26% 15.7M 6s
    ##  36000K .......... .......... .......... .......... .......... 26% 57.7M 6s
    ##  36050K .......... .......... .......... .......... .......... 26% 14.6M 6s
    ##  36100K .......... .......... .......... .......... .......... 26% 74.2M 6s
    ##  36150K .......... .......... .......... .......... .......... 26% 15.8M 6s
    ##  36200K .......... .......... .......... .......... .......... 26% 17.6M 6s
    ##  36250K .......... .......... .......... .......... .......... 26% 44.5M 6s
    ##  36300K .......... .......... .......... .......... .......... 26% 15.0M 6s
    ##  36350K .......... .......... .......... .......... .......... 26% 14.3M 6s
    ##  36400K .......... .......... .......... .......... .......... 26% 75.5M 6s
    ##  36450K .......... .......... .......... .......... .......... 26% 15.7M 6s
    ##  36500K .......... .......... .......... .......... .......... 26%  284K 7s
    ##  36550K .......... .......... .......... .......... .......... 26% 34.7M 7s
    ##  36600K .......... .......... .......... .......... .......... 26% 13.9M 7s
    ##  36650K .......... .......... .......... .......... .......... 26% 19.1M 7s
    ##  36700K .......... .......... .......... .......... .......... 26% 37.1M 7s
    ##  36750K .......... .......... .......... .......... .......... 26% 18.3M 7s
    ##  36800K .......... .......... .......... .......... .......... 26% 18.6M 7s
    ##  36850K .......... .......... .......... .......... .......... 26% 17.3M 7s
    ##  36900K .......... .......... .......... .......... .......... 27% 38.1M 7s
    ##  36950K .......... .......... .......... .......... .......... 27% 16.6M 7s
    ##  37000K .......... .......... .......... .......... .......... 27% 48.9M 7s
    ##  37050K .......... .......... .......... .......... .......... 27% 15.7M 7s
    ##  37100K .......... .......... .......... .......... .......... 27% 15.1M 7s
    ##  37150K .......... .......... .......... .......... .......... 27% 47.9M 7s
    ##  37200K .......... .......... .......... .......... .......... 27% 19.3M 7s
    ##  37250K .......... .......... .......... .......... .......... 27% 34.2M 6s
    ##  37300K .......... .......... .......... .......... .......... 27% 14.8M 6s
    ##  37350K .......... .......... .......... .......... .......... 27% 68.4M 6s
    ##  37400K .......... .......... .......... .......... .......... 27% 18.4M 6s
    ##  37450K .......... .......... .......... .......... .......... 27% 16.3M 6s
    ##  37500K .......... .......... .......... .......... .......... 27% 64.4M 6s
    ##  37550K .......... .......... .......... .......... .......... 27% 14.9M 6s
    ##  37600K .......... .......... .......... .......... .......... 27% 71.4M 6s
    ##  37650K .......... .......... .......... .......... .......... 27% 11.7M 6s
    ##  37700K .......... .......... .......... .......... .......... 27% 20.9M 6s
    ##  37750K .......... .......... .......... .......... .......... 27% 75.9M 6s
    ##  37800K .......... .......... .......... .......... .......... 27% 11.1M 6s
    ##  37850K .......... .......... .......... .......... .......... 27% 79.0M 6s
    ##  37900K .......... .......... .......... .......... .......... 27% 17.8M 6s
    ##  37950K .......... .......... .......... .......... .......... 27% 14.0M 6s
    ##  38000K .......... .......... .......... .......... .......... 27% 16.9M 6s
    ##  38050K .......... .......... .......... .......... .......... 27% 34.0M 6s
    ##  38100K .......... .......... .......... .......... .......... 27% 19.4M 6s
    ##  38150K .......... .......... .......... .......... .......... 27% 56.1M 6s
    ##  38200K .......... .......... .......... .......... .......... 27% 13.9M 6s
    ##  38250K .......... .......... .......... .......... .......... 28% 89.8M 6s
    ##  38300K .......... .......... .......... .......... .......... 28% 10.7M 6s
    ##  38350K .......... .......... .......... .......... .......... 28%  117M 6s
    ##  38400K .......... .......... .......... .......... .......... 28% 19.6M 6s
    ##  38450K .......... .......... .......... .......... .......... 28%  103M 6s
    ##  38500K .......... .......... .......... .......... .......... 28% 15.7M 6s
    ##  38550K .......... .......... .......... .......... .......... 28% 14.8M 6s
    ##  38600K .......... .......... .......... .......... .......... 28% 14.2M 6s
    ##  38650K .......... .......... .......... .......... .......... 28% 80.6M 6s
    ##  38700K .......... .......... .......... .......... .......... 28% 14.5M 6s
    ##  38750K .......... .......... .......... .......... .......... 28% 59.8M 6s
    ##  38800K .......... .......... .......... .......... .......... 28% 14.3M 6s
    ##  38850K .......... .......... .......... .......... .......... 28% 94.1M 6s
    ##  38900K .......... .......... .......... .......... .......... 28% 13.6M 6s
    ##  38950K .......... .......... .......... .......... .......... 28% 82.8M 6s
    ##  39000K .......... .......... .......... .......... .......... 28% 83.2M 6s
    ##  39050K .......... .......... .......... .......... .......... 28% 16.1M 6s
    ##  39100K .......... .......... .......... .......... .......... 28% 14.0M 6s
    ##  39150K .......... .......... .......... .......... .......... 28% 70.6M 6s
    ##  39200K .......... .......... .......... .......... .......... 28% 16.8M 6s
    ##  39250K .......... .......... .......... .......... .......... 28% 53.1M 6s
    ##  39300K .......... .......... .......... .......... .......... 28% 16.7M 6s
    ##  39350K .......... .......... .......... .......... .......... 28% 56.9M 6s
    ##  39400K .......... .......... .......... .......... .......... 28% 13.7M 6s
    ##  39450K .......... .......... .......... .......... .......... 28% 60.1M 6s
    ##  39500K .......... .......... .......... .......... .......... 28% 13.3M 6s
    ##  39550K .......... .......... .......... .......... .......... 28% 89.9M 6s
    ##  39600K .......... .......... .......... .......... .......... 29% 14.3M 6s
    ##  39650K .......... .......... .......... .......... .......... 29% 98.1M 6s
    ##  39700K .......... .......... .......... .......... .......... 29% 14.2M 6s
    ##  39750K .......... .......... .......... .......... .......... 29% 90.7M 6s
    ##  39800K .......... .......... .......... .......... .......... 29% 15.3M 6s
    ##  39850K .......... .......... .......... .......... .......... 29% 14.1M 6s
    ##  39900K .......... .......... .......... .......... .......... 29% 66.1M 6s
    ##  39950K .......... .......... .......... .......... .......... 29% 13.7M 6s
    ##  40000K .......... .......... .......... .......... .......... 29% 97.0M 6s
    ##  40050K .......... .......... .......... .......... .......... 29% 14.4M 6s
    ##  40100K .......... .......... .......... .......... .......... 29% 94.4M 6s
    ##  40150K .......... .......... .......... .......... .......... 29% 14.1M 6s
    ##  40200K .......... .......... .......... .......... .......... 29% 99.3M 6s
    ##  40250K .......... .......... .......... .......... .......... 29% 12.9M 6s
    ##  40300K .......... .......... .......... .......... .......... 29% 15.5M 6s
    ##  40350K .......... .......... .......... .......... .......... 29% 85.8M 6s
    ##  40400K .......... .......... .......... .......... .......... 29% 13.6M 6s
    ##  40450K .......... .......... .......... .......... .......... 29% 74.9M 6s
    ##  40500K .......... .......... .......... .......... .......... 29% 14.6M 6s
    ##  40550K .......... .......... .......... .......... .......... 29% 74.2M 6s
    ##  40600K .......... .......... .......... .......... .......... 29% 14.8M 6s
    ##  40650K .......... .......... .......... .......... .......... 29% 61.1M 6s
    ##  40700K .......... .......... .......... .......... .......... 29% 13.4M 6s
    ##  40750K .......... .......... .......... .......... .......... 29% 88.5M 6s
    ##  40800K .......... .......... .......... .......... .......... 29% 14.3M 6s
    ##  40850K .......... .......... .......... .......... .......... 29% 90.8M 6s
    ##  40900K .......... .......... .......... .......... .......... 29% 13.9M 6s
    ##  40950K .......... .......... .......... .......... .......... 29% 98.2M 6s
    ##  41000K .......... .......... .......... .......... .......... 30% 13.4M 6s
    ##  41050K .......... .......... .......... .......... .......... 30%  103M 6s
    ##  41100K .......... .......... .......... .......... .......... 30% 15.4M 6s
    ##  41150K .......... .......... .......... .......... .......... 30% 14.0M 6s
    ##  41200K .......... .......... .......... .......... .......... 30% 95.7M 6s
    ##  41250K .......... .......... .......... .......... .......... 30% 16.2M 6s
    ##  41300K .......... .......... .......... .......... .......... 30% 92.0M 6s
    ##  41350K .......... .......... .......... .......... .......... 30% 9.82M 6s
    ##  41400K .......... .......... .......... .......... .......... 30% 19.9M 6s
    ##  41450K .......... .......... .......... .......... .......... 30% 13.9M 6s
    ##  41500K .......... .......... .......... .......... .......... 30% 61.1M 6s
    ##  41550K .......... .......... .......... .......... .......... 30% 13.1M 6s
    ##  41600K .......... .......... .......... .......... .......... 30% 93.9M 6s
    ##  41650K .......... .......... .......... .......... .......... 30% 11.3M 6s
    ##  41700K .......... .......... .......... .......... .......... 30% 11.2M 6s
    ##  41750K .......... .......... .......... .......... .......... 30%  108M 6s
    ##  41800K .......... .......... .......... .......... .......... 30% 15.6M 6s
    ##  41850K .......... .......... .......... .......... .......... 30%  104M 6s
    ##  41900K .......... .......... .......... .......... .......... 30% 14.4M 6s
    ##  41950K .......... .......... .......... .......... .......... 30% 12.5M 6s
    ##  42000K .......... .......... .......... .......... .......... 30% 62.0M 6s
    ##  42050K .......... .......... .......... .......... .......... 30% 12.9M 6s
    ##  42100K .......... .......... .......... .......... .......... 30% 53.6M 6s
    ##  42150K .......... .......... .......... .......... .......... 30% 39.0M 6s
    ##  42200K .......... .......... .......... .......... .......... 30% 8.40M 6s
    ##  42250K .......... .......... .......... .......... .......... 30% 40.3M 6s
    ##  42300K .......... .......... .......... .......... .......... 30% 87.0M 6s
    ##  42350K .......... .......... .......... .......... .......... 31% 45.3M 6s
    ##  42400K .......... .......... .......... .......... .......... 31% 14.4M 6s
    ##  42450K .......... .......... .......... .......... .......... 31% 43.2M 6s
    ##  42500K .......... .......... .......... .......... .......... 31% 44.5M 6s
    ##  42550K .......... .......... .......... .......... .......... 31% 37.1M 6s
    ##  42600K .......... .......... .......... .......... .......... 31% 5.77M 6s
    ##  42650K .......... .......... .......... .......... .......... 31% 21.1M 6s
    ##  42700K .......... .......... .......... .......... .......... 31% 98.8M 6s
    ##  42750K .......... .......... .......... .......... .......... 31% 24.2M 6s
    ##  42800K .......... .......... .......... .......... .......... 31% 42.4M 6s
    ##  42850K .......... .......... .......... .......... .......... 31% 43.9M 6s
    ##  42900K .......... .......... .......... .......... .......... 31% 90.2M 6s
    ##  42950K .......... .......... .......... .......... .......... 31% 49.4M 6s
    ##  43000K .......... .......... .......... .......... .......... 31% 46.9M 6s
    ##  43050K .......... .......... .......... .......... .......... 31% 48.6M 6s
    ##  43100K .......... .......... .......... .......... .......... 31% 39.1M 6s
    ##  43150K .......... .......... .......... .......... .......... 31% 45.3M 6s
    ##  43200K .......... .......... .......... .......... .......... 31% 43.3M 6s
    ##  43250K .......... .......... .......... .......... .......... 31% 43.7M 6s
    ##  43300K .......... .......... .......... .......... .......... 31% 40.4M 6s
    ##  43350K .......... .......... .......... .......... .......... 31% 32.1M 6s
    ##  43400K .......... .......... .......... .......... .......... 31% 91.2M 6s
    ##  43450K .......... .......... .......... .......... .......... 31% 49.9M 6s
    ##  43500K .......... .......... .......... .......... .......... 31% 41.7M 6s
    ##  43550K .......... .......... .......... .......... .......... 31% 65.6M 6s
    ##  43600K .......... .......... .......... .......... .......... 31% 91.1M 6s
    ##  43650K .......... .......... .......... .......... .......... 31% 43.4M 6s
    ##  43700K .......... .......... .......... .......... .......... 32% 38.5M 6s
    ##  43750K .......... .......... .......... .......... .......... 32% 51.5M 6s
    ##  43800K .......... .......... .......... .......... .......... 32% 73.2M 6s
    ##  43850K .......... .......... .......... .......... .......... 32% 32.2M 6s
    ##  43900K .......... .......... .......... .......... .......... 32% 54.1M 6s
    ##  43950K .......... .......... .......... .......... .......... 32%  108M 6s
    ##  44000K .......... .......... .......... .......... .......... 32% 39.2M 6s
    ##  44050K .......... .......... .......... .......... .......... 32% 36.0M 6s
    ##  44100K .......... .......... .......... .......... .......... 32% 37.0M 6s
    ##  44150K .......... .......... .......... .......... .......... 32% 31.2M 6s
    ##  44200K .......... .......... .......... .......... .......... 32% 59.5M 6s
    ##  44250K .......... .......... .......... .......... .......... 32% 40.3M 6s
    ##  44300K .......... .......... .......... .......... .......... 32%  102M 6s
    ##  44350K .......... .......... .......... .......... .......... 32% 25.8M 6s
    ##  44400K .......... .......... .......... .......... .......... 32% 46.8M 6s
    ##  44450K .......... .......... .......... .......... .......... 32% 33.8M 6s
    ##  44500K .......... .......... .......... .......... .......... 32% 46.4M 6s
    ##  44550K .......... .......... .......... .......... .......... 32% 49.5M 6s
    ##  44600K .......... .......... .......... .......... .......... 32% 88.8M 6s
    ##  44650K .......... .......... .......... .......... .......... 32% 39.1M 6s
    ##  44700K .......... .......... .......... .......... .......... 32% 35.7M 6s
    ##  44750K .......... .......... .......... .......... .......... 32% 85.8M 6s
    ##  44800K .......... .......... .......... .......... .......... 32%  105M 6s
    ##  44850K .......... .......... .......... .......... .......... 32% 20.4M 6s
    ##  44900K .......... .......... .......... .......... .......... 32% 60.0M 6s
    ##  44950K .......... .......... .......... .......... .......... 32% 74.0M 6s
    ##  45000K .......... .......... .......... .......... .......... 32% 33.8M 6s
    ##  45050K .......... .......... .......... .......... .......... 32% 67.6M 6s
    ##  45100K .......... .......... .......... .......... .......... 33%  113M 6s
    ##  45150K .......... .......... .......... .......... .......... 33% 98.8M 6s
    ##  45200K .......... .......... .......... .......... .......... 33% 69.8M 6s
    ##  45250K .......... .......... .......... .......... .......... 33% 97.4M 6s
    ##  45300K .......... .......... .......... .......... .......... 33% 84.0M 6s
    ##  45350K .......... .......... .......... .......... .......... 33% 62.0M 5s
    ##  45400K .......... .......... .......... .......... .......... 33% 46.6M 5s
    ##  45450K .......... .......... .......... .......... .......... 33% 98.4M 5s
    ##  45500K .......... .......... .......... .......... .......... 33% 75.2M 5s
    ##  45550K .......... .......... .......... .......... .......... 33% 98.3M 5s
    ##  45600K .......... .......... .......... .......... .......... 33% 63.9M 5s
    ##  45650K .......... .......... .......... .......... .......... 33%  117M 5s
    ##  45700K .......... .......... .......... .......... .......... 33% 98.7M 5s
    ##  45750K .......... .......... .......... .......... .......... 33%  103M 5s
    ##  45800K .......... .......... .......... .......... .......... 33% 91.4M 5s
    ##  45850K .......... .......... .......... .......... .......... 33%  117M 5s
    ##  45900K .......... .......... .......... .......... .......... 33%  120M 5s
    ##  45950K .......... .......... .......... .......... .......... 33% 88.0M 5s
    ##  46000K .......... .......... .......... .......... .......... 33% 81.6M 5s
    ##  46050K .......... .......... .......... .......... .......... 33% 92.8M 5s
    ##  46100K .......... .......... .......... .......... .......... 33% 83.4M 5s
    ##  46150K .......... .......... .......... .......... .......... 33% 92.5M 5s
    ##  46200K .......... .......... .......... .......... .......... 33% 97.6M 5s
    ##  46250K .......... .......... .......... .......... .......... 33%  113M 5s
    ##  46300K .......... .......... .......... .......... .......... 33%  119M 5s
    ##  46350K .......... .......... .......... .......... .......... 33% 83.3M 5s
    ##  46400K .......... .......... .......... .......... .......... 33% 78.0M 5s
    ##  46450K .......... .......... .......... .......... .......... 34%  105M 5s
    ##  46500K .......... .......... .......... .......... .......... 34% 99.5M 5s
    ##  46550K .......... .......... .......... .......... .......... 34%  103M 5s
    ##  46600K .......... .......... .......... .......... .......... 34% 96.8M 5s
    ##  46650K .......... .......... .......... .......... .......... 34%  113M 5s
    ##  46700K .......... .......... .......... .......... .......... 34% 97.4M 5s
    ##  46750K .......... .......... .......... .......... .......... 34% 76.3M 5s
    ##  46800K .......... .......... .......... .......... .......... 34%  111M 5s
    ##  46850K .......... .......... .......... .......... .......... 34%  114M 5s
    ##  46900K .......... .......... .......... .......... .......... 34% 90.0M 5s
    ##  46950K .......... .......... .......... .......... .......... 34%  113M 5s
    ##  47000K .......... .......... .......... .......... .......... 34% 54.1M 5s
    ##  47050K .......... .......... .......... .......... .......... 34% 37.3M 5s
    ##  47100K .......... .......... .......... .......... .......... 34% 55.3M 5s
    ##  47150K .......... .......... .......... .......... .......... 34% 99.5M 5s
    ##  47200K .......... .......... .......... .......... .......... 34% 58.9M 5s
    ##  47250K .......... .......... .......... .......... .......... 34%  104M 5s
    ##  47300K .......... .......... .......... .......... .......... 34% 42.2M 5s
    ##  47350K .......... .......... .......... .......... .......... 34% 71.1M 5s
    ##  47400K .......... .......... .......... .......... .......... 34% 72.9M 5s
    ##  47450K .......... .......... .......... .......... .......... 34% 82.8M 5s
    ##  47500K .......... .......... .......... .......... .......... 34% 43.9M 5s
    ##  47550K .......... .......... .......... .......... .......... 34% 29.2M 5s
    ##  47600K .......... .......... .......... .......... .......... 34% 82.7M 5s
    ##  47650K .......... .......... .......... .......... .......... 34% 69.3M 5s
    ##  47700K .......... .......... .......... .......... .......... 34% 84.1M 5s
    ##  47750K .......... .......... .......... .......... .......... 34%  101M 5s
    ##  47800K .......... .......... .......... .......... .......... 34% 54.0M 5s
    ##  47850K .......... .......... .......... .......... .......... 35% 45.3M 5s
    ##  47900K .......... .......... .......... .......... .......... 35% 91.1M 5s
    ##  47950K .......... .......... .......... .......... .......... 35% 55.2M 5s
    ##  48000K .......... .......... .......... .......... .......... 35% 82.5M 5s
    ##  48050K .......... .......... .......... .......... .......... 35% 43.0M 5s
    ##  48100K .......... .......... .......... .......... .......... 35% 41.6M 5s
    ##  48150K .......... .......... .......... .......... .......... 35% 92.0M 5s
    ##  48200K .......... .......... .......... .......... .......... 35% 45.6M 5s
    ##  48250K .......... .......... .......... .......... .......... 35% 54.2M 5s
    ##  48300K .......... .......... .......... .......... .......... 35% 75.0M 5s
    ##  48350K .......... .......... .......... .......... .......... 35% 95.5M 5s
    ##  48400K .......... .......... .......... .......... .......... 35% 40.9M 5s
    ##  48450K .......... .......... .......... .......... .......... 35% 44.3M 5s
    ##  48500K .......... .......... .......... .......... .......... 35% 75.9M 5s
    ##  48550K .......... .......... .......... .......... .......... 35% 68.6M 5s
    ##  48600K .......... .......... .......... .......... .......... 35% 49.1M 5s
    ##  48650K .......... .......... .......... .......... .......... 35% 74.8M 5s
    ##  48700K .......... .......... .......... .......... .......... 35% 77.5M 5s
    ##  48750K .......... .......... .......... .......... .......... 35% 65.9M 5s
    ##  48800K .......... .......... .......... .......... .......... 35% 58.2M 5s
    ##  48850K .......... .......... .......... .......... .......... 35% 39.3M 5s
    ##  48900K .......... .......... .......... .......... .......... 35% 74.8M 5s
    ##  48950K .......... .......... .......... .......... .......... 35% 90.6M 5s
    ##  49000K .......... .......... .......... .......... .......... 35% 30.6M 5s
    ##  49050K .......... .......... .......... .......... .......... 35% 76.0M 5s
    ##  49100K .......... .......... .......... .......... .......... 35% 88.2M 5s
    ##  49150K .......... .......... .......... .......... .......... 35% 53.7M 5s
    ##  49200K .......... .......... .......... .......... .......... 36% 47.4M 5s
    ##  49250K .......... .......... .......... .......... .......... 36% 42.5M 5s
    ##  49300K .......... .......... .......... .......... .......... 36% 81.0M 5s
    ##  49350K .......... .......... .......... .......... .......... 36% 80.5M 5s
    ##  49400K .......... .......... .......... .......... .......... 36% 41.2M 5s
    ##  49450K .......... .......... .......... .......... .......... 36% 68.0M 5s
    ##  49500K .......... .......... .......... .......... .......... 36% 65.8M 5s
    ##  49550K .......... .......... .......... .......... .......... 36% 94.9M 5s
    ##  49600K .......... .......... .......... .......... .......... 36% 50.6M 5s
    ##  49650K .......... .......... .......... .......... .......... 36% 56.9M 5s
    ##  49700K .......... .......... .......... .......... .......... 36% 73.6M 5s
    ##  49750K .......... .......... .......... .......... .......... 36% 44.0M 5s
    ##  49800K .......... .......... .......... .......... .......... 36% 77.9M 5s
    ##  49850K .......... .......... .......... .......... .......... 36% 39.2M 5s
    ##  49900K .......... .......... .......... .......... .......... 36%  108M 5s
    ##  49950K .......... .......... .......... .......... .......... 36% 65.4M 5s
    ##  50000K .......... .......... .......... .......... .......... 36% 51.8M 5s
    ##  50050K .......... .......... .......... .......... .......... 36% 82.5M 5s
    ##  50100K .......... .......... .......... .......... .......... 36% 56.2M 5s
    ##  50150K .......... .......... .......... .......... .......... 36% 74.8M 5s
    ##  50200K .......... .......... .......... .......... .......... 36% 37.2M 5s
    ##  50250K .......... .......... .......... .......... .......... 36% 85.5M 5s
    ##  50300K .......... .......... .......... .......... .......... 36% 49.1M 5s
    ##  50350K .......... .......... .......... .......... .......... 36% 69.2M 5s
    ##  50400K .......... .......... .......... .......... .......... 36% 51.0M 5s
    ##  50450K .......... .......... .......... .......... .......... 36% 63.1M 5s
    ##  50500K .......... .......... .......... .......... .......... 36% 57.4M 5s
    ##  50550K .......... .......... .......... .......... .......... 37% 59.1M 5s
    ##  50600K .......... .......... .......... .......... .......... 37% 63.8M 5s
    ##  50650K .......... .......... .......... .......... .......... 37% 94.6M 5s
    ##  50700K .......... .......... .......... .......... .......... 37% 34.5M 5s
    ##  50750K .......... .......... .......... .......... .......... 37% 54.3M 5s
    ##  50800K .......... .......... .......... .......... .......... 37% 70.7M 5s
    ##  50850K .......... .......... .......... .......... .......... 37% 68.6M 5s
    ##  50900K .......... .......... .......... .......... .......... 37% 48.5M 5s
    ##  50950K .......... .......... .......... .......... .......... 37% 52.9M 5s
    ##  51000K .......... .......... .......... .......... .......... 37% 87.6M 5s
    ##  51050K .......... .......... .......... .......... .......... 37% 60.0M 5s
    ##  51100K .......... .......... .......... .......... .......... 37% 84.6M 5s
    ##  51150K .......... .......... .......... .......... .......... 37% 34.3M 5s
    ##  51200K .......... .......... .......... .......... .......... 37% 63.5M 5s
    ##  51250K .......... .......... .......... .......... .......... 37% 83.9M 5s
    ##  51300K .......... .......... .......... .......... .......... 37% 61.8M 5s
    ##  51350K .......... .......... .......... .......... .......... 37% 52.2M 5s
    ##  51400K .......... .......... .......... .......... .......... 37% 37.4M 5s
    ##  51450K .......... .......... .......... .......... .......... 37% 71.6M 5s
    ##  51500K .......... .......... .......... .......... .......... 37% 83.2M 5s
    ##  51550K .......... .......... .......... .......... .......... 37% 81.7M 5s
    ##  51600K .......... .......... .......... .......... .......... 37% 52.4M 5s
    ##  51650K .......... .......... .......... .......... .......... 37% 96.3M 5s
    ##  51700K .......... .......... .......... .......... .......... 37% 40.3M 5s
    ##  51750K .......... .......... .......... .......... .......... 37% 58.4M 5s
    ##  51800K .......... .......... .......... .......... .......... 37% 36.2M 5s
    ##  51850K .......... .......... .......... .......... .......... 37% 92.6M 5s
    ##  51900K .......... .......... .......... .......... .......... 37% 59.5M 5s
    ##  51950K .......... .......... .......... .......... .......... 38% 80.7M 5s
    ##  52000K .......... .......... .......... .......... .......... 38% 61.5M 5s
    ##  52050K .......... .......... .......... .......... .......... 38% 43.3M 5s
    ##  52100K .......... .......... .......... .......... .......... 38% 76.7M 5s
    ##  52150K .......... .......... .......... .......... .......... 38% 39.0M 5s
    ##  52200K .......... .......... .......... .......... .......... 38% 68.4M 5s
    ##  52250K .......... .......... .......... .......... .......... 38% 83.9M 5s
    ##  52300K .......... .......... .......... .......... .......... 38%  100M 5s
    ##  52350K .......... .......... .......... .......... .......... 38% 46.5M 5s
    ##  52400K .......... .......... .......... .......... .......... 38% 46.6M 5s
    ##  52450K .......... .......... .......... .......... .......... 38% 60.0M 5s
    ##  52500K .......... .......... .......... .......... .......... 38% 94.8M 5s
    ##  52550K .......... .......... .......... .......... .......... 38% 43.9M 5s
    ##  52600K .......... .......... .......... .......... .......... 38% 68.4M 5s
    ##  52650K .......... .......... .......... .......... .......... 38% 43.1M 5s
    ##  52700K .......... .......... .......... .......... .......... 38% 76.0M 5s
    ##  52750K .......... .......... .......... .......... .......... 38% 90.1M 5s
    ##  52800K .......... .......... .......... .......... .......... 38% 79.7M 5s
    ##  52850K .......... .......... .......... .......... .......... 38% 33.4M 5s
    ##  52900K .......... .......... .......... .......... .......... 38% 53.5M 5s
    ##  52950K .......... .......... .......... .......... .......... 38% 53.3M 5s
    ##  53000K .......... .......... .......... .......... .......... 38% 58.4M 4s
    ##  53050K .......... .......... .......... .......... .......... 38%  102M 4s
    ##  53100K .......... .......... .......... .......... .......... 38% 73.0M 4s
    ##  53150K .......... .......... .......... .......... .......... 38% 38.0M 4s
    ##  53200K .......... .......... .......... .......... .......... 38% 60.3M 4s
    ##  53250K .......... .......... .......... .......... .......... 38% 47.1M 4s
    ##  53300K .......... .......... .......... .......... .......... 39% 63.4M 4s
    ##  53350K .......... .......... .......... .......... .......... 39% 72.4M 4s
    ##  53400K .......... .......... .......... .......... .......... 39% 40.5M 4s
    ##  53450K .......... .......... .......... .......... .......... 39% 81.0M 4s
    ##  53500K .......... .......... .......... .......... .......... 39% 88.3M 4s
    ##  53550K .......... .......... .......... .......... .......... 39% 72.8M 4s
    ##  53600K .......... .......... .......... .......... .......... 39% 48.5M 4s
    ##  53650K .......... .......... .......... .......... .......... 39% 84.0M 4s
    ##  53700K .......... .......... .......... .......... .......... 39% 37.3M 4s
    ##  53750K .......... .......... .......... .......... .......... 39% 93.7M 4s
    ##  53800K .......... .......... .......... .......... .......... 39% 50.3M 4s
    ##  53850K .......... .......... .......... .......... .......... 39% 57.9M 4s
    ##  53900K .......... .......... .......... .......... .......... 39% 74.1M 4s
    ##  53950K .......... .......... .......... .......... .......... 39% 14.6M 4s
    ##  54000K .......... .......... .......... .......... .......... 39% 98.5M 4s
    ##  54050K .......... .......... .......... .......... .......... 39% 51.1M 4s
    ##  54100K .......... .......... .......... .......... .......... 39% 18.4M 4s
    ##  54150K .......... .......... .......... .......... .......... 39%  107M 4s
    ##  54200K .......... .......... .......... .......... .......... 39%  113M 4s
    ##  54250K .......... .......... .......... .......... .......... 39%  119M 4s
    ##  54300K .......... .......... .......... .......... .......... 39%  114M 4s
    ##  54350K .......... .......... .......... .......... .......... 39% 83.8M 4s
    ##  54400K .......... .......... .......... .......... .......... 39% 90.2M 4s
    ##  54450K .......... .......... .......... .......... .......... 39%  100M 4s
    ##  54500K .......... .......... .......... .......... .......... 39% 75.5M 4s
    ##  54550K .......... .......... .......... .......... .......... 39%  101M 4s
    ##  54600K .......... .......... .......... .......... .......... 39%  116M 4s
    ##  54650K .......... .......... .......... .......... .......... 40%  119M 4s
    ##  54700K .......... .......... .......... .......... .......... 40% 88.3M 4s
    ##  54750K .......... .......... .......... .......... .......... 40%  121M 4s
    ##  54800K .......... .......... .......... .......... .......... 40% 99.3M 4s
    ##  54850K .......... .......... .......... .......... .......... 40% 92.4M 4s
    ##  54900K .......... .......... .......... .......... .......... 40% 92.9M 4s
    ##  54950K .......... .......... .......... .......... .......... 40% 87.7M 4s
    ##  55000K .......... .......... .......... .......... .......... 40% 93.3M 4s
    ##  55050K .......... .......... .......... .......... .......... 40% 89.9M 4s
    ##  55100K .......... .......... .......... .......... .......... 40% 79.8M 4s
    ##  55150K .......... .......... .......... .......... .......... 40%  103M 4s
    ##  55200K .......... .......... .......... .......... .......... 40% 40.3M 4s
    ##  55250K .......... .......... .......... .......... .......... 40% 24.0M 4s
    ##  55300K .......... .......... .......... .......... .......... 40% 54.8M 4s
    ##  55350K .......... .......... .......... .......... .......... 40% 71.2M 4s
    ##  55400K .......... .......... .......... .......... .......... 40% 67.4M 4s
    ##  55450K .......... .......... .......... .......... .......... 40% 80.9M 4s
    ##  55500K .......... .......... .......... .......... .......... 40% 58.4M 4s
    ##  55550K .......... .......... .......... .......... .......... 40% 90.1M 4s
    ##  55600K .......... .......... .......... .......... .......... 40% 77.5M 4s
    ##  55650K .......... .......... .......... .......... .......... 40% 84.3M 4s
    ##  55700K .......... .......... .......... .......... .......... 40% 97.2M 4s
    ##  55750K .......... .......... .......... .......... .......... 40% 85.7M 4s
    ##  55800K .......... .......... .......... .......... .......... 40% 59.5M 4s
    ##  55850K .......... .......... .......... .......... .......... 40% 38.7M 4s
    ##  55900K .......... .......... .......... .......... .......... 40% 75.9M 4s
    ##  55950K .......... .......... .......... .......... .......... 40% 45.0M 4s
    ##  56000K .......... .......... .......... .......... .......... 40% 33.7M 4s
    ##  56050K .......... .......... .......... .......... .......... 41% 87.1M 4s
    ##  56100K .......... .......... .......... .......... .......... 41% 34.6M 4s
    ##  56150K .......... .......... .......... .......... .......... 41% 72.0M 4s
    ##  56200K .......... .......... .......... .......... .......... 41% 86.0M 4s
    ##  56250K .......... .......... .......... .......... .......... 41% 67.8M 4s
    ##  56300K .......... .......... .......... .......... .......... 41% 55.6M 4s
    ##  56350K .......... .......... .......... .......... .......... 41% 81.4M 4s
    ##  56400K .......... .......... .......... .......... .......... 41% 88.6M 4s
    ##  56450K .......... .......... .......... .......... .......... 41% 39.5M 4s
    ##  56500K .......... .......... .......... .......... .......... 41% 86.1M 4s
    ##  56550K .......... .......... .......... .......... .......... 41%  102M 4s
    ##  56600K .......... .......... .......... .......... .......... 41% 74.2M 4s
    ##  56650K .......... .......... .......... .......... .......... 41% 47.9M 4s
    ##  56700K .......... .......... .......... .......... .......... 41% 79.6M 4s
    ##  56750K .......... .......... .......... .......... .......... 41% 38.5M 4s
    ##  56800K .......... .......... .......... .......... .......... 41% 40.3M 4s
    ##  56850K .......... .......... .......... .......... .......... 41% 73.8M 4s
    ##  56900K .......... .......... .......... .......... .......... 41% 60.2M 4s
    ##  56950K .......... .......... .......... .......... .......... 41% 77.7M 4s
    ##  57000K .......... .......... .......... .......... .......... 41% 34.6M 4s
    ##  57050K .......... .......... .......... .......... .......... 41% 79.8M 4s
    ##  57100K .......... .......... .......... .......... .......... 41% 82.5M 4s
    ##  57150K .......... .......... .......... .......... .......... 41% 54.2M 4s
    ##  57200K .......... .......... .......... .......... .......... 41% 65.4M 4s
    ##  57250K .......... .......... .......... .......... .......... 41% 88.5M 4s
    ##  57300K .......... .......... .......... .......... .......... 41% 43.5M 4s
    ##  57350K .......... .......... .......... .......... .......... 41% 62.8M 4s
    ##  57400K .......... .......... .......... .......... .......... 42% 46.7M 4s
    ##  57450K .......... .......... .......... .......... .......... 42% 78.6M 4s
    ##  57500K .......... .......... .......... .......... .......... 42% 86.8M 4s
    ##  57550K .......... .......... .......... .......... .......... 42% 37.8M 4s
    ##  57600K .......... .......... .......... .......... .......... 42% 66.8M 4s
    ##  57650K .......... .......... .......... .......... .......... 42% 42.8M 4s
    ##  57700K .......... .......... .......... .......... .......... 42% 72.5M 4s
    ##  57750K .......... .......... .......... .......... .......... 42% 71.9M 4s
    ##  57800K .......... .......... .......... .......... .......... 42% 40.0M 4s
    ##  57850K .......... .......... .......... .......... .......... 42% 79.1M 4s
    ##  57900K .......... .......... .......... .......... .......... 42% 33.9M 4s
    ##  57950K .......... .......... .......... .......... .......... 42% 86.1M 4s
    ##  58000K .......... .......... .......... .......... .......... 42% 51.8M 4s
    ##  58050K .......... .......... .......... .......... .......... 42% 80.8M 4s
    ##  58100K .......... .......... .......... .......... .......... 42% 76.1M 4s
    ##  58150K .......... .......... .......... .......... .......... 42% 57.3M 4s
    ##  58200K .......... .......... .......... .......... .......... 42% 37.4M 4s
    ##  58250K .......... .......... .......... .......... .......... 42% 73.6M 4s
    ##  58300K .......... .......... .......... .......... .......... 42% 54.2M 4s
    ##  58350K .......... .......... .......... .......... .......... 42% 76.8M 4s
    ##  58400K .......... .......... .......... .......... .......... 42% 67.7M 4s
    ##  58450K .......... .......... .......... .......... .......... 42% 80.8M 4s
    ##  58500K .......... .......... .......... .......... .......... 42% 78.6M 4s
    ##  58550K .......... .......... .......... .......... .......... 42% 48.3M 4s
    ##  58600K .......... .......... .......... .......... .......... 42% 57.7M 4s
    ##  58650K .......... .......... .......... .......... .......... 42% 32.8M 4s
    ##  58700K .......... .......... .......... .......... .......... 42% 62.5M 4s
    ##  58750K .......... .......... .......... .......... .......... 43% 69.9M 4s
    ##  58800K .......... .......... .......... .......... .......... 43% 74.1M 4s
    ##  58850K .......... .......... .......... .......... .......... 43% 58.7M 4s
    ##  58900K .......... .......... .......... .......... .......... 43% 59.2M 4s
    ##  58950K .......... .......... .......... .......... .......... 43% 46.4M 4s
    ##  59000K .......... .......... .......... .......... .......... 43% 75.4M 4s
    ##  59050K .......... .......... .......... .......... .......... 43% 53.1M 4s
    ##  59100K .......... .......... .......... .......... .......... 43% 61.6M 4s
    ##  59150K .......... .......... .......... .......... .......... 43% 61.7M 4s
    ##  59200K .......... .......... .......... .......... .......... 43% 73.9M 4s
    ##  59250K .......... .......... .......... .......... .......... 43% 58.7M 4s
    ##  59300K .......... .......... .......... .......... .......... 43% 58.9M 4s
    ##  59350K .......... .......... .......... .......... .......... 43% 46.1M 4s
    ##  59400K .......... .......... .......... .......... .......... 43% 78.5M 4s
    ##  59450K .......... .......... .......... .......... .......... 43% 63.9M 4s
    ##  59500K .......... .......... .......... .......... .......... 43% 53.4M 4s
    ##  59550K .......... .......... .......... .......... .......... 43% 63.7M 4s
    ##  59600K .......... .......... .......... .......... .......... 43% 78.3M 4s
    ##  59650K .......... .......... .......... .......... .......... 43% 63.6M 4s
    ##  59700K .......... .......... .......... .......... .......... 43% 43.1M 4s
    ##  59750K .......... .......... .......... .......... .......... 43% 60.4M 4s
    ##  59800K .......... .......... .......... .......... .......... 43% 48.8M 4s
    ##  59850K .......... .......... .......... .......... .......... 43% 88.2M 4s
    ##  59900K .......... .......... .......... .......... .......... 43% 66.8M 4s
    ##  59950K .......... .......... .......... .......... .......... 43% 62.0M 4s
    ##  60000K .......... .......... .......... .......... .......... 43% 78.1M 4s
    ##  60050K .......... .......... .......... .......... .......... 43% 36.4M 4s
    ##  60100K .......... .......... .......... .......... .......... 43% 81.8M 4s
    ##  60150K .......... .......... .......... .......... .......... 44% 56.7M 4s
    ##  60200K .......... .......... .......... .......... .......... 44% 52.2M 4s
    ##  60250K .......... .......... .......... .......... .......... 44% 80.8M 4s
    ##  60300K .......... .......... .......... .......... .......... 44% 49.6M 4s
    ##  60350K .......... .......... .......... .......... .......... 44% 46.8M 4s
    ##  60400K .......... .......... .......... .......... .......... 44% 90.0M 4s
    ##  60450K .......... .......... .......... .......... .......... 44% 34.7M 4s
    ##  60500K .......... .......... .......... .......... .......... 44% 68.2M 4s
    ##  60550K .......... .......... .......... .......... .......... 44% 70.8M 4s
    ##  60600K .......... .......... .......... .......... .......... 44% 85.4M 4s
    ##  60650K .......... .......... .......... .......... .......... 44% 48.8M 4s
    ##  60700K .......... .......... .......... .......... .......... 44% 72.7M 4s
    ##  60750K .......... .......... .......... .......... .......... 44% 90.1M 4s
    ##  60800K .......... .......... .......... .......... .......... 44% 74.2M 4s
    ##  60850K .......... .......... .......... .......... .......... 44% 25.7M 4s
    ##  60900K .......... .......... .......... .......... .......... 44% 72.8M 4s
    ##  60950K .......... .......... .......... .......... .......... 44% 80.4M 4s
    ##  61000K .......... .......... .......... .......... .......... 44% 81.5M 4s
    ##  61050K .......... .......... .......... .......... .......... 44% 54.8M 4s
    ##  61100K .......... .......... .......... .......... .......... 44% 76.8M 4s
    ##  61150K .......... .......... .......... .......... .......... 44% 89.5M 4s
    ##  61200K .......... .......... .......... .......... .......... 44% 23.9M 4s
    ##  61250K .......... .......... .......... .......... .......... 44% 80.6M 4s
    ##  61300K .......... .......... .......... .......... .......... 44% 96.6M 4s
    ##  61350K .......... .......... .......... .......... .......... 44% 65.7M 4s
    ##  61400K .......... .......... .......... .......... .......... 44% 31.3M 4s
    ##  61450K .......... .......... .......... .......... .......... 44% 86.6M 4s
    ##  61500K .......... .......... .......... .......... .......... 45% 99.9M 4s
    ##  61550K .......... .......... .......... .......... .......... 45% 76.3M 4s
    ##  61600K .......... .......... .......... .......... .......... 45% 65.1M 4s
    ##  61650K .......... .......... .......... .......... .......... 45% 49.6M 4s
    ##  61700K .......... .......... .......... .......... .......... 45% 39.7M 4s
    ##  61750K .......... .......... .......... .......... .......... 45% 71.1M 4s
    ##  61800K .......... .......... .......... .......... .......... 45% 89.0M 4s
    ##  61850K .......... .......... .......... .......... .......... 45% 80.9M 4s
    ##  61900K .......... .......... .......... .......... .......... 45% 76.1M 4s
    ##  61950K .......... .......... .......... .......... .......... 45% 47.3M 4s
    ##  62000K .......... .......... .......... .......... .......... 45% 80.2M 4s
    ##  62050K .......... .......... .......... .......... .......... 45% 32.2M 4s
    ##  62100K .......... .......... .......... .......... .......... 45% 84.5M 4s
    ##  62150K .......... .......... .......... .......... .......... 45% 47.7M 4s
    ##  62200K .......... .......... .......... .......... .......... 45% 78.4M 4s
    ##  62250K .......... .......... .......... .......... .......... 45% 70.0M 4s
    ##  62300K .......... .......... .......... .......... .......... 45% 66.5M 4s
    ##  62350K .......... .......... .......... .......... .......... 45% 36.8M 4s
    ##  62400K .......... .......... .......... .......... .......... 45% 86.0M 4s
    ##  62450K .......... .......... .......... .......... .......... 45% 45.4M 4s
    ##  62500K .......... .......... .......... .......... .......... 45% 78.2M 4s
    ##  62550K .......... .......... .......... .......... .......... 45% 84.5M 4s
    ##  62600K .......... .......... .......... .......... .......... 45% 56.7M 4s
    ##  62650K .......... .......... .......... .......... .......... 45% 52.5M 4s
    ##  62700K .......... .......... .......... .......... .......... 45% 79.5M 4s
    ##  62750K .......... .......... .......... .......... .......... 45% 46.0M 4s
    ##  62800K .......... .......... .......... .......... .......... 45% 64.5M 4s
    ##  62850K .......... .......... .......... .......... .......... 46% 73.6M 4s
    ##  62900K .......... .......... .......... .......... .......... 46% 56.9M 4s
    ##  62950K .......... .......... .......... .......... .......... 46% 53.0M 4s
    ##  63000K .......... .......... .......... .......... .......... 46% 52.1M 4s
    ##  63050K .......... .......... .......... .......... .......... 46% 68.9M 4s
    ##  63100K .......... .......... .......... .......... .......... 46% 44.2M 4s
    ##  63150K .......... .......... .......... .......... .......... 46% 55.3M 4s
    ##  63200K .......... .......... .......... .......... .......... 46% 52.8M 4s
    ##  63250K .......... .......... .......... .......... .......... 46% 80.6M 4s
    ##  63300K .......... .......... .......... .......... .......... 46% 62.4M 3s
    ##  63350K .......... .......... .......... .......... .......... 46% 58.0M 3s
    ##  63400K .......... .......... .......... .......... .......... 46% 88.2M 3s
    ##  63450K .......... .......... .......... .......... .......... 46% 53.6M 3s
    ##  63500K .......... .......... .......... .......... .......... 46% 55.8M 3s
    ##  63550K .......... .......... .......... .......... .......... 46% 79.5M 3s
    ##  63600K .......... .......... .......... .......... .......... 46% 64.7M 3s
    ##  63650K .......... .......... .......... .......... .......... 46% 37.7M 3s
    ##  63700K .......... .......... .......... .......... .......... 46% 96.2M 3s
    ##  63750K .......... .......... .......... .......... .......... 46% 67.7M 3s
    ##  63800K .......... .......... .......... .......... .......... 46% 85.3M 3s
    ##  63850K .......... .......... .......... .......... .......... 46% 34.5M 3s
    ##  63900K .......... .......... .......... .......... .......... 46% 66.4M 3s
    ##  63950K .......... .......... .......... .......... .......... 46% 30.5M 3s
    ##  64000K .......... .......... .......... .......... .......... 46% 52.2M 3s
    ##  64050K .......... .......... .......... .......... .......... 46% 66.9M 3s
    ##  64100K .......... .......... .......... .......... .......... 46%  105M 3s
    ##  64150K .......... .......... .......... .......... .......... 46% 33.5M 3s
    ##  64200K .......... .......... .......... .......... .......... 46%  112M 3s
    ##  64250K .......... .......... .......... .......... .......... 47% 95.9M 3s
    ##  64300K .......... .......... .......... .......... .......... 47% 91.0M 3s
    ##  64350K .......... .......... .......... .......... .......... 47% 78.5M 3s
    ##  64400K .......... .......... .......... .......... .......... 47% 78.0M 3s
    ##  64450K .......... .......... .......... .......... .......... 47%  104M 3s
    ##  64500K .......... .......... .......... .......... .......... 47% 57.2M 3s
    ##  64550K .......... .......... .......... .......... .......... 47%  107M 3s
    ##  64600K .......... .......... .......... .......... .......... 47% 83.1M 3s
    ##  64650K .......... .......... .......... .......... .......... 47% 82.6M 3s
    ##  64700K .......... .......... .......... .......... .......... 47% 36.5M 3s
    ##  64750K .......... .......... .......... .......... .......... 47% 92.5M 3s
    ##  64800K .......... .......... .......... .......... .......... 47% 51.4M 3s
    ##  64850K .......... .......... .......... .......... .......... 47% 35.9M 3s
    ##  64900K .......... .......... .......... .......... .......... 47% 57.4M 3s
    ##  64950K .......... .......... .......... .......... .......... 47% 59.0M 3s
    ##  65000K .......... .......... .......... .......... .......... 47% 20.5M 3s
    ##  65050K .......... .......... .......... .......... .......... 47% 47.9M 3s
    ##  65100K .......... .......... .......... .......... .......... 47% 85.9M 3s
    ##  65150K .......... .......... .......... .......... .......... 47%  112M 3s
    ##  65200K .......... .......... .......... .......... .......... 47% 62.6M 3s
    ##  65250K .......... .......... .......... .......... .......... 47% 50.4M 3s
    ##  65300K .......... .......... .......... .......... .......... 47% 54.9M 3s
    ##  65350K .......... .......... .......... .......... .......... 47% 88.1M 3s
    ##  65400K .......... .......... .......... .......... .......... 47% 88.7M 3s
    ##  65450K .......... .......... .......... .......... .......... 47% 64.9M 3s
    ##  65500K .......... .......... .......... .......... .......... 47% 77.6M 3s
    ##  65550K .......... .......... .......... .......... .......... 47% 85.0M 3s
    ##  65600K .......... .......... .......... .......... .......... 48%  113M 3s
    ##  65650K .......... .......... .......... .......... .......... 48% 90.2M 3s
    ##  65700K .......... .......... .......... .......... .......... 48% 64.3M 3s
    ##  65750K .......... .......... .......... .......... .......... 48% 28.3M 3s
    ##  65800K .......... .......... .......... .......... .......... 48% 54.9M 3s
    ##  65850K .......... .......... .......... .......... .......... 48% 28.7M 3s
    ##  65900K .......... .......... .......... .......... .......... 48% 78.5M 3s
    ##  65950K .......... .......... .......... .......... .......... 48% 87.9M 3s
    ##  66000K .......... .......... .......... .......... .......... 48% 56.9M 3s
    ##  66050K .......... .......... .......... .......... .......... 48% 61.7M 3s
    ##  66100K .......... .......... .......... .......... .......... 48% 76.5M 3s
    ##  66150K .......... .......... .......... .......... .......... 48% 67.7M 3s
    ##  66200K .......... .......... .......... .......... .......... 48% 88.7M 3s
    ##  66250K .......... .......... .......... .......... .......... 48% 63.5M 3s
    ##  66300K .......... .......... .......... .......... .......... 48% 46.7M 3s
    ##  66350K .......... .......... .......... .......... .......... 48% 75.7M 3s
    ##  66400K .......... .......... .......... .......... .......... 48% 89.0M 3s
    ##  66450K .......... .......... .......... .......... .......... 48% 64.6M 3s
    ##  66500K .......... .......... .......... .......... .......... 48% 55.3M 3s
    ##  66550K .......... .......... .......... .......... .......... 48% 78.2M 3s
    ##  66600K .......... .......... .......... .......... .......... 48% 27.2M 3s
    ##  66650K .......... .......... .......... .......... .......... 48% 85.5M 3s
    ##  66700K .......... .......... .......... .......... .......... 48% 64.9M 3s
    ##  66750K .......... .......... .......... .......... .......... 48% 44.0M 3s
    ##  66800K .......... .......... .......... .......... .......... 48% 69.1M 3s
    ##  66850K .......... .......... .......... .......... .......... 48% 81.2M 3s
    ##  66900K .......... .......... .......... .......... .......... 48% 48.2M 3s
    ##  66950K .......... .......... .......... .......... .......... 49% 39.8M 3s
    ##  67000K .......... .......... .......... .......... .......... 49% 60.1M 3s
    ##  67050K .......... .......... .......... .......... .......... 49% 92.4M 3s
    ##  67100K .......... .......... .......... .......... .......... 49% 70.8M 3s
    ##  67150K .......... .......... .......... .......... .......... 49% 82.7M 3s
    ##  67200K .......... .......... .......... .......... .......... 49% 44.5M 3s
    ##  67250K .......... .......... .......... .......... .......... 49% 59.6M 3s
    ##  67300K .......... .......... .......... .......... .......... 49% 44.7M 3s
    ##  67350K .......... .......... .......... .......... .......... 49% 77.6M 3s
    ##  67400K .......... .......... .......... .......... .......... 49% 61.3M 3s
    ##  67450K .......... .......... .......... .......... .......... 49% 91.3M 3s
    ##  67500K .......... .......... .......... .......... .......... 49% 36.5M 3s
    ##  67550K .......... .......... .......... .......... .......... 49% 68.6M 3s
    ##  67600K .......... .......... .......... .......... .......... 49% 76.4M 3s
    ##  67650K .......... .......... .......... .......... .......... 49% 79.8M 3s
    ##  67700K .......... .......... .......... .......... .......... 49% 41.3M 3s
    ##  67750K .......... .......... .......... .......... .......... 49% 36.3M 3s
    ##  67800K .......... .......... .......... .......... .......... 49% 95.5M 3s
    ##  67850K .......... .......... .......... .......... .......... 49% 84.1M 3s
    ##  67900K .......... .......... .......... .......... .......... 49% 72.1M 3s
    ##  67950K .......... .......... .......... .......... .......... 49% 81.9M 3s
    ##  68000K .......... .......... .......... .......... .......... 49% 68.9M 3s
    ##  68050K .......... .......... .......... .......... .......... 49% 51.5M 3s
    ##  68100K .......... .......... .......... .......... .......... 49% 51.3M 3s
    ##  68150K .......... .......... .......... .......... .......... 49% 30.7M 3s
    ##  68200K .......... .......... .......... .......... .......... 49% 74.8M 3s
    ##  68250K .......... .......... .......... .......... .......... 49% 98.5M 3s
    ##  68300K .......... .......... .......... .......... .......... 49% 82.7M 3s
    ##  68350K .......... .......... .......... .......... .......... 50% 42.3M 3s
    ##  68400K .......... .......... .......... .......... .......... 50% 73.8M 3s
    ##  68450K .......... .......... .......... .......... .......... 50% 45.8M 3s
    ##  68500K .......... .......... .......... .......... .......... 50% 93.7M 3s
    ##  68550K .......... .......... .......... .......... .......... 50% 42.7M 3s
    ##  68600K .......... .......... .......... .......... .......... 50% 84.8M 3s
    ##  68650K .......... .......... .......... .......... .......... 50% 56.2M 3s
    ##  68700K .......... .......... .......... .......... .......... 50% 46.4M 3s
    ##  68750K .......... .......... .......... .......... .......... 50% 75.5M 3s
    ##  68800K .......... .......... .......... .......... .......... 50%  104M 3s
    ##  68850K .......... .......... .......... .......... .......... 50% 50.1M 3s
    ##  68900K .......... .......... .......... .......... .......... 50% 41.2M 3s
    ##  68950K .......... .......... .......... .......... .......... 50% 67.9M 3s
    ##  69000K .......... .......... .......... .......... .......... 50% 95.6M 3s
    ##  69050K .......... .......... .......... .......... .......... 50% 56.4M 3s
    ##  69100K .......... .......... .......... .......... .......... 50% 42.7M 3s
    ##  69150K .......... .......... .......... .......... .......... 50% 71.9M 3s
    ##  69200K .......... .......... .......... .......... .......... 50% 83.8M 3s
    ##  69250K .......... .......... .......... .......... .......... 50% 63.5M 3s
    ##  69300K .......... .......... .......... .......... .......... 50% 46.6M 3s
    ##  69350K .......... .......... .......... .......... .......... 50% 77.9M 3s
    ##  69400K .......... .......... .......... .......... .......... 50% 40.3M 3s
    ##  69450K .......... .......... .......... .......... .......... 50% 79.6M 3s
    ##  69500K .......... .......... .......... .......... .......... 50% 78.6M 3s
    ##  69550K .......... .......... .......... .......... .......... 50% 46.5M 3s
    ##  69600K .......... .......... .......... .......... .......... 50% 60.4M 3s
    ##  69650K .......... .......... .......... .......... .......... 50% 48.7M 3s
    ##  69700K .......... .......... .......... .......... .......... 51% 86.5M 3s
    ##  69750K .......... .......... .......... .......... .......... 51% 59.4M 3s
    ##  69800K .......... .......... .......... .......... .......... 51% 19.6M 3s
    ##  69850K .......... .......... .......... .......... .......... 51% 82.5M 3s
    ##  69900K .......... .......... .......... .......... .......... 51% 65.0M 3s
    ##  69950K .......... .......... .......... .......... .......... 51% 52.9M 3s
    ##  70000K .......... .......... .......... .......... .......... 51% 59.9M 3s
    ##  70050K .......... .......... .......... .......... .......... 51% 51.2M 3s
    ##  70100K .......... .......... .......... .......... .......... 51% 35.5M 3s
    ##  70150K .......... .......... .......... .......... .......... 51% 87.2M 3s
    ##  70200K .......... .......... .......... .......... .......... 51% 92.8M 3s
    ##  70250K .......... .......... .......... .......... .......... 51% 67.9M 3s
    ##  70300K .......... .......... .......... .......... .......... 51% 43.0M 3s
    ##  70350K .......... .......... .......... .......... .......... 51% 93.2M 3s
    ##  70400K .......... .......... .......... .......... .......... 51% 58.0M 3s
    ##  70450K .......... .......... .......... .......... .......... 51% 59.9M 3s
    ##  70500K .......... .......... .......... .......... .......... 51% 54.2M 3s
    ##  70550K .......... .......... .......... .......... .......... 51% 80.6M 3s
    ##  70600K .......... .......... .......... .......... .......... 51%  107M 3s
    ##  70650K .......... .......... .......... .......... .......... 51% 36.3M 3s
    ##  70700K .......... .......... .......... .......... .......... 51% 26.6M 3s
    ##  70750K .......... .......... .......... .......... .......... 51%  102M 3s
    ##  70800K .......... .......... .......... .......... .......... 51% 31.8M 3s
    ##  70850K .......... .......... .......... .......... .......... 51% 51.5M 3s
    ##  70900K .......... .......... .......... .......... .......... 51% 34.8M 3s
    ##  70950K .......... .......... .......... .......... .......... 51%  104M 3s
    ##  71000K .......... .......... .......... .......... .......... 51%  111M 3s
    ##  71050K .......... .......... .......... .......... .......... 52%  122M 3s
    ##  71100K .......... .......... .......... .......... .......... 52%  126M 3s
    ##  71150K .......... .......... .......... .......... .......... 52%  122M 3s
    ##  71200K .......... .......... .......... .......... .......... 52% 91.8M 3s
    ##  71250K .......... .......... .......... .......... .......... 52%  121M 3s
    ##  71300K .......... .......... .......... .......... .......... 52%  112M 3s
    ##  71350K .......... .......... .......... .......... .......... 52%  111M 3s
    ##  71400K .......... .......... .......... .......... .......... 52%  117M 3s
    ##  71450K .......... .......... .......... .......... .......... 52% 96.6M 3s
    ##  71500K .......... .......... .......... .......... .......... 52%  112M 3s
    ##  71550K .......... .......... .......... .......... .......... 52%  123M 3s
    ##  71600K .......... .......... .......... .......... .......... 52% 91.1M 3s
    ##  71650K .......... .......... .......... .......... .......... 52%  122M 3s
    ##  71700K .......... .......... .......... .......... .......... 52% 32.7M 3s
    ##  71750K .......... .......... .......... .......... .......... 52% 20.0M 3s
    ##  71800K .......... .......... .......... .......... .......... 52% 57.7M 3s
    ##  71850K .......... .......... .......... .......... .......... 52% 15.1M 3s
    ##  71900K .......... .......... .......... .......... .......... 52% 33.8M 3s
    ##  71950K .......... .......... .......... .......... .......... 52% 22.5M 3s
    ##  72000K .......... .......... .......... .......... .......... 52% 27.7M 3s
    ##  72050K .......... .......... .......... .......... .......... 52%  105M 3s
    ##  72100K .......... .......... .......... .......... .......... 52% 54.5M 3s
    ##  72150K .......... .......... .......... .......... .......... 52% 68.1M 3s
    ##  72200K .......... .......... .......... .......... .......... 52% 44.1M 3s
    ##  72250K .......... .......... .......... .......... .......... 52%  123M 3s
    ##  72300K .......... .......... .......... .......... .......... 52% 26.8M 3s
    ##  72350K .......... .......... .......... .......... .......... 52% 86.9M 3s
    ##  72400K .......... .......... .......... .......... .......... 52%  116M 3s
    ##  72450K .......... .......... .......... .......... .......... 53% 57.8M 3s
    ##  72500K .......... .......... .......... .......... .......... 53% 30.5M 3s
    ##  72550K .......... .......... .......... .......... .......... 53% 50.2M 3s
    ##  72600K .......... .......... .......... .......... .......... 53%  118M 3s
    ##  72650K .......... .......... .......... .......... .......... 53%  124M 3s
    ##  72700K .......... .......... .......... .......... .......... 53% 94.8M 3s
    ##  72750K .......... .......... .......... .......... .......... 53%  109M 3s
    ##  72800K .......... .......... .......... .......... .......... 53%  107M 3s
    ##  72850K .......... .......... .......... .......... .......... 53%  121M 3s
    ##  72900K .......... .......... .......... .......... .......... 53%  104M 3s
    ##  72950K .......... .......... .......... .......... .......... 53% 78.6M 3s
    ##  73000K .......... .......... .......... .......... .......... 53%  119M 3s
    ##  73050K .......... .......... .......... .......... .......... 53%  120M 3s
    ##  73100K .......... .......... .......... .......... .......... 53% 95.3M 3s
    ##  73150K .......... .......... .......... .......... .......... 53%  110M 3s
    ##  73200K .......... .......... .......... .......... .......... 53%  115M 3s
    ##  73250K .......... .......... .......... .......... .......... 53% 83.7M 3s
    ##  73300K .......... .......... .......... .......... .......... 53%  111M 3s
    ##  73350K .......... .......... .......... .......... .......... 53%  111M 3s
    ##  73400K .......... .......... .......... .......... .......... 53%  109M 3s
    ##  73450K .......... .......... .......... .......... .......... 53% 98.5M 3s
    ##  73500K .......... .......... .......... .......... .......... 53% 76.7M 3s
    ##  73550K .......... .......... .......... .......... .......... 53%  127M 3s
    ##  73600K .......... .......... .......... .......... .......... 53% 98.7M 3s
    ##  73650K .......... .......... .......... .......... .......... 53%  101M 3s
    ##  73700K .......... .......... .......... .......... .......... 53%  108M 3s
    ##  73750K .......... .......... .......... .......... .......... 53% 96.3M 3s
    ##  73800K .......... .......... .......... .......... .......... 54%  118M 3s
    ##  73850K .......... .......... .......... .......... .......... 54% 76.0M 3s
    ##  73900K .......... .......... .......... .......... .......... 54% 34.9M 3s
    ##  73950K .......... .......... .......... .......... .......... 54% 44.3M 3s
    ##  74000K .......... .......... .......... .......... .......... 54% 58.3M 3s
    ##  74050K .......... .......... .......... .......... .......... 54% 88.3M 3s
    ##  74100K .......... .......... .......... .......... .......... 54% 86.1M 3s
    ##  74150K .......... .......... .......... .......... .......... 54% 96.0M 3s
    ##  74200K .......... .......... .......... .......... .......... 54% 75.1M 3s
    ##  74250K .......... .......... .......... .......... .......... 54% 69.1M 3s
    ##  74300K .......... .......... .......... .......... .......... 54%  105M 3s
    ##  74350K .......... .......... .......... .......... .......... 54% 68.0M 3s
    ##  74400K .......... .......... .......... .......... .......... 54% 67.4M 3s
    ##  74450K .......... .......... .......... .......... .......... 54% 45.9M 3s
    ##  74500K .......... .......... .......... .......... .......... 54% 44.9M 3s
    ##  74550K .......... .......... .......... .......... .......... 54% 43.7M 3s
    ##  74600K .......... .......... .......... .......... .......... 54% 75.6M 3s
    ##  74650K .......... .......... .......... .......... .......... 54% 37.6M 3s
    ##  74700K .......... .......... .......... .......... .......... 54% 36.0M 3s
    ##  74750K .......... .......... .......... .......... .......... 54% 89.9M 3s
    ##  74800K .......... .......... .......... .......... .......... 54% 40.8M 3s
    ##  74850K .......... .......... .......... .......... .......... 54% 73.1M 3s
    ##  74900K .......... .......... .......... .......... .......... 54%  110M 3s
    ##  74950K .......... .......... .......... .......... .......... 54% 83.8M 3s
    ##  75000K .......... .......... .......... .......... .......... 54% 57.9M 3s
    ##  75050K .......... .......... .......... .......... .......... 54% 68.1M 3s
    ##  75100K .......... .......... .......... .......... .......... 54% 87.1M 3s
    ##  75150K .......... .......... .......... .......... .......... 55% 94.3M 3s
    ##  75200K .......... .......... .......... .......... .......... 55% 91.9M 3s
    ##  75250K .......... .......... .......... .......... .......... 55% 36.6M 3s
    ##  75300K .......... .......... .......... .......... .......... 55% 85.1M 3s
    ##  75350K .......... .......... .......... .......... .......... 55% 39.9M 3s
    ##  75400K .......... .......... .......... .......... .......... 55% 41.1M 3s
    ##  75450K .......... .......... .......... .......... .......... 55% 14.1M 3s
    ##  75500K .......... .......... .......... .......... .......... 55%  110M 3s
    ##  75550K .......... .......... .......... .......... .......... 55%  116M 3s
    ##  75600K .......... .......... .......... .......... .......... 55% 69.7M 3s
    ##  75650K .......... .......... .......... .......... .......... 55%  110M 3s
    ##  75700K .......... .......... .......... .......... .......... 55% 68.5M 3s
    ##  75750K .......... .......... .......... .......... .......... 55% 92.8M 3s
    ##  75800K .......... .......... .......... .......... .......... 55%  105M 3s
    ##  75850K .......... .......... .......... .......... .......... 55%  117M 3s
    ##  75900K .......... .......... .......... .......... .......... 55% 42.1M 3s
    ##  75950K .......... .......... .......... .......... .......... 55%  127M 3s
    ##  76000K .......... .......... .......... .......... .......... 55%  109M 3s
    ##  76050K .......... .......... .......... .......... .......... 55%  125M 3s
    ##  76100K .......... .......... .......... .......... .......... 55%  123M 3s
    ##  76150K .......... .......... .......... .......... .......... 55% 94.8M 3s
    ##  76200K .......... .......... .......... .......... .......... 55%  127M 3s
    ##  76250K .......... .......... .......... .......... .......... 55%  109M 3s
    ##  76300K .......... .......... .......... .......... .......... 55%  116M 3s
    ##  76350K .......... .......... .......... .......... .......... 55%  105M 3s
    ##  76400K .......... .......... .......... .......... .......... 55%  128M 3s
    ##  76450K .......... .......... .......... .......... .......... 55%  120M 3s
    ##  76500K .......... .......... .......... .......... .......... 55% 58.2M 3s
    ##  76550K .......... .......... .......... .......... .......... 56% 33.4M 3s
    ##  76600K .......... .......... .......... .......... .......... 56% 37.8M 3s
    ##  76650K .......... .......... .......... .......... .......... 56% 15.3M 3s
    ##  76700K .......... .......... .......... .......... .......... 56% 68.0M 3s
    ##  76750K .......... .......... .......... .......... .......... 56% 45.9M 3s
    ##  76800K .......... .......... .......... .......... .......... 56% 49.6M 3s
    ##  76850K .......... .......... .......... .......... .......... 56% 83.6M 3s
    ##  76900K .......... .......... .......... .......... .......... 56% 57.3M 3s
    ##  76950K .......... .......... .......... .......... .......... 56% 83.8M 3s
    ##  77000K .......... .......... .......... .......... .......... 56% 82.0M 3s
    ##  77050K .......... .......... .......... .......... .......... 56% 73.5M 3s
    ##  77100K .......... .......... .......... .......... .......... 56%  103M 3s
    ##  77150K .......... .......... .......... .......... .......... 56%  119M 3s
    ##  77200K .......... .......... .......... .......... .......... 56% 92.5M 2s
    ##  77250K .......... .......... .......... .......... .......... 56%  101M 2s
    ##  77300K .......... .......... .......... .......... .......... 56% 93.2M 2s
    ##  77350K .......... .......... .......... .......... .......... 56% 28.3M 2s
    ##  77400K .......... .......... .......... .......... .......... 56% 29.1M 2s
    ##  77450K .......... .......... .......... .......... .......... 56%  114M 2s
    ##  77500K .......... .......... .......... .......... .......... 56% 83.6M 2s
    ##  77550K .......... .......... .......... .......... .......... 56% 19.9M 2s
    ##  77600K .......... .......... .......... .......... .......... 56% 12.6M 2s
    ##  77650K .......... .......... .......... .......... .......... 56%  113M 2s
    ##  77700K .......... .......... .......... .......... .......... 56% 89.1M 2s
    ##  77750K .......... .......... .......... .......... .......... 56%  122M 2s
    ##  77800K .......... .......... .......... .......... .......... 56%  126M 2s
    ##  77850K .......... .......... .......... .......... .......... 56%  121M 2s
    ##  77900K .......... .......... .......... .......... .......... 57%  114M 2s
    ##  77950K .......... .......... .......... .......... .......... 57% 96.5M 2s
    ##  78000K .......... .......... .......... .......... .......... 57%  125M 2s
    ##  78050K .......... .......... .......... .......... .......... 57% 90.5M 2s
    ##  78100K .......... .......... .......... .......... .......... 57% 67.5M 2s
    ##  78150K .......... .......... .......... .......... .......... 57%  115M 2s
    ##  78200K .......... .......... .......... .......... .......... 57%  126M 2s
    ##  78250K .......... .......... .......... .......... .......... 57%  124M 2s
    ##  78300K .......... .......... .......... .......... .......... 57%  108M 2s
    ##  78350K .......... .......... .......... .......... .......... 57% 91.6M 2s
    ##  78400K .......... .......... .......... .......... .......... 57%  124M 2s
    ##  78450K .......... .......... .......... .......... .......... 57% 94.2M 2s
    ##  78500K .......... .......... .......... .......... .......... 57% 78.4M 2s
    ##  78550K .......... .......... .......... .......... .......... 57%  105M 2s
    ##  78600K .......... .......... .......... .......... .......... 57%  111M 2s
    ##  78650K .......... .......... .......... .......... .......... 57%  111M 2s
    ##  78700K .......... .......... .......... .......... .......... 57% 86.7M 2s
    ##  78750K .......... .......... .......... .......... .......... 57%  109M 2s
    ##  78800K .......... .......... .......... .......... .......... 57%  118M 2s
    ##  78850K .......... .......... .......... .......... .......... 57% 96.3M 2s
    ##  78900K .......... .......... .......... .......... .......... 57%  122M 2s
    ##  78950K .......... .......... .......... .......... .......... 57%  110M 2s
    ##  79000K .......... .......... .......... .......... .......... 57%  119M 2s
    ##  79050K .......... .......... .......... .......... .......... 57%  116M 2s
    ##  79100K .......... .......... .......... .......... .......... 57% 84.8M 2s
    ##  79150K .......... .......... .......... .......... .......... 57%  113M 2s
    ##  79200K .......... .......... .......... .......... .......... 57% 54.2M 2s
    ##  79250K .......... .......... .......... .......... .......... 58% 92.1M 2s
    ##  79300K .......... .......... .......... .......... .......... 58% 43.7M 2s
    ##  79350K .......... .......... .......... .......... .......... 58% 91.7M 2s
    ##  79400K .......... .......... .......... .......... .......... 58% 31.5M 2s
    ##  79450K .......... .......... .......... .......... .......... 58%  117M 2s
    ##  79500K .......... .......... .......... .......... .......... 58% 80.5M 2s
    ##  79550K .......... .......... .......... .......... .......... 58% 77.8M 2s
    ##  79600K .......... .......... .......... .......... .......... 58% 61.6M 2s
    ##  79650K .......... .......... .......... .......... .......... 58% 80.8M 2s
    ##  79700K .......... .......... .......... .......... .......... 58% 81.2M 2s
    ##  79750K .......... .......... .......... .......... .......... 58% 90.1M 2s
    ##  79800K .......... .......... .......... .......... .......... 58% 84.1M 2s
    ##  79850K .......... .......... .......... .......... .......... 58% 84.4M 2s
    ##  79900K .......... .......... .......... .......... .......... 58% 94.8M 2s
    ##  79950K .......... .......... .......... .......... .......... 58% 14.8M 2s
    ##  80000K .......... .......... .......... .......... .......... 58% 97.9M 2s
    ##  80050K .......... .......... .......... .......... .......... 58%  103M 2s
    ##  80100K .......... .......... .......... .......... .......... 58% 43.0M 2s
    ##  80150K .......... .......... .......... .......... .......... 58% 78.8M 2s
    ##  80200K .......... .......... .......... .......... .......... 58% 52.1M 2s
    ##  80250K .......... .......... .......... .......... .......... 58% 66.5M 2s
    ##  80300K .......... .......... .......... .......... .......... 58% 90.5M 2s
    ##  80350K .......... .......... .......... .......... .......... 58% 59.7M 2s
    ##  80400K .......... .......... .......... .......... .......... 58% 79.4M 2s
    ##  80450K .......... .......... .......... .......... .......... 58% 60.8M 2s
    ##  80500K .......... .......... .......... .......... .......... 58% 88.1M 2s
    ##  80550K .......... .......... .......... .......... .......... 58% 79.5M 2s
    ##  80600K .......... .......... .......... .......... .......... 58% 83.6M 2s
    ##  80650K .......... .......... .......... .......... .......... 59% 89.2M 2s
    ##  80700K .......... .......... .......... .......... .......... 59% 80.6M 2s
    ##  80750K .......... .......... .......... .......... .......... 59% 75.5M 2s
    ##  80800K .......... .......... .......... .......... .......... 59%  107M 2s
    ##  80850K .......... .......... .......... .......... .......... 59%  693K 2s
    ##  80900K .......... .......... .......... .......... .......... 59% 82.7M 2s
    ##  80950K .......... .......... .......... .......... .......... 59% 20.4M 2s
    ##  81000K .......... .......... .......... .......... .......... 59% 66.6M 2s
    ##  81050K .......... .......... .......... .......... .......... 59% 34.3M 2s
    ##  81100K .......... .......... .......... .......... .......... 59%  112M 2s
    ##  81150K .......... .......... .......... .......... .......... 59% 31.0M 2s
    ##  81200K .......... .......... .......... .......... .......... 59% 82.6M 2s
    ##  81250K .......... .......... .......... .......... .......... 59% 90.8M 2s
    ##  81300K .......... .......... .......... .......... .......... 59% 36.0M 2s
    ##  81350K .......... .......... .......... .......... .......... 59% 54.8M 2s
    ##  81400K .......... .......... .......... .......... .......... 59% 26.1M 2s
    ##  81450K .......... .......... .......... .......... .......... 59% 62.9M 2s
    ##  81500K .......... .......... .......... .......... .......... 59% 86.6M 2s
    ##  81550K .......... .......... .......... .......... .......... 59% 81.8M 2s
    ##  81600K .......... .......... .......... .......... .......... 59% 76.6M 2s
    ##  81650K .......... .......... .......... .......... .......... 59% 91.4M 2s
    ##  81700K .......... .......... .......... .......... .......... 59%  102M 2s
    ##  81750K .......... .......... .......... .......... .......... 59% 77.6M 2s
    ##  81800K .......... .......... .......... .......... .......... 59% 81.5M 2s
    ##  81850K .......... .......... .......... .......... .......... 59% 34.3M 2s
    ##  81900K .......... .......... .......... .......... .......... 59% 83.4M 2s
    ##  81950K .......... .......... .......... .......... .......... 59% 59.6M 2s
    ##  82000K .......... .......... .......... .......... .......... 60% 55.0M 2s
    ##  82050K .......... .......... .......... .......... .......... 60% 58.8M 2s
    ##  82100K .......... .......... .......... .......... .......... 60% 26.6M 2s
    ##  82150K .......... .......... .......... .......... .......... 60% 55.7M 2s
    ##  82200K .......... .......... .......... .......... .......... 60% 69.1M 2s
    ##  82250K .......... .......... .......... .......... .......... 60% 50.3M 2s
    ##  82300K .......... .......... .......... .......... .......... 60% 62.3M 2s
    ##  82350K .......... .......... .......... .......... .......... 60%  107M 2s
    ##  82400K .......... .......... .......... .......... .......... 60% 76.1M 2s
    ##  82450K .......... .......... .......... .......... .......... 60% 89.2M 2s
    ##  82500K .......... .......... .......... .......... .......... 60% 59.6M 2s
    ##  82550K .......... .......... .......... .......... .......... 60% 82.8M 2s
    ##  82600K .......... .......... .......... .......... .......... 60% 76.8M 2s
    ##  82650K .......... .......... .......... .......... .......... 60% 35.9M 2s
    ##  82700K .......... .......... .......... .......... .......... 60%  100M 2s
    ##  82750K .......... .......... .......... .......... .......... 60% 38.0M 2s
    ##  82800K .......... .......... .......... .......... .......... 60% 92.3M 2s
    ##  82850K .......... .......... .......... .......... .......... 60% 37.4M 2s
    ##  82900K .......... .......... .......... .......... .......... 60% 62.2M 2s
    ##  82950K .......... .......... .......... .......... .......... 60% 86.4M 2s
    ##  83000K .......... .......... .......... .......... .......... 60% 40.9M 2s
    ##  83050K .......... .......... .......... .......... .......... 60% 65.8M 2s
    ##  83100K .......... .......... .......... .......... .......... 60% 35.2M 2s
    ##  83150K .......... .......... .......... .......... .......... 60% 73.1M 2s
    ##  83200K .......... .......... .......... .......... .......... 60% 75.7M 2s
    ##  83250K .......... .......... .......... .......... .......... 60% 77.8M 2s
    ##  83300K .......... .......... .......... .......... .......... 60% 51.5M 2s
    ##  83350K .......... .......... .......... .......... .......... 61% 57.2M 2s
    ##  83400K .......... .......... .......... .......... .......... 61% 91.0M 2s
    ##  83450K .......... .......... .......... .......... .......... 61% 49.3M 2s
    ##  83500K .......... .......... .......... .......... .......... 61% 57.9M 2s
    ##  83550K .......... .......... .......... .......... .......... 61% 86.1M 2s
    ##  83600K .......... .......... .......... .......... .......... 61% 68.2M 2s
    ##  83650K .......... .......... .......... .......... .......... 61% 55.8M 2s
    ##  83700K .......... .......... .......... .......... .......... 61% 38.7M 2s
    ##  83750K .......... .......... .......... .......... .......... 61% 61.4M 2s
    ##  83800K .......... .......... .......... .......... .......... 61% 53.8M 2s
    ##  83850K .......... .......... .......... .......... .......... 61% 80.6M 2s
    ##  83900K .......... .......... .......... .......... .......... 61% 58.4M 2s
    ##  83950K .......... .......... .......... .......... .......... 61% 41.6M 2s
    ##  84000K .......... .......... .......... .......... .......... 61% 64.5M 2s
    ##  84050K .......... .......... .......... .......... .......... 61% 47.0M 2s
    ##  84100K .......... .......... .......... .......... .......... 61% 86.0M 2s
    ##  84150K .......... .......... .......... .......... .......... 61% 35.3M 2s
    ##  84200K .......... .......... .......... .......... .......... 61% 94.0M 2s
    ##  84250K .......... .......... .......... .......... .......... 61% 50.9M 2s
    ##  84300K .......... .......... .......... .......... .......... 61% 74.6M 2s
    ##  84350K .......... .......... .......... .......... .......... 61% 93.9M 2s
    ##  84400K .......... .......... .......... .......... .......... 61% 66.9M 2s
    ##  84450K .......... .......... .......... .......... .......... 61% 51.7M 2s
    ##  84500K .......... .......... .......... .......... .......... 61% 88.2M 2s
    ##  84550K .......... .......... .......... .......... .......... 61% 70.5M 2s
    ##  84600K .......... .......... .......... .......... .......... 61% 43.6M 2s
    ##  84650K .......... .......... .......... .......... .......... 61% 68.5M 2s
    ##  84700K .......... .......... .......... .......... .......... 61% 66.4M 2s
    ##  84750K .......... .......... .......... .......... .......... 62% 76.2M 2s
    ##  84800K .......... .......... .......... .......... .......... 62% 60.6M 2s
    ##  84850K .......... .......... .......... .......... .......... 62% 90.5M 2s
    ##  84900K .......... .......... .......... .......... .......... 62% 70.3M 2s
    ##  84950K .......... .......... .......... .......... .......... 62% 72.7M 2s
    ##  85000K .......... .......... .......... .......... .......... 62% 78.5M 2s
    ##  85050K .......... .......... .......... .......... .......... 62% 89.3M 2s
    ##  85100K .......... .......... .......... .......... .......... 62%  107M 2s
    ##  85150K .......... .......... .......... .......... .......... 62% 35.5M 2s
    ##  85200K .......... .......... .......... .......... .......... 62% 65.7M 2s
    ##  85250K .......... .......... .......... .......... .......... 62% 61.8M 2s
    ##  85300K .......... .......... .......... .......... .......... 62% 88.1M 2s
    ##  85350K .......... .......... .......... .......... .......... 62% 75.1M 2s
    ##  85400K .......... .......... .......... .......... .......... 62% 74.2M 2s
    ##  85450K .......... .......... .......... .......... .......... 62% 28.8M 2s
    ##  85500K .......... .......... .......... .......... .......... 62% 77.7M 2s
    ##  85550K .......... .......... .......... .......... .......... 62% 86.0M 2s
    ##  85600K .......... .......... .......... .......... .......... 62% 67.3M 2s
    ##  85650K .......... .......... .......... .......... .......... 62% 25.1M 2s
    ##  85700K .......... .......... .......... .......... .......... 62% 68.8M 2s
    ##  85750K .......... .......... .......... .......... .......... 62% 88.4M 2s
    ##  85800K .......... .......... .......... .......... .......... 62% 93.3M 2s
    ##  85850K .......... .......... .......... .......... .......... 62%  120M 2s
    ##  85900K .......... .......... .......... .......... .......... 62% 23.9M 2s
    ##  85950K .......... .......... .......... .......... .......... 62% 19.9M 2s
    ##  86000K .......... .......... .......... .......... .......... 62%  103M 2s
    ##  86050K .......... .......... .......... .......... .......... 62% 99.9M 2s
    ##  86100K .......... .......... .......... .......... .......... 63% 82.1M 2s
    ##  86150K .......... .......... .......... .......... .......... 63% 15.7M 2s
    ##  86200K .......... .......... .......... .......... .......... 63%  102M 2s
    ##  86250K .......... .......... .......... .......... .......... 63%  113M 2s
    ##  86300K .......... .......... .......... .......... .......... 63%  118M 2s
    ##  86350K .......... .......... .......... .......... .......... 63% 17.5M 2s
    ##  86400K .......... .......... .......... .......... .......... 63%  107M 2s
    ##  86450K .......... .......... .......... .......... .......... 63%  105M 2s
    ##  86500K .......... .......... .......... .......... .......... 63%  112M 2s
    ##  86550K .......... .......... .......... .......... .......... 63% 95.3M 2s
    ##  86600K .......... .......... .......... .......... .......... 63%  116M 2s
    ##  86650K .......... .......... .......... .......... .......... 63%  104M 2s
    ##  86700K .......... .......... .......... .......... .......... 63%  292K 2s
    ##  86750K .......... .......... .......... .......... .......... 63% 17.6M 2s
    ##  86800K .......... .......... .......... .......... .......... 63% 38.5M 2s
    ##  86850K .......... .......... .......... .......... .......... 63% 29.0M 2s
    ##  86900K .......... .......... .......... .......... .......... 63% 16.4M 2s
    ##  86950K .......... .......... .......... .......... .......... 63% 17.1M 2s
    ##  87000K .......... .......... .......... .......... .......... 63% 37.7M 2s
    ##  87050K .......... .......... .......... .......... .......... 63% 28.0M 2s
    ##  87100K .......... .......... .......... .......... .......... 63% 26.3M 2s
    ##  87150K .......... .......... .......... .......... .......... 63% 30.1M 2s
    ##  87200K .......... .......... .......... .......... .......... 63% 37.3M 2s
    ##  87250K .......... .......... .......... .......... .......... 63% 39.1M 2s
    ##  87300K .......... .......... .......... .......... .......... 63% 18.4M 2s
    ##  87350K .......... .......... .......... .......... .......... 63% 38.2M 2s
    ##  87400K .......... .......... .......... .......... .......... 63% 44.8M 2s
    ##  87450K .......... .......... .......... .......... .......... 64% 38.6M 2s
    ##  87500K .......... .......... .......... .......... .......... 64% 25.4M 2s
    ##  87550K .......... .......... .......... .......... .......... 64% 20.1M 2s
    ##  87600K .......... .......... .......... .......... .......... 64% 17.4M 2s
    ##  87650K .......... .......... .......... .......... .......... 64% 77.5M 2s
    ##  87700K .......... .......... .......... .......... .......... 64% 37.7M 2s
    ##  87750K .......... .......... .......... .......... .......... 64% 19.0M 2s
    ##  87800K .......... .......... .......... .......... .......... 64% 26.6M 2s
    ##  87850K .......... .......... .......... .......... .......... 64% 39.7M 2s
    ##  87900K .......... .......... .......... .......... .......... 64% 23.4M 2s
    ##  87950K .......... .......... .......... .......... .......... 64% 11.7M 2s
    ##  88000K .......... .......... .......... .......... .......... 64% 17.8M 2s
    ##  88050K .......... .......... .......... .......... .......... 64% 13.9M 2s
    ##  88100K .......... .......... .......... .......... .......... 64% 19.5M 2s
    ##  88150K .......... .......... .......... .......... .......... 64% 19.0M 2s
    ##  88200K .......... .......... .......... .......... .......... 64% 25.4M 2s
    ##  88250K .......... .......... .......... .......... .......... 64% 22.0M 2s
    ##  88300K .......... .......... .......... .......... .......... 64% 24.8M 2s
    ##  88350K .......... .......... .......... .......... .......... 64% 20.3M 2s
    ##  88400K .......... .......... .......... .......... .......... 64% 21.0M 2s
    ##  88450K .......... .......... .......... .......... .......... 64% 25.2M 2s
    ##  88500K .......... .......... .......... .......... .......... 64% 26.0M 2s
    ##  88550K .......... .......... .......... .......... .......... 64% 25.9M 2s
    ##  88600K .......... .......... .......... .......... .......... 64% 33.5M 2s
    ##  88650K .......... .......... .......... .......... .......... 64% 10.7M 2s
    ##  88700K .......... .......... .......... .......... .......... 64% 11.4M 2s
    ##  88750K .......... .......... .......... .......... .......... 64% 14.8M 2s
    ##  88800K .......... .......... .......... .......... .......... 64% 12.5M 2s
    ##  88850K .......... .......... .......... .......... .......... 65% 15.3M 2s
    ##  88900K .......... .......... .......... .......... .......... 65% 27.1M 2s
    ##  88950K .......... .......... .......... .......... .......... 65% 15.8M 2s
    ##  89000K .......... .......... .......... .......... .......... 65% 27.3M 2s
    ##  89050K .......... .......... .......... .......... .......... 65% 33.2M 2s
    ##  89100K .......... .......... .......... .......... .......... 65% 28.2M 2s
    ##  89150K .......... .......... .......... .......... .......... 65% 24.3M 2s
    ##  89200K .......... .......... .......... .......... .......... 65% 22.5M 2s
    ##  89250K .......... .......... .......... .......... .......... 65% 25.8M 2s
    ##  89300K .......... .......... .......... .......... .......... 65% 41.4M 2s
    ##  89350K .......... .......... .......... .......... .......... 65% 48.4M 2s
    ##  89400K .......... .......... .......... .......... .......... 65% 27.0M 2s
    ##  89450K .......... .......... .......... .......... .......... 65% 34.3M 2s
    ##  89500K .......... .......... .......... .......... .......... 65% 33.3M 2s
    ##  89550K .......... .......... .......... .......... .......... 65% 38.3M 2s
    ##  89600K .......... .......... .......... .......... .......... 65% 25.8M 2s
    ##  89650K .......... .......... .......... .......... .......... 65% 72.2M 2s
    ##  89700K .......... .......... .......... .......... .......... 65% 32.7M 2s
    ##  89750K .......... .......... .......... .......... .......... 65% 33.1M 2s
    ##  89800K .......... .......... .......... .......... .......... 65% 36.7M 2s
    ##  89850K .......... .......... .......... .......... .......... 65% 22.5M 2s
    ##  89900K .......... .......... .......... .......... .......... 65% 26.6M 2s
    ##  89950K .......... .......... .......... .......... .......... 65% 21.6M 2s
    ##  90000K .......... .......... .......... .......... .......... 65% 19.2M 2s
    ##  90050K .......... .......... .......... .......... .......... 65% 15.8M 2s
    ##  90100K .......... .......... .......... .......... .......... 65% 18.6M 2s
    ##  90150K .......... .......... .......... .......... .......... 65% 13.3M 2s
    ##  90200K .......... .......... .......... .......... .......... 66% 18.9M 2s
    ##  90250K .......... .......... .......... .......... .......... 66% 12.5M 2s
    ##  90300K .......... .......... .......... .......... .......... 66% 25.2M 2s
    ##  90350K .......... .......... .......... .......... .......... 66% 21.3M 2s
    ##  90400K .......... .......... .......... .......... .......... 66% 22.5M 2s
    ##  90450K .......... .......... .......... .......... .......... 66% 13.7M 2s
    ##  90500K .......... .......... .......... .......... .......... 66% 14.4M 2s
    ##  90550K .......... .......... .......... .......... .......... 66% 17.4M 2s
    ##  90600K .......... .......... .......... .......... .......... 66% 17.5M 2s
    ##  90650K .......... .......... .......... .......... .......... 66% 26.8M 2s
    ##  90700K .......... .......... .......... .......... .......... 66% 15.6M 2s
    ##  90750K .......... .......... .......... .......... .......... 66% 19.5M 2s
    ##  90800K .......... .......... .......... .......... .......... 66% 21.6M 2s
    ##  90850K .......... .......... .......... .......... .......... 66% 24.7M 2s
    ##  90900K .......... .......... .......... .......... .......... 66% 26.7M 2s
    ##  90950K .......... .......... .......... .......... .......... 66% 36.6M 2s
    ##  91000K .......... .......... .......... .......... .......... 66% 18.3M 2s
    ##  91050K .......... .......... .......... .......... .......... 66% 26.5M 2s
    ##  91100K .......... .......... .......... .......... .......... 66% 25.7M 2s
    ##  91150K .......... .......... .......... .......... .......... 66% 18.0M 2s
    ##  91200K .......... .......... .......... .......... .......... 66% 17.0M 2s
    ##  91250K .......... .......... .......... .......... .......... 66% 19.4M 2s
    ##  91300K .......... .......... .......... .......... .......... 66% 15.8M 2s
    ##  91350K .......... .......... .......... .......... .......... 66% 22.8M 2s
    ##  91400K .......... .......... .......... .......... .......... 66% 44.3M 2s
    ##  91450K .......... .......... .......... .......... .......... 66% 21.5M 2s
    ##  91500K .......... .......... .......... .......... .......... 66% 27.8M 2s
    ##  91550K .......... .......... .......... .......... .......... 67% 16.1M 2s
    ##  91600K .......... .......... .......... .......... .......... 67% 24.0M 2s
    ##  91650K .......... .......... .......... .......... .......... 67% 27.9M 2s
    ##  91700K .......... .......... .......... .......... .......... 67% 14.9M 2s
    ##  91750K .......... .......... .......... .......... .......... 67% 12.9M 2s
    ##  91800K .......... .......... .......... .......... .......... 67% 10.5M 2s
    ##  91850K .......... .......... .......... .......... .......... 67% 33.2M 2s
    ##  91900K .......... .......... .......... .......... .......... 67% 57.7M 2s
    ##  91950K .......... .......... .......... .......... .......... 67% 22.3M 2s
    ##  92000K .......... .......... .......... .......... .......... 67% 25.9M 2s
    ##  92050K .......... .......... .......... .......... .......... 67% 30.5M 2s
    ##  92100K .......... .......... .......... .......... .......... 67% 17.3M 2s
    ##  92150K .......... .......... .......... .......... .......... 67% 15.0M 2s
    ##  92200K .......... .......... .......... .......... .......... 67% 11.4M 2s
    ##  92250K .......... .......... .......... .......... .......... 67% 8.57M 2s
    ##  92300K .......... .......... .......... .......... .......... 67% 9.49M 2s
    ##  92350K .......... .......... .......... .......... .......... 67% 27.0M 2s
    ##  92400K .......... .......... .......... .......... .......... 67% 12.2M 2s
    ##  92450K .......... .......... .......... .......... .......... 67% 17.5M 2s
    ##  92500K .......... .......... .......... .......... .......... 67% 12.9M 2s
    ##  92550K .......... .......... .......... .......... .......... 67% 11.2M 2s
    ##  92600K .......... .......... .......... .......... .......... 67% 21.3M 2s
    ##  92650K .......... .......... .......... .......... .......... 67% 19.4M 2s
    ##  92700K .......... .......... .......... .......... .......... 67% 26.4M 2s
    ##  92750K .......... .......... .......... .......... .......... 67% 11.0M 2s
    ##  92800K .......... .......... .......... .......... .......... 67% 10.4M 2s
    ##  92850K .......... .......... .......... .......... .......... 67% 18.9M 2s
    ##  92900K .......... .......... .......... .......... .......... 67% 30.1M 2s
    ##  92950K .......... .......... .......... .......... .......... 68% 35.6M 2s
    ##  93000K .......... .......... .......... .......... .......... 68% 39.1M 2s
    ##  93050K .......... .......... .......... .......... .......... 68% 12.9M 2s
    ##  93100K .......... .......... .......... .......... .......... 68% 17.3M 2s
    ##  93150K .......... .......... .......... .......... .......... 68% 16.6M 2s
    ##  93200K .......... .......... .......... .......... .......... 68% 12.6M 2s
    ##  93250K .......... .......... .......... .......... .......... 68% 15.1M 2s
    ##  93300K .......... .......... .......... .......... .......... 68% 16.1M 2s
    ##  93350K .......... .......... .......... .......... .......... 68% 18.5M 2s
    ##  93400K .......... .......... .......... .......... .......... 68% 12.0M 2s
    ##  93450K .......... .......... .......... .......... .......... 68% 10.6M 2s
    ##  93500K .......... .......... .......... .......... .......... 68% 13.2M 2s
    ##  93550K .......... .......... .......... .......... .......... 68% 21.0M 2s
    ##  93600K .......... .......... .......... .......... .......... 68% 25.9M 2s
    ##  93650K .......... .......... .......... .......... .......... 68% 34.6M 2s
    ##  93700K .......... .......... .......... .......... .......... 68% 15.9M 2s
    ##  93750K .......... .......... .......... .......... .......... 68% 25.1M 2s
    ##  93800K .......... .......... .......... .......... .......... 68% 22.1M 2s
    ##  93850K .......... .......... .......... .......... .......... 68% 18.3M 2s
    ##  93900K .......... .......... .......... .......... .......... 68% 16.6M 2s
    ##  93950K .......... .......... .......... .......... .......... 68% 30.1M 2s
    ##  94000K .......... .......... .......... .......... .......... 68% 15.8M 2s
    ##  94050K .......... .......... .......... .......... .......... 68% 34.4M 2s
    ##  94100K .......... .......... .......... .......... .......... 68% 21.4M 2s
    ##  94150K .......... .......... .......... .......... .......... 68% 18.3M 2s
    ##  94200K .......... .......... .......... .......... .......... 68% 14.7M 2s
    ##  94250K .......... .......... .......... .......... .......... 68% 43.5M 2s
    ##  94300K .......... .......... .......... .......... .......... 69% 19.0M 2s
    ##  94350K .......... .......... .......... .......... .......... 69% 16.3M 2s
    ##  94400K .......... .......... .......... .......... .......... 69% 29.7M 2s
    ##  94450K .......... .......... .......... .......... .......... 69% 36.7M 2s
    ##  94500K .......... .......... .......... .......... .......... 69% 41.9M 2s
    ##  94550K .......... .......... .......... .......... .......... 69% 68.8M 2s
    ##  94600K .......... .......... .......... .......... .......... 69% 16.9M 2s
    ##  94650K .......... .......... .......... .......... .......... 69% 18.8M 2s
    ##  94700K .......... .......... .......... .......... .......... 69% 17.9M 2s
    ##  94750K .......... .......... .......... .......... .......... 69% 16.9M 2s
    ##  94800K .......... .......... .......... .......... .......... 69% 38.5M 2s
    ##  94850K .......... .......... .......... .......... .......... 69% 16.9M 2s
    ##  94900K .......... .......... .......... .......... .......... 69% 15.2M 2s
    ##  94950K .......... .......... .......... .......... .......... 69% 16.6M 2s
    ##  95000K .......... .......... .......... .......... .......... 69% 20.4M 2s
    ##  95050K .......... .......... .......... .......... .......... 69% 41.1M 2s
    ##  95100K .......... .......... .......... .......... .......... 69% 36.5M 2s
    ##  95150K .......... .......... .......... .......... .......... 69% 41.1M 2s
    ##  95200K .......... .......... .......... .......... .......... 69% 26.3M 2s
    ##  95250K .......... .......... .......... .......... .......... 69% 26.1M 2s
    ##  95300K .......... .......... .......... .......... .......... 69% 13.7M 2s
    ##  95350K .......... .......... .......... .......... .......... 69% 12.9M 2s
    ##  95400K .......... .......... .......... .......... .......... 69% 24.8M 2s
    ##  95450K .......... .......... .......... .......... .......... 69% 20.1M 2s
    ##  95500K .......... .......... .......... .......... .......... 69% 15.2M 2s
    ##  95550K .......... .......... .......... .......... .......... 69% 19.5M 2s
    ##  95600K .......... .......... .......... .......... .......... 69% 21.6M 2s
    ##  95650K .......... .......... .......... .......... .......... 69% 42.5M 2s
    ##  95700K .......... .......... .......... .......... .......... 70% 20.2M 2s
    ##  95750K .......... .......... .......... .......... .......... 70% 40.8M 2s
    ##  95800K .......... .......... .......... .......... .......... 70% 20.6M 2s
    ##  95850K .......... .......... .......... .......... .......... 70% 17.2M 2s
    ##  95900K .......... .......... .......... .......... .......... 70% 23.3M 2s
    ##  95950K .......... .......... .......... .......... .......... 70% 15.3M 2s
    ##  96000K .......... .......... .......... .......... .......... 70% 11.5M 2s
    ##  96050K .......... .......... .......... .......... .......... 70% 12.7M 2s
    ##  96100K .......... .......... .......... .......... .......... 70% 17.4M 2s
    ##  96150K .......... .......... .......... .......... .......... 70% 27.0M 2s
    ##  96200K .......... .......... .......... .......... .......... 70% 26.9M 2s
    ##  96250K .......... .......... .......... .......... .......... 70% 24.0M 2s
    ##  96300K .......... .......... .......... .......... .......... 70% 17.1M 2s
    ##  96350K .......... .......... .......... .......... .......... 70% 22.5M 2s
    ##  96400K .......... .......... .......... .......... .......... 70% 19.1M 2s
    ##  96450K .......... .......... .......... .......... .......... 70% 21.8M 2s
    ##  96500K .......... .......... .......... .......... .......... 70% 49.3M 2s
    ##  96550K .......... .......... .......... .......... .......... 70% 22.5M 2s
    ##  96600K .......... .......... .......... .......... .......... 70% 15.1M 2s
    ##  96650K .......... .......... .......... .......... .......... 70% 17.4M 2s
    ##  96700K .......... .......... .......... .......... .......... 70% 18.8M 2s
    ##  96750K .......... .......... .......... .......... .......... 70% 46.7M 2s
    ##  96800K .......... .......... .......... .......... .......... 70% 19.0M 2s
    ##  96850K .......... .......... .......... .......... .......... 70% 13.0M 2s
    ##  96900K .......... .......... .......... .......... .......... 70% 18.5M 2s
    ##  96950K .......... .......... .......... .......... .......... 70% 22.6M 2s
    ##  97000K .......... .......... .......... .......... .......... 70% 35.7M 2s
    ##  97050K .......... .......... .......... .......... .......... 71% 31.1M 2s
    ##  97100K .......... .......... .......... .......... .......... 71% 33.6M 2s
    ##  97150K .......... .......... .......... .......... .......... 71% 47.1M 2s
    ##  97200K .......... .......... .......... .......... .......... 71% 33.3M 2s
    ##  97250K .......... .......... .......... .......... .......... 71% 17.7M 2s
    ##  97300K .......... .......... .......... .......... .......... 71% 62.8M 2s
    ##  97350K .......... .......... .......... .......... .......... 71% 33.6M 2s
    ##  97400K .......... .......... .......... .......... .......... 71% 33.3M 2s
    ##  97450K .......... .......... .......... .......... .......... 71% 30.2M 2s
    ##  97500K .......... .......... .......... .......... .......... 71% 73.3M 2s
    ##  97550K .......... .......... .......... .......... .......... 71% 49.6M 2s
    ##  97600K .......... .......... .......... .......... .......... 71% 44.7M 2s
    ##  97650K .......... .......... .......... .......... .......... 71% 40.0M 2s
    ##  97700K .......... .......... .......... .......... .......... 71% 34.8M 2s
    ##  97750K .......... .......... .......... .......... .......... 71% 36.4M 2s
    ##  97800K .......... .......... .......... .......... .......... 71% 35.2M 2s
    ##  97850K .......... .......... .......... .......... .......... 71% 61.9M 2s
    ##  97900K .......... .......... .......... .......... .......... 71% 40.5M 2s
    ##  97950K .......... .......... .......... .......... .......... 71% 40.2M 2s
    ##  98000K .......... .......... .......... .......... .......... 71% 32.9M 2s
    ##  98050K .......... .......... .......... .......... .......... 71% 41.7M 2s
    ##  98100K .......... .......... .......... .......... .......... 71% 40.5M 2s
    ##  98150K .......... .......... .......... .......... .......... 71% 42.2M 2s
    ##  98200K .......... .......... .......... .......... .......... 71% 32.0M 2s
    ##  98250K .......... .......... .......... .......... .......... 71% 37.7M 2s
    ##  98300K .......... .......... .......... .......... .......... 71% 54.3M 2s
    ##  98350K .......... .......... .......... .......... .......... 71% 36.4M 2s
    ##  98400K .......... .......... .......... .......... .......... 72% 28.8M 2s
    ##  98450K .......... .......... .......... .......... .......... 72% 31.7M 2s
    ##  98500K .......... .......... .......... .......... .......... 72% 35.6M 2s
    ##  98550K .......... .......... .......... .......... .......... 72% 34.8M 2s
    ##  98600K .......... .......... .......... .......... .......... 72% 49.9M 2s
    ##  98650K .......... .......... .......... .......... .......... 72% 86.4M 2s
    ##  98700K .......... .......... .......... .......... .......... 72% 40.7M 2s
    ##  98750K .......... .......... .......... .......... .......... 72% 33.1M 2s
    ##  98800K .......... .......... .......... .......... .......... 72% 57.5M 2s
    ##  98850K .......... .......... .......... .......... .......... 72% 44.4M 2s
    ##  98900K .......... .......... .......... .......... .......... 72% 43.3M 2s
    ##  98950K .......... .......... .......... .......... .......... 72% 61.6M 2s
    ##  99000K .......... .......... .......... .......... .......... 72% 70.8M 2s
    ##  99050K .......... .......... .......... .......... .......... 72% 61.9M 2s
    ##  99100K .......... .......... .......... .......... .......... 72% 78.6M 2s
    ##  99150K .......... .......... .......... .......... .......... 72%  106M 2s
    ##  99200K .......... .......... .......... .......... .......... 72% 56.5M 2s
    ##  99250K .......... .......... .......... .......... .......... 72% 85.4M 2s
    ##  99300K .......... .......... .......... .......... .......... 72% 75.6M 2s
    ##  99350K .......... .......... .......... .......... .......... 72% 44.9M 2s
    ##  99400K .......... .......... .......... .......... .......... 72% 33.5M 2s
    ##  99450K .......... .......... .......... .......... .......... 72% 33.6M 2s
    ##  99500K .......... .......... .......... .......... .......... 72% 30.6M 2s
    ##  99550K .......... .......... .......... .......... .......... 72% 26.0M 2s
    ##  99600K .......... .......... .......... .......... .......... 72%  113M 2s
    ##  99650K .......... .......... .......... .......... .......... 72% 34.3M 2s
    ##  99700K .......... .......... .......... .......... .......... 72% 39.5M 2s
    ##  99750K .......... .......... .......... .......... .......... 72% 34.5M 2s
    ##  99800K .......... .......... .......... .......... .......... 73% 65.8M 2s
    ##  99850K .......... .......... .......... .......... .......... 73% 28.6M 2s
    ##  99900K .......... .......... .......... .......... .......... 73% 25.7M 2s
    ##  99950K .......... .......... .......... .......... .......... 73% 31.3M 2s
    ## 100000K .......... .......... .......... .......... .......... 73% 21.2M 2s
    ## 100050K .......... .......... .......... .......... .......... 73% 34.8M 2s
    ## 100100K .......... .......... .......... .......... .......... 73% 61.4M 2s
    ## 100150K .......... .......... .......... .......... .......... 73% 69.4M 2s
    ## 100200K .......... .......... .......... .......... .......... 73% 34.1M 2s
    ## 100250K .......... .......... .......... .......... .......... 73% 26.9M 2s
    ## 100300K .......... .......... .......... .......... .......... 73% 66.8M 2s
    ## 100350K .......... .......... .......... .......... .......... 73% 32.8M 2s
    ## 100400K .......... .......... .......... .......... .......... 73% 59.3M 2s
    ## 100450K .......... .......... .......... .......... .......... 73% 33.9M 2s
    ## 100500K .......... .......... .......... .......... .......... 73% 35.7M 2s
    ## 100550K .......... .......... .......... .......... .......... 73% 28.2M 2s
    ## 100600K .......... .......... .......... .......... .......... 73% 33.3M 2s
    ## 100650K .......... .......... .......... .......... .......... 73% 36.9M 2s
    ## 100700K .......... .......... .......... .......... .......... 73% 23.1M 2s
    ## 100750K .......... .......... .......... .......... .......... 73% 66.4M 2s
    ## 100800K .......... .......... .......... .......... .......... 73% 25.5M 2s
    ## 100850K .......... .......... .......... .......... .......... 73% 32.5M 2s
    ## 100900K .......... .......... .......... .......... .......... 73% 30.9M 1s
    ## 100950K .......... .......... .......... .......... .......... 73% 50.2M 1s
    ## 101000K .......... .......... .......... .......... .......... 73% 33.4M 1s
    ## 101050K .......... .......... .......... .......... .......... 73% 44.4M 1s
    ## 101100K .......... .......... .......... .......... .......... 73% 49.3M 1s
    ## 101150K .......... .......... .......... .......... .......... 74% 28.2M 1s
    ## 101200K .......... .......... .......... .......... .......... 74% 24.5M 1s
    ## 101250K .......... .......... .......... .......... .......... 74% 46.2M 1s
    ## 101300K .......... .......... .......... .......... .......... 74% 44.7M 1s
    ## 101350K .......... .......... .......... .......... .......... 74% 34.9M 1s
    ## 101400K .......... .......... .......... .......... .......... 74% 55.3M 1s
    ## 101450K .......... .......... .......... .......... .......... 74% 74.4M 1s
    ## 101500K .......... .......... .......... .......... .......... 74% 44.6M 1s
    ## 101550K .......... .......... .......... .......... .......... 74% 61.4M 1s
    ## 101600K .......... .......... .......... .......... .......... 74% 66.5M 1s
    ## 101650K .......... .......... .......... .......... .......... 74% 79.5M 1s
    ## 101700K .......... .......... .......... .......... .......... 74% 64.1M 1s
    ## 101750K .......... .......... .......... .......... .......... 74% 49.3M 1s
    ## 101800K .......... .......... .......... .......... .......... 74% 36.4M 1s
    ## 101850K .......... .......... .......... .......... .......... 74% 23.5M 1s
    ## 101900K .......... .......... .......... .......... .......... 74% 32.1M 1s
    ## 101950K .......... .......... .......... .......... .......... 74% 63.2M 1s
    ## 102000K .......... .......... .......... .......... .......... 74% 39.6M 1s
    ## 102050K .......... .......... .......... .......... .......... 74% 40.8M 1s
    ## 102100K .......... .......... .......... .......... .......... 74% 40.4M 1s
    ## 102150K .......... .......... .......... .......... .......... 74% 49.3M 1s
    ## 102200K .......... .......... .......... .......... .......... 74% 39.2M 1s
    ## 102250K .......... .......... .......... .......... .......... 74% 30.6M 1s
    ## 102300K .......... .......... .......... .......... .......... 74% 25.0M 1s
    ## 102350K .......... .......... .......... .......... .......... 74% 27.7M 1s
    ## 102400K .......... .......... .......... .......... .......... 74% 46.7M 1s
    ## 102450K .......... .......... .......... .......... .......... 74% 48.5M 1s
    ## 102500K .......... .......... .......... .......... .......... 75% 45.4M 1s
    ## 102550K .......... .......... .......... .......... .......... 75%  103M 1s
    ## 102600K .......... .......... .......... .......... .......... 75% 75.1M 1s
    ## 102650K .......... .......... .......... .......... .......... 75% 42.9M 1s
    ## 102700K .......... .......... .......... .......... .......... 75% 63.9M 1s
    ## 102750K .......... .......... .......... .......... .......... 75% 37.3M 1s
    ## 102800K .......... .......... .......... .......... .......... 75% 37.7M 1s
    ## 102850K .......... .......... .......... .......... .......... 75% 37.6M 1s
    ## 102900K .......... .......... .......... .......... .......... 75% 67.2M 1s
    ## 102950K .......... .......... .......... .......... .......... 75% 51.7M 1s
    ## 103000K .......... .......... .......... .......... .......... 75% 35.0M 1s
    ## 103050K .......... .......... .......... .......... .......... 75% 36.3M 1s
    ## 103100K .......... .......... .......... .......... .......... 75% 57.5M 1s
    ## 103150K .......... .......... .......... .......... .......... 75% 52.0M 1s
    ## 103200K .......... .......... .......... .......... .......... 75% 73.1M 1s
    ## 103250K .......... .......... .......... .......... .......... 75% 39.3M 1s
    ## 103300K .......... .......... .......... .......... .......... 75% 39.1M 1s
    ## 103350K .......... .......... .......... .......... .......... 75% 93.9M 1s
    ## 103400K .......... .......... .......... .......... .......... 75% 65.9M 1s
    ## 103450K .......... .......... .......... .......... .......... 75% 48.7M 1s
    ## 103500K .......... .......... .......... .......... .......... 75% 58.4M 1s
    ## 103550K .......... .......... .......... .......... .......... 75% 83.6M 1s
    ## 103600K .......... .......... .......... .......... .......... 75% 49.3M 1s
    ## 103650K .......... .......... .......... .......... .......... 75% 47.7M 1s
    ## 103700K .......... .......... .......... .......... .......... 75% 29.6M 1s
    ## 103750K .......... .......... .......... .......... .......... 75% 37.5M 1s
    ## 103800K .......... .......... .......... .......... .......... 75% 36.5M 1s
    ## 103850K .......... .......... .......... .......... .......... 75% 21.7M 1s
    ## 103900K .......... .......... .......... .......... .......... 76% 25.7M 1s
    ## 103950K .......... .......... .......... .......... .......... 76% 41.9M 1s
    ## 104000K .......... .......... .......... .......... .......... 76% 39.4M 1s
    ## 104050K .......... .......... .......... .......... .......... 76% 50.7M 1s
    ## 104100K .......... .......... .......... .......... .......... 76% 37.4M 1s
    ## 104150K .......... .......... .......... .......... .......... 76% 18.7M 1s
    ## 104200K .......... .......... .......... .......... .......... 76% 41.4M 1s
    ## 104250K .......... .......... .......... .......... .......... 76% 27.0M 1s
    ## 104300K .......... .......... .......... .......... .......... 76% 38.6M 1s
    ## 104350K .......... .......... .......... .......... .......... 76% 51.3M 1s
    ## 104400K .......... .......... .......... .......... .......... 76% 33.1M 1s
    ## 104450K .......... .......... .......... .......... .......... 76% 44.3M 1s
    ## 104500K .......... .......... .......... .......... .......... 76% 32.8M 1s
    ## 104550K .......... .......... .......... .......... .......... 76% 25.1M 1s
    ## 104600K .......... .......... .......... .......... .......... 76% 24.9M 1s
    ## 104650K .......... .......... .......... .......... .......... 76% 34.9M 1s
    ## 104700K .......... .......... .......... .......... .......... 76% 33.0M 1s
    ## 104750K .......... .......... .......... .......... .......... 76% 26.4M 1s
    ## 104800K .......... .......... .......... .......... .......... 76% 29.6M 1s
    ## 104850K .......... .......... .......... .......... .......... 76% 38.8M 1s
    ## 104900K .......... .......... .......... .......... .......... 76% 53.8M 1s
    ## 104950K .......... .......... .......... .......... .......... 76% 38.8M 1s
    ## 105000K .......... .......... .......... .......... .......... 76% 33.6M 1s
    ## 105050K .......... .......... .......... .......... .......... 76% 32.6M 1s
    ## 105100K .......... .......... .......... .......... .......... 76% 34.7M 1s
    ## 105150K .......... .......... .......... .......... .......... 76% 43.2M 1s
    ## 105200K .......... .......... .......... .......... .......... 76% 28.3M 1s
    ## 105250K .......... .......... .......... .......... .......... 77% 49.1M 1s
    ## 105300K .......... .......... .......... .......... .......... 77% 54.1M 1s
    ## 105350K .......... .......... .......... .......... .......... 77% 33.6M 1s
    ## 105400K .......... .......... .......... .......... .......... 77% 56.1M 1s
    ## 105450K .......... .......... .......... .......... .......... 77% 78.3M 1s
    ## 105500K .......... .......... .......... .......... .......... 77% 78.0M 1s
    ## 105550K .......... .......... .......... .......... .......... 77%  104M 1s
    ## 105600K .......... .......... .......... .......... .......... 77% 30.4M 1s
    ## 105650K .......... .......... .......... .......... .......... 77% 35.4M 1s
    ## 105700K .......... .......... .......... .......... .......... 77% 43.9M 1s
    ## 105750K .......... .......... .......... .......... .......... 77% 41.5M 1s
    ## 105800K .......... .......... .......... .......... .......... 77%  122M 1s
    ## 105850K .......... .......... .......... .......... .......... 77% 33.7M 1s
    ## 105900K .......... .......... .......... .......... .......... 77% 60.3M 1s
    ## 105950K .......... .......... .......... .......... .......... 77% 52.2M 1s
    ## 106000K .......... .......... .......... .......... .......... 77% 31.9M 1s
    ## 106050K .......... .......... .......... .......... .......... 77% 59.3M 1s
    ## 106100K .......... .......... .......... .......... .......... 77% 43.9M 1s
    ## 106150K .......... .......... .......... .......... .......... 77% 35.1M 1s
    ## 106200K .......... .......... .......... .......... .......... 77% 34.6M 1s
    ## 106250K .......... .......... .......... .......... .......... 77% 43.0M 1s
    ## 106300K .......... .......... .......... .......... .......... 77% 39.9M 1s
    ## 106350K .......... .......... .......... .......... .......... 77% 41.3M 1s
    ## 106400K .......... .......... .......... .......... .......... 77% 43.7M 1s
    ## 106450K .......... .......... .......... .......... .......... 77% 50.3M 1s
    ## 106500K .......... .......... .......... .......... .......... 77% 41.2M 1s
    ## 106550K .......... .......... .......... .......... .......... 77% 42.4M 1s
    ## 106600K .......... .......... .......... .......... .......... 78% 41.7M 1s
    ## 106650K .......... .......... .......... .......... .......... 78% 50.7M 1s
    ## 106700K .......... .......... .......... .......... .......... 78% 48.5M 1s
    ## 106750K .......... .......... .......... .......... .......... 78% 35.8M 1s
    ## 106800K .......... .......... .......... .......... .......... 78% 63.4M 1s
    ## 106850K .......... .......... .......... .......... .......... 78%  106M 1s
    ## 106900K .......... .......... .......... .......... .......... 78%  129M 1s
    ## 106950K .......... .......... .......... .......... .......... 78% 31.3M 1s
    ## 107000K .......... .......... .......... .......... .......... 78% 44.0M 1s
    ## 107050K .......... .......... .......... .......... .......... 78% 34.5M 1s
    ## 107100K .......... .......... .......... .......... .......... 78% 84.9M 1s
    ## 107150K .......... .......... .......... .......... .......... 78% 51.5M 1s
    ## 107200K .......... .......... .......... .......... .......... 78% 56.2M 1s
    ## 107250K .......... .......... .......... .......... .......... 78% 62.0M 1s
    ## 107300K .......... .......... .......... .......... .......... 78% 29.2M 1s
    ## 107350K .......... .......... .......... .......... .......... 78% 33.6M 1s
    ## 107400K .......... .......... .......... .......... .......... 78% 33.9M 1s
    ## 107450K .......... .......... .......... .......... .......... 78% 38.6M 1s
    ## 107500K .......... .......... .......... .......... .......... 78%  110M 1s
    ## 107550K .......... .......... .......... .......... .......... 78% 72.1M 1s
    ## 107600K .......... .......... .......... .......... .......... 78% 73.2M 1s
    ## 107650K .......... .......... .......... .......... .......... 78% 49.1M 1s
    ## 107700K .......... .......... .......... .......... .......... 78% 34.0M 1s
    ## 107750K .......... .......... .......... .......... .......... 78% 43.9M 1s
    ## 107800K .......... .......... .......... .......... .......... 78% 45.7M 1s
    ## 107850K .......... .......... .......... .......... .......... 78% 32.0M 1s
    ## 107900K .......... .......... .......... .......... .......... 78% 28.4M 1s
    ## 107950K .......... .......... .......... .......... .......... 78% 30.9M 1s
    ## 108000K .......... .......... .......... .......... .......... 79% 43.3M 1s
    ## 108050K .......... .......... .......... .......... .......... 79% 49.0M 1s
    ## 108100K .......... .......... .......... .......... .......... 79% 33.1M 1s
    ## 108150K .......... .......... .......... .......... .......... 79% 67.2M 1s
    ## 108200K .......... .......... .......... .......... .......... 79% 26.0M 1s
    ## 108250K .......... .......... .......... .......... .......... 79% 37.9M 1s
    ## 108300K .......... .......... .......... .......... .......... 79% 31.5M 1s
    ## 108350K .......... .......... .......... .......... .......... 79% 33.0M 1s
    ## 108400K .......... .......... .......... .......... .......... 79% 46.7M 1s
    ## 108450K .......... .......... .......... .......... .......... 79% 33.3M 1s
    ## 108500K .......... .......... .......... .......... .......... 79% 50.1M 1s
    ## 108550K .......... .......... .......... .......... .......... 79% 61.7M 1s
    ## 108600K .......... .......... .......... .......... .......... 79% 32.1M 1s
    ## 108650K .......... .......... .......... .......... .......... 79% 31.9M 1s
    ## 108700K .......... .......... .......... .......... .......... 79% 61.4M 1s
    ## 108750K .......... .......... .......... .......... .......... 79% 35.8M 1s
    ## 108800K .......... .......... .......... .......... .......... 79% 29.3M 1s
    ## 108850K .......... .......... .......... .......... .......... 79% 24.8M 1s
    ## 108900K .......... .......... .......... .......... .......... 79% 25.4M 1s
    ## 108950K .......... .......... .......... .......... .......... 79% 30.5M 1s
    ## 109000K .......... .......... .......... .......... .......... 79% 63.1M 1s
    ## 109050K .......... .......... .......... .......... .......... 79% 40.4M 1s
    ## 109100K .......... .......... .......... .......... .......... 79% 25.1M 1s
    ## 109150K .......... .......... .......... .......... .......... 79% 64.1M 1s
    ## 109200K .......... .......... .......... .......... .......... 79% 78.2M 1s
    ## 109250K .......... .......... .......... .......... .......... 79% 62.1M 1s
    ## 109300K .......... .......... .......... .......... .......... 79% 48.0M 1s
    ## 109350K .......... .......... .......... .......... .......... 80% 94.2M 1s
    ## 109400K .......... .......... .......... .......... .......... 80% 61.7M 1s
    ## 109450K .......... .......... .......... .......... .......... 80% 49.6M 1s
    ## 109500K .......... .......... .......... .......... .......... 80% 35.0M 1s
    ## 109550K .......... .......... .......... .......... .......... 80% 28.7M 1s
    ## 109600K .......... .......... .......... .......... .......... 80% 38.0M 1s
    ## 109650K .......... .......... .......... .......... .......... 80% 22.7M 1s
    ## 109700K .......... .......... .......... .......... .......... 80% 63.1M 1s
    ## 109750K .......... .......... .......... .......... .......... 80% 30.4M 1s
    ## 109800K .......... .......... .......... .......... .......... 80% 34.0M 1s
    ## 109850K .......... .......... .......... .......... .......... 80% 38.1M 1s
    ## 109900K .......... .......... .......... .......... .......... 80% 43.3M 1s
    ## 109950K .......... .......... .......... .......... .......... 80% 26.5M 1s
    ## 110000K .......... .......... .......... .......... .......... 80% 33.8M 1s
    ## 110050K .......... .......... .......... .......... .......... 80% 41.8M 1s
    ## 110100K .......... .......... .......... .......... .......... 80% 41.6M 1s
    ## 110150K .......... .......... .......... .......... .......... 80% 35.0M 1s
    ## 110200K .......... .......... .......... .......... .......... 80% 33.2M 1s
    ## 110250K .......... .......... .......... .......... .......... 80% 32.2M 1s
    ## 110300K .......... .......... .......... .......... .......... 80% 27.2M 1s
    ## 110350K .......... .......... .......... .......... .......... 80% 38.3M 1s
    ## 110400K .......... .......... .......... .......... .......... 80% 26.7M 1s
    ## 110450K .......... .......... .......... .......... .......... 80% 79.1M 1s
    ## 110500K .......... .......... .......... .......... .......... 80% 36.6M 1s
    ## 110550K .......... .......... .......... .......... .......... 80% 36.6M 1s
    ## 110600K .......... .......... .......... .......... .......... 80% 32.2M 1s
    ## 110650K .......... .......... .......... .......... .......... 80% 28.4M 1s
    ## 110700K .......... .......... .......... .......... .......... 81% 29.3M 1s
    ## 110750K .......... .......... .......... .......... .......... 81% 20.8M 1s
    ## 110800K .......... .......... .......... .......... .......... 81% 25.7M 1s
    ## 110850K .......... .......... .......... .......... .......... 81% 14.5M 1s
    ## 110900K .......... .......... .......... .......... .......... 81% 23.2M 1s
    ## 110950K .......... .......... .......... .......... .......... 81% 16.5M 1s
    ## 111000K .......... .......... .......... .......... .......... 81% 19.1M 1s
    ## 111050K .......... .......... .......... .......... .......... 81% 17.8M 1s
    ## 111100K .......... .......... .......... .......... .......... 81% 17.7M 1s
    ## 111150K .......... .......... .......... .......... .......... 81% 15.8M 1s
    ## 111200K .......... .......... .......... .......... .......... 81% 21.9M 1s
    ## 111250K .......... .......... .......... .......... .......... 81% 21.5M 1s
    ## 111300K .......... .......... .......... .......... .......... 81% 34.0M 1s
    ## 111350K .......... .......... .......... .......... .......... 81% 29.6M 1s
    ## 111400K .......... .......... .......... .......... .......... 81% 36.9M 1s
    ## 111450K .......... .......... .......... .......... .......... 81% 28.0M 1s
    ## 111500K .......... .......... .......... .......... .......... 81% 31.5M 1s
    ## 111550K .......... .......... .......... .......... .......... 81% 29.2M 1s
    ## 111600K .......... .......... .......... .......... .......... 81% 33.0M 1s
    ## 111650K .......... .......... .......... .......... .......... 81% 29.9M 1s
    ## 111700K .......... .......... .......... .......... .......... 81% 30.6M 1s
    ## 111750K .......... .......... .......... .......... .......... 81% 27.1M 1s
    ## 111800K .......... .......... .......... .......... .......... 81% 35.0M 1s
    ## 111850K .......... .......... .......... .......... .......... 81% 29.5M 1s
    ## 111900K .......... .......... .......... .......... .......... 81% 39.9M 1s
    ## 111950K .......... .......... .......... .......... .......... 81% 35.1M 1s
    ## 112000K .......... .......... .......... .......... .......... 81% 36.8M 1s
    ## 112050K .......... .......... .......... .......... .......... 81% 29.1M 1s
    ## 112100K .......... .......... .......... .......... .......... 82% 34.8M 1s
    ## 112150K .......... .......... .......... .......... .......... 82% 29.6M 1s
    ## 112200K .......... .......... .......... .......... .......... 82% 24.3M 1s
    ## 112250K .......... .......... .......... .......... .......... 82% 26.1M 1s
    ## 112300K .......... .......... .......... .......... .......... 82% 25.0M 1s
    ## 112350K .......... .......... .......... .......... .......... 82% 19.8M 1s
    ## 112400K .......... .......... .......... .......... .......... 82% 23.6M 1s
    ## 112450K .......... .......... .......... .......... .......... 82% 11.7M 1s
    ## 112500K .......... .......... .......... .......... .......... 82% 40.9M 1s
    ## 112550K .......... .......... .......... .......... .......... 82% 18.1M 1s
    ## 112600K .......... .......... .......... .......... .......... 82% 22.5M 1s
    ## 112650K .......... .......... .......... .......... .......... 82% 19.9M 1s
    ## 112700K .......... .......... .......... .......... .......... 82% 28.6M 1s
    ## 112750K .......... .......... .......... .......... .......... 82% 25.1M 1s
    ## 112800K .......... .......... .......... .......... .......... 82% 24.6M 1s
    ## 112850K .......... .......... .......... .......... .......... 82% 22.2M 1s
    ## 112900K .......... .......... .......... .......... .......... 82% 22.3M 1s
    ## 112950K .......... .......... .......... .......... .......... 82% 17.4M 1s
    ## 113000K .......... .......... .......... .......... .......... 82% 19.9M 1s
    ## 113050K .......... .......... .......... .......... .......... 82% 20.8M 1s
    ## 113100K .......... .......... .......... .......... .......... 82% 27.7M 1s
    ## 113150K .......... .......... .......... .......... .......... 82% 28.7M 1s
    ## 113200K .......... .......... .......... .......... .......... 82% 27.2M 1s
    ## 113250K .......... .......... .......... .......... .......... 82% 28.2M 1s
    ## 113300K .......... .......... .......... .......... .......... 82% 50.8M 1s
    ## 113350K .......... .......... .......... .......... .......... 82% 39.0M 1s
    ## 113400K .......... .......... .......... .......... .......... 82% 24.0M 1s
    ## 113450K .......... .......... .......... .......... .......... 83% 24.4M 1s
    ## 113500K .......... .......... .......... .......... .......... 83% 23.4M 1s
    ## 113550K .......... .......... .......... .......... .......... 83% 29.2M 1s
    ## 113600K .......... .......... .......... .......... .......... 83% 20.2M 1s
    ## 113650K .......... .......... .......... .......... .......... 83% 46.1M 1s
    ## 113700K .......... .......... .......... .......... .......... 83% 28.0M 1s
    ## 113750K .......... .......... .......... .......... .......... 83% 34.4M 1s
    ## 113800K .......... .......... .......... .......... .......... 83% 20.6M 1s
    ## 113850K .......... .......... .......... .......... .......... 83% 27.4M 1s
    ## 113900K .......... .......... .......... .......... .......... 83% 33.3M 1s
    ## 113950K .......... .......... .......... .......... .......... 83% 45.1M 1s
    ## 114000K .......... .......... .......... .......... .......... 83% 21.7M 1s
    ## 114050K .......... .......... .......... .......... .......... 83% 26.3M 1s
    ## 114100K .......... .......... .......... .......... .......... 83% 19.9M 1s
    ## 114150K .......... .......... .......... .......... .......... 83% 48.0M 1s
    ## 114200K .......... .......... .......... .......... .......... 83% 28.5M 1s
    ## 114250K .......... .......... .......... .......... .......... 83% 18.3M 1s
    ## 114300K .......... .......... .......... .......... .......... 83% 36.2M 1s
    ## 114350K .......... .......... .......... .......... .......... 83% 25.3M 1s
    ## 114400K .......... .......... .......... .......... .......... 83% 26.9M 1s
    ## 114450K .......... .......... .......... .......... .......... 83% 20.9M 1s
    ## 114500K .......... .......... .......... .......... .......... 83% 23.7M 1s
    ## 114550K .......... .......... .......... .......... .......... 83% 21.5M 1s
    ## 114600K .......... .......... .......... .......... .......... 83% 62.4M 1s
    ## 114650K .......... .......... .......... .......... .......... 83% 42.7M 1s
    ## 114700K .......... .......... .......... .......... .......... 83% 29.2M 1s
    ## 114750K .......... .......... .......... .......... .......... 83% 29.9M 1s
    ## 114800K .......... .......... .......... .......... .......... 84% 28.3M 1s
    ## 114850K .......... .......... .......... .......... .......... 84% 18.0M 1s
    ## 114900K .......... .......... .......... .......... .......... 84% 65.3M 1s
    ## 114950K .......... .......... .......... .......... .......... 84% 39.5M 1s
    ## 115000K .......... .......... .......... .......... .......... 84% 44.9M 1s
    ## 115050K .......... .......... .......... .......... .......... 84% 46.8M 1s
    ## 115100K .......... .......... .......... .......... .......... 84% 44.3M 1s
    ## 115150K .......... .......... .......... .......... .......... 84% 80.1M 1s
    ## 115200K .......... .......... .......... .......... .......... 84% 56.1M 1s
    ## 115250K .......... .......... .......... .......... .......... 84% 48.5M 1s
    ## 115300K .......... .......... .......... .......... .......... 84% 68.6M 1s
    ## 115350K .......... .......... .......... .......... .......... 84% 42.5M 1s
    ## 115400K .......... .......... .......... .......... .......... 84% 27.5M 1s
    ## 115450K .......... .......... .......... .......... .......... 84% 25.9M 1s
    ## 115500K .......... .......... .......... .......... .......... 84% 23.6M 1s
    ## 115550K .......... .......... .......... .......... .......... 84% 27.3M 1s
    ## 115600K .......... .......... .......... .......... .......... 84% 15.8M 1s
    ## 115650K .......... .......... .......... .......... .......... 84% 23.1M 1s
    ## 115700K .......... .......... .......... .......... .......... 84% 37.7M 1s
    ## 115750K .......... .......... .......... .......... .......... 84% 26.9M 1s
    ## 115800K .......... .......... .......... .......... .......... 84% 19.7M 1s
    ## 115850K .......... .......... .......... .......... .......... 84% 19.9M 1s
    ## 115900K .......... .......... .......... .......... .......... 84% 31.0M 1s
    ## 115950K .......... .......... .......... .......... .......... 84% 28.0M 1s
    ## 116000K .......... .......... .......... .......... .......... 84% 28.1M 1s
    ## 116050K .......... .......... .......... .......... .......... 84% 22.2M 1s
    ## 116100K .......... .......... .......... .......... .......... 84% 25.2M 1s
    ## 116150K .......... .......... .......... .......... .......... 84% 25.6M 1s
    ## 116200K .......... .......... .......... .......... .......... 85% 29.9M 1s
    ## 116250K .......... .......... .......... .......... .......... 85% 23.0M 1s
    ## 116300K .......... .......... .......... .......... .......... 85% 25.9M 1s
    ## 116350K .......... .......... .......... .......... .......... 85% 20.9M 1s
    ## 116400K .......... .......... .......... .......... .......... 85% 31.8M 1s
    ## 116450K .......... .......... .......... .......... .......... 85% 19.8M 1s
    ## 116500K .......... .......... .......... .......... .......... 85% 24.8M 1s
    ## 116550K .......... .......... .......... .......... .......... 85% 16.5M 1s
    ## 116600K .......... .......... .......... .......... .......... 85% 39.7M 1s
    ## 116650K .......... .......... .......... .......... .......... 85% 35.6M 1s
    ## 116700K .......... .......... .......... .......... .......... 85% 26.9M 1s
    ## 116750K .......... .......... .......... .......... .......... 85% 23.1M 1s
    ## 116800K .......... .......... .......... .......... .......... 85% 29.3M 1s
    ## 116850K .......... .......... .......... .......... .......... 85% 29.5M 1s
    ## 116900K .......... .......... .......... .......... .......... 85% 51.9M 1s
    ## 116950K .......... .......... .......... .......... .......... 85% 39.7M 1s
    ## 117000K .......... .......... .......... .......... .......... 85% 36.9M 1s
    ## 117050K .......... .......... .......... .......... .......... 85% 31.3M 1s
    ## 117100K .......... .......... .......... .......... .......... 85% 32.3M 1s
    ## 117150K .......... .......... .......... .......... .......... 85% 33.5M 1s
    ## 117200K .......... .......... .......... .......... .......... 85% 18.9M 1s
    ## 117250K .......... .......... .......... .......... .......... 85% 62.9M 1s
    ## 117300K .......... .......... .......... .......... .......... 85% 39.7M 1s
    ## 117350K .......... .......... .......... .......... .......... 85% 59.1M 1s
    ## 117400K .......... .......... .......... .......... .......... 85% 38.2M 1s
    ## 117450K .......... .......... .......... .......... .......... 85% 22.8M 1s
    ## 117500K .......... .......... .......... .......... .......... 85% 28.4M 1s
    ## 117550K .......... .......... .......... .......... .......... 86% 43.2M 1s
    ## 117600K .......... .......... .......... .......... .......... 86% 40.3M 1s
    ## 117650K .......... .......... .......... .......... .......... 86% 28.0M 1s
    ## 117700K .......... .......... .......... .......... .......... 86% 28.0M 1s
    ## 117750K .......... .......... .......... .......... .......... 86% 42.3M 1s
    ## 117800K .......... .......... .......... .......... .......... 86% 24.6M 1s
    ## 117850K .......... .......... .......... .......... .......... 86% 24.3M 1s
    ## 117900K .......... .......... .......... .......... .......... 86% 24.7M 1s
    ## 117950K .......... .......... .......... .......... .......... 86% 13.3M 1s
    ## 118000K .......... .......... .......... .......... .......... 86%  121M 1s
    ## 118050K .......... .......... .......... .......... .......... 86% 23.6M 1s
    ## 118100K .......... .......... .......... .......... .......... 86% 26.6M 1s
    ## 118150K .......... .......... .......... .......... .......... 86% 8.77M 1s
    ## 118200K .......... .......... .......... .......... .......... 86% 11.0M 1s
    ## 118250K .......... .......... .......... .......... .......... 86% 21.2M 1s
    ## 118300K .......... .......... .......... .......... .......... 86% 20.7M 1s
    ## 118350K .......... .......... .......... .......... .......... 86% 7.16M 1s
    ## 118400K .......... .......... .......... .......... .......... 86% 8.61M 1s
    ## 118450K .......... .......... .......... .......... .......... 86% 17.7M 1s
    ## 118500K .......... .......... .......... .......... .......... 86% 38.7M 1s
    ## 118550K .......... .......... .......... .......... .......... 86% 58.4M 1s
    ## 118600K .......... .......... .......... .......... .......... 86% 37.5M 1s
    ## 118650K .......... .......... .......... .......... .......... 86% 44.9M 1s
    ## 118700K .......... .......... .......... .......... .......... 86% 30.5M 1s
    ## 118750K .......... .......... .......... .......... .......... 86% 74.8M 1s
    ## 118800K .......... .......... .......... .......... .......... 86% 87.5M 1s
    ## 118850K .......... .......... .......... .......... .......... 86% 26.7M 1s
    ## 118900K .......... .......... .......... .......... .......... 87% 36.6M 1s
    ## 118950K .......... .......... .......... .......... .......... 87% 55.1M 1s
    ## 119000K .......... .......... .......... .......... .......... 87% 33.7M 1s
    ## 119050K .......... .......... .......... .......... .......... 87% 22.3M 1s
    ## 119100K .......... .......... .......... .......... .......... 87% 21.8M 1s
    ## 119150K .......... .......... .......... .......... .......... 87% 29.7M 1s
    ## 119200K .......... .......... .......... .......... .......... 87% 47.5M 1s
    ## 119250K .......... .......... .......... .......... .......... 87%  101M 1s
    ## 119300K .......... .......... .......... .......... .......... 87%  101M 1s
    ## 119350K .......... .......... .......... .......... .......... 87%  151M 1s
    ## 119400K .......... .......... .......... .......... .......... 87%  146M 1s
    ## 119450K .......... .......... .......... .......... .......... 87% 23.3M 1s
    ## 119500K .......... .......... .......... .......... .......... 87% 65.7M 1s
    ## 119550K .......... .......... .......... .......... .......... 87% 54.0M 1s
    ## 119600K .......... .......... .......... .......... .......... 87%  108M 1s
    ## 119650K .......... .......... .......... .......... .......... 87% 88.9M 1s
    ## 119700K .......... .......... .......... .......... .......... 87% 28.1M 1s
    ## 119750K .......... .......... .......... .......... .......... 87%  109M 1s
    ## 119800K .......... .......... .......... .......... .......... 87% 32.5M 1s
    ## 119850K .......... .......... .......... .......... .......... 87% 46.1M 1s
    ## 119900K .......... .......... .......... .......... .......... 87% 33.2M 1s
    ## 119950K .......... .......... .......... .......... .......... 87% 44.7M 1s
    ## 120000K .......... .......... .......... .......... .......... 87% 34.4M 1s
    ## 120050K .......... .......... .......... .......... .......... 87%  107M 1s
    ## 120100K .......... .......... .......... .......... .......... 87% 55.7M 1s
    ## 120150K .......... .......... .......... .......... .......... 87% 54.4M 1s
    ## 120200K .......... .......... .......... .......... .......... 87%  130M 1s
    ## 120250K .......... .......... .......... .......... .......... 87% 21.1M 1s
    ## 120300K .......... .......... .......... .......... .......... 88% 40.4M 1s
    ## 120350K .......... .......... .......... .......... .......... 88% 37.6M 1s
    ## 120400K .......... .......... .......... .......... .......... 88% 30.5M 1s
    ## 120450K .......... .......... .......... .......... .......... 88% 10.6M 1s
    ## 120500K .......... .......... .......... .......... .......... 88% 15.3M 1s
    ## 120550K .......... .......... .......... .......... .......... 88% 17.6M 1s
    ## 120600K .......... .......... .......... .......... .......... 88% 58.9M 1s
    ## 120650K .......... .......... .......... .......... .......... 88% 24.9M 1s
    ## 120700K .......... .......... .......... .......... .......... 88% 40.4M 1s
    ## 120750K .......... .......... .......... .......... .......... 88% 53.5M 1s
    ## 120800K .......... .......... .......... .......... .......... 88% 97.5M 1s
    ## 120850K .......... .......... .......... .......... .......... 88%  104M 1s
    ## 120900K .......... .......... .......... .......... .......... 88%  117M 1s
    ## 120950K .......... .......... .......... .......... .......... 88% 90.5M 1s
    ## 121000K .......... .......... .......... .......... .......... 88% 17.8M 1s
    ## 121050K .......... .......... .......... .......... .......... 88% 41.2M 1s
    ## 121100K .......... .......... .......... .......... .......... 88%  140M 1s
    ## 121150K .......... .......... .......... .......... .......... 88% 32.3M 1s
    ## 121200K .......... .......... .......... .......... .......... 88% 31.9M 1s
    ## 121250K .......... .......... .......... .......... .......... 88% 29.3M 1s
    ## 121300K .......... .......... .......... .......... .......... 88% 31.2M 1s
    ## 121350K .......... .......... .......... .......... .......... 88% 29.7M 1s
    ## 121400K .......... .......... .......... .......... .......... 88% 30.8M 1s
    ## 121450K .......... .......... .......... .......... .......... 88% 22.3M 1s
    ## 121500K .......... .......... .......... .......... .......... 88% 22.6M 1s
    ## 121550K .......... .......... .......... .......... .......... 88% 25.2M 1s
    ## 121600K .......... .......... .......... .......... .......... 88% 68.5M 1s
    ## 121650K .......... .......... .......... .......... .......... 89% 44.6M 1s
    ## 121700K .......... .......... .......... .......... .......... 89% 34.4M 1s
    ## 121750K .......... .......... .......... .......... .......... 89% 66.5M 1s
    ## 121800K .......... .......... .......... .......... .......... 89% 14.9M 1s
    ## 121850K .......... .......... .......... .......... .......... 89% 31.2M 1s
    ## 121900K .......... .......... .......... .......... .......... 89% 26.2M 1s
    ## 121950K .......... .......... .......... .......... .......... 89%  103M 1s
    ## 122000K .......... .......... .......... .......... .......... 89% 75.6M 1s
    ## 122050K .......... .......... .......... .......... .......... 89% 22.7M 1s
    ## 122100K .......... .......... .......... .......... .......... 89% 69.9M 1s
    ## 122150K .......... .......... .......... .......... .......... 89% 33.9M 1s
    ## 122200K .......... .......... .......... .......... .......... 89% 31.6M 1s
    ## 122250K .......... .......... .......... .......... .......... 89% 30.6M 1s
    ## 122300K .......... .......... .......... .......... .......... 89% 24.2M 1s
    ## 122350K .......... .......... .......... .......... .......... 89% 33.9M 1s
    ## 122400K .......... .......... .......... .......... .......... 89% 90.6M 1s
    ## 122450K .......... .......... .......... .......... .......... 89% 22.0M 1s
    ## 122500K .......... .......... .......... .......... .......... 89% 37.4M 1s
    ## 122550K .......... .......... .......... .......... .......... 89% 37.7M 1s
    ## 122600K .......... .......... .......... .......... .......... 89% 24.4M 1s
    ## 122650K .......... .......... .......... .......... .......... 89% 36.5M 1s
    ## 122700K .......... .......... .......... .......... .......... 89% 18.9M 1s
    ## 122750K .......... .......... .......... .......... .......... 89% 11.2M 1s
    ## 122800K .......... .......... .......... .......... .......... 89% 42.6M 1s
    ## 122850K .......... .......... .......... .......... .......... 89% 19.5M 1s
    ## 122900K .......... .......... .......... .......... .......... 89% 14.7M 1s
    ## 122950K .......... .......... .......... .......... .......... 89% 33.6M 1s
    ## 123000K .......... .......... .......... .......... .......... 90% 27.0M 1s
    ## 123050K .......... .......... .......... .......... .......... 90% 23.1M 1s
    ## 123100K .......... .......... .......... .......... .......... 90% 21.6M 1s
    ## 123150K .......... .......... .......... .......... .......... 90% 23.1M 1s
    ## 123200K .......... .......... .......... .......... .......... 90% 36.8M 1s
    ## 123250K .......... .......... .......... .......... .......... 90% 35.7M 1s
    ## 123300K .......... .......... .......... .......... .......... 90% 40.7M 1s
    ## 123350K .......... .......... .......... .......... .......... 90% 45.2M 1s
    ## 123400K .......... .......... .......... .......... .......... 90% 24.0M 1s
    ## 123450K .......... .......... .......... .......... .......... 90% 70.7M 1s
    ## 123500K .......... .......... .......... .......... .......... 90% 26.5M 1s
    ## 123550K .......... .......... .......... .......... .......... 90% 27.9M 1s
    ## 123600K .......... .......... .......... .......... .......... 90% 15.4M 1s
    ## 123650K .......... .......... .......... .......... .......... 90% 19.5M 1s
    ## 123700K .......... .......... .......... .......... .......... 90% 30.1M 1s
    ## 123750K .......... .......... .......... .......... .......... 90% 48.0M 1s
    ## 123800K .......... .......... .......... .......... .......... 90% 34.8M 1s
    ## 123850K .......... .......... .......... .......... .......... 90% 36.5M 1s
    ## 123900K .......... .......... .......... .......... .......... 90% 26.2M 1s
    ## 123950K .......... .......... .......... .......... .......... 90% 29.0M 1s
    ## 124000K .......... .......... .......... .......... .......... 90% 28.1M 1s
    ## 124050K .......... .......... .......... .......... .......... 90% 39.0M 1s
    ## 124100K .......... .......... .......... .......... .......... 90% 34.5M 0s
    ## 124150K .......... .......... .......... .......... .......... 90% 36.2M 0s
    ## 124200K .......... .......... .......... .......... .......... 90% 24.0M 0s
    ## 124250K .......... .......... .......... .......... .......... 90% 32.6M 0s
    ## 124300K .......... .......... .......... .......... .......... 90% 25.7M 0s
    ## 124350K .......... .......... .......... .......... .......... 90% 26.2M 0s
    ## 124400K .......... .......... .......... .......... .......... 91% 26.3M 0s
    ## 124450K .......... .......... .......... .......... .......... 91% 30.7M 0s
    ## 124500K .......... .......... .......... .......... .......... 91% 32.2M 0s
    ## 124550K .......... .......... .......... .......... .......... 91% 21.9M 0s
    ## 124600K .......... .......... .......... .......... .......... 91% 45.8M 0s
    ## 124650K .......... .......... .......... .......... .......... 91% 27.9M 0s
    ## 124700K .......... .......... .......... .......... .......... 91% 30.7M 0s
    ## 124750K .......... .......... .......... .......... .......... 91% 26.2M 0s
    ## 124800K .......... .......... .......... .......... .......... 91% 33.5M 0s
    ## 124850K .......... .......... .......... .......... .......... 91% 21.6M 0s
    ## 124900K .......... .......... .......... .......... .......... 91% 17.0M 0s
    ## 124950K .......... .......... .......... .......... .......... 91% 14.4M 0s
    ## 125000K .......... .......... .......... .......... .......... 91% 44.2M 0s
    ## 125050K .......... .......... .......... .......... .......... 91% 27.8M 0s
    ## 125100K .......... .......... .......... .......... .......... 91% 31.0M 0s
    ## 125150K .......... .......... .......... .......... .......... 91% 21.1M 0s
    ## 125200K .......... .......... .......... .......... .......... 91% 23.6M 0s
    ## 125250K .......... .......... .......... .......... .......... 91% 56.1M 0s
    ## 125300K .......... .......... .......... .......... .......... 91% 36.9M 0s
    ## 125350K .......... .......... .......... .......... .......... 91% 92.2M 0s
    ## 125400K .......... .......... .......... .......... .......... 91% 59.1M 0s
    ## 125450K .......... .......... .......... .......... .......... 91% 19.4M 0s
    ## 125500K .......... .......... .......... .......... .......... 91% 46.5M 0s
    ## 125550K .......... .......... .......... .......... .......... 91% 40.0M 0s
    ## 125600K .......... .......... .......... .......... .......... 91% 56.8M 0s
    ## 125650K .......... .......... .......... .......... .......... 91% 32.8M 0s
    ## 125700K .......... .......... .......... .......... .......... 91% 42.0M 0s
    ## 125750K .......... .......... .......... .......... .......... 92% 73.4M 0s
    ## 125800K .......... .......... .......... .......... .......... 92% 18.6M 0s
    ## 125850K .......... .......... .......... .......... .......... 92%  101M 0s
    ## 125900K .......... .......... .......... .......... .......... 92% 37.9M 0s
    ## 125950K .......... .......... .......... .......... .......... 92% 16.4M 0s
    ## 126000K .......... .......... .......... .......... .......... 92% 48.2M 0s
    ## 126050K .......... .......... .......... .......... .......... 92% 16.5M 0s
    ## 126100K .......... .......... .......... .......... .......... 92% 28.2M 0s
    ## 126150K .......... .......... .......... .......... .......... 92% 21.5M 0s
    ## 126200K .......... .......... .......... .......... .......... 92% 16.1M 0s
    ## 126250K .......... .......... .......... .......... .......... 92% 22.1M 0s
    ## 126300K .......... .......... .......... .......... .......... 92% 44.3M 0s
    ## 126350K .......... .......... .......... .......... .......... 92% 22.2M 0s
    ## 126400K .......... .......... .......... .......... .......... 92% 32.8M 0s
    ## 126450K .......... .......... .......... .......... .......... 92% 24.6M 0s
    ## 126500K .......... .......... .......... .......... .......... 92% 38.9M 0s
    ## 126550K .......... .......... .......... .......... .......... 92% 56.0M 0s
    ## 126600K .......... .......... .......... .......... .......... 92% 40.1M 0s
    ## 126650K .......... .......... .......... .......... .......... 92% 22.5M 0s
    ## 126700K .......... .......... .......... .......... .......... 92% 30.4M 0s
    ## 126750K .......... .......... .......... .......... .......... 92% 30.3M 0s
    ## 126800K .......... .......... .......... .......... .......... 92%  126M 0s
    ## 126850K .......... .......... .......... .......... .......... 92%  127M 0s
    ## 126900K .......... .......... .......... .......... .......... 92%  104M 0s
    ## 126950K .......... .......... .......... .......... .......... 92% 41.6M 0s
    ## 127000K .......... .......... .......... .......... .......... 92% 21.7M 0s
    ## 127050K .......... .......... .......... .......... .......... 92% 47.4M 0s
    ## 127100K .......... .......... .......... .......... .......... 93%  187M 0s
    ## 127150K .......... .......... .......... .......... .......... 93% 94.2M 0s
    ## 127200K .......... .......... .......... .......... .......... 93% 19.8M 0s
    ## 127250K .......... .......... .......... .......... .......... 93% 25.4M 0s
    ## 127300K .......... .......... .......... .......... .......... 93% 54.2M 0s
    ## 127350K .......... .......... .......... .......... .......... 93% 30.3M 0s
    ## 127400K .......... .......... .......... .......... .......... 93% 19.3M 0s
    ## 127450K .......... .......... .......... .......... .......... 93% 31.9M 0s
    ## 127500K .......... .......... .......... .......... .......... 93% 40.7M 0s
    ## 127550K .......... .......... .......... .......... .......... 93% 19.0M 0s
    ## 127600K .......... .......... .......... .......... .......... 93% 26.1M 0s
    ## 127650K .......... .......... .......... .......... .......... 93% 18.8M 0s
    ## 127700K .......... .......... .......... .......... .......... 93% 35.6M 0s
    ## 127750K .......... .......... .......... .......... .......... 93% 27.3M 0s
    ## 127800K .......... .......... .......... .......... .......... 93% 43.6M 0s
    ## 127850K .......... .......... .......... .......... .......... 93% 70.1M 0s
    ## 127900K .......... .......... .......... .......... .......... 93% 69.5M 0s
    ## 127950K .......... .......... .......... .......... .......... 93% 40.7M 0s
    ## 128000K .......... .......... .......... .......... .......... 93% 86.5M 0s
    ## 128050K .......... .......... .......... .......... .......... 93% 61.1M 0s
    ## 128100K .......... .......... .......... .......... .......... 93% 19.2M 0s
    ## 128150K .......... .......... .......... .......... .......... 93% 4.45M 0s
    ## 128200K .......... .......... .......... .......... .......... 93% 51.3M 0s
    ## 128250K .......... .......... .......... .......... .......... 93% 49.8M 0s
    ## 128300K .......... .......... .......... .......... .......... 93% 42.6M 0s
    ## 128350K .......... .......... .......... .......... .......... 93% 7.16M 0s
    ## 128400K .......... .......... .......... .......... .......... 93% 12.8M 0s
    ## 128450K .......... .......... .......... .......... .......... 93% 80.8M 0s
    ## 128500K .......... .......... .......... .......... .......... 94% 26.4M 0s
    ## 128550K .......... .......... .......... .......... .......... 94%  178M 0s
    ## 128600K .......... .......... .......... .......... .......... 94%  182M 0s
    ## 128650K .......... .......... .......... .......... .......... 94%  182M 0s
    ## 128700K .......... .......... .......... .......... .......... 94%  169M 0s
    ## 128750K .......... .......... .......... .......... .......... 94%  173M 0s
    ## 128800K .......... .......... .......... .......... .......... 94% 57.8M 0s
    ## 128850K .......... .......... .......... .......... .......... 94% 97.9M 0s
    ## 128900K .......... .......... .......... .......... .......... 94%  189M 0s
    ## 128950K .......... .......... .......... .......... .......... 94%  175M 0s
    ## 129000K .......... .......... .......... .......... .......... 94%  191M 0s
    ## 129050K .......... .......... .......... .......... .......... 94% 35.8M 0s
    ## 129100K .......... .......... .......... .......... .......... 94% 45.5M 0s
    ## 129150K .......... .......... .......... .......... .......... 94% 50.9M 0s
    ## 129200K .......... .......... .......... .......... .......... 94% 66.4M 0s
    ## 129250K .......... .......... .......... .......... .......... 94% 36.6M 0s
    ## 129300K .......... .......... .......... .......... .......... 94% 46.9M 0s
    ## 129350K .......... .......... .......... .......... .......... 94% 42.9M 0s
    ## 129400K .......... .......... .......... .......... .......... 94% 44.3M 0s
    ## 129450K .......... .......... .......... .......... .......... 94% 43.4M 0s
    ## 129500K .......... .......... .......... .......... .......... 94% 33.0M 0s
    ## 129550K .......... .......... .......... .......... .......... 94% 47.4M 0s
    ## 129600K .......... .......... .......... .......... .......... 94% 50.6M 0s
    ## 129650K .......... .......... .......... .......... .......... 94% 31.3M 0s
    ## 129700K .......... .......... .......... .......... .......... 94% 42.4M 0s
    ## 129750K .......... .......... .......... .......... .......... 94% 39.1M 0s
    ## 129800K .......... .......... .......... .......... .......... 94% 74.6M 0s
    ## 129850K .......... .......... .......... .......... .......... 95% 86.4M 0s
    ## 129900K .......... .......... .......... .......... .......... 95% 48.7M 0s
    ## 129950K .......... .......... .......... .......... .......... 95% 71.6M 0s
    ## 130000K .......... .......... .......... .......... .......... 95% 82.6M 0s
    ## 130050K .......... .......... .......... .......... .......... 95% 74.5M 0s
    ## 130100K .......... .......... .......... .......... .......... 95% 33.7M 0s
    ## 130150K .......... .......... .......... .......... .......... 95% 35.0M 0s
    ## 130200K .......... .......... .......... .......... .......... 95% 30.5M 0s
    ## 130250K .......... .......... .......... .......... .......... 95% 37.8M 0s
    ## 130300K .......... .......... .......... .......... .......... 95% 29.3M 0s
    ## 130350K .......... .......... .......... .......... .......... 95% 38.4M 0s
    ## 130400K .......... .......... .......... .......... .......... 95% 33.1M 0s
    ## 130450K .......... .......... .......... .......... .......... 95% 32.2M 0s
    ## 130500K .......... .......... .......... .......... .......... 95% 30.4M 0s
    ## 130550K .......... .......... .......... .......... .......... 95% 31.8M 0s
    ## 130600K .......... .......... .......... .......... .......... 95% 16.9M 0s
    ## 130650K .......... .......... .......... .......... .......... 95% 40.6M 0s
    ## 130700K .......... .......... .......... .......... .......... 95% 29.4M 0s
    ## 130750K .......... .......... .......... .......... .......... 95% 26.1M 0s
    ## 130800K .......... .......... .......... .......... .......... 95% 35.9M 0s
    ## 130850K .......... .......... .......... .......... .......... 95% 37.1M 0s
    ## 130900K .......... .......... .......... .......... .......... 95% 18.9M 0s
    ## 130950K .......... .......... .......... .......... .......... 95% 56.2M 0s
    ## 131000K .......... .......... .......... .......... .......... 95% 49.9M 0s
    ## 131050K .......... .......... .......... .......... .......... 95% 16.2M 0s
    ## 131100K .......... .......... .......... .......... .......... 95% 51.2M 0s
    ## 131150K .......... .......... .......... .......... .......... 95% 32.6M 0s
    ## 131200K .......... .......... .......... .......... .......... 96% 27.7M 0s
    ## 131250K .......... .......... .......... .......... .......... 96% 41.1M 0s
    ## 131300K .......... .......... .......... .......... .......... 96% 34.7M 0s
    ## 131350K .......... .......... .......... .......... .......... 96% 14.0M 0s
    ## 131400K .......... .......... .......... .......... .......... 96% 52.7M 0s
    ## 131450K .......... .......... .......... .......... .......... 96% 44.1M 0s
    ## 131500K .......... .......... .......... .......... .......... 96% 39.4M 0s
    ## 131550K .......... .......... .......... .......... .......... 96% 30.8M 0s
    ## 131600K .......... .......... .......... .......... .......... 96% 28.6M 0s
    ## 131650K .......... .......... .......... .......... .......... 96% 32.2M 0s
    ## 131700K .......... .......... .......... .......... .......... 96% 35.7M 0s
    ## 131750K .......... .......... .......... .......... .......... 96% 70.6M 0s
    ## 131800K .......... .......... .......... .......... .......... 96% 53.1M 0s
    ## 131850K .......... .......... .......... .......... .......... 96% 37.8M 0s
    ## 131900K .......... .......... .......... .......... .......... 96% 35.8M 0s
    ## 131950K .......... .......... .......... .......... .......... 96% 31.6M 0s
    ## 132000K .......... .......... .......... .......... .......... 96% 39.0M 0s
    ## 132050K .......... .......... .......... .......... .......... 96% 23.4M 0s
    ## 132100K .......... .......... .......... .......... .......... 96% 17.5M 0s
    ## 132150K .......... .......... .......... .......... .......... 96% 26.6M 0s
    ## 132200K .......... .......... .......... .......... .......... 96% 24.5M 0s
    ## 132250K .......... .......... .......... .......... .......... 96% 41.3M 0s
    ## 132300K .......... .......... .......... .......... .......... 96% 32.9M 0s
    ## 132350K .......... .......... .......... .......... .......... 96% 48.2M 0s
    ## 132400K .......... .......... .......... .......... .......... 96% 22.1M 0s
    ## 132450K .......... .......... .......... .......... .......... 96% 37.0M 0s
    ## 132500K .......... .......... .......... .......... .......... 96% 23.1M 0s
    ## 132550K .......... .......... .......... .......... .......... 96% 21.6M 0s
    ## 132600K .......... .......... .......... .......... .......... 97% 26.5M 0s
    ## 132650K .......... .......... .......... .......... .......... 97% 29.9M 0s
    ## 132700K .......... .......... .......... .......... .......... 97% 32.9M 0s
    ## 132750K .......... .......... .......... .......... .......... 97% 28.3M 0s
    ## 132800K .......... .......... .......... .......... .......... 97% 39.5M 0s
    ## 132850K .......... .......... .......... .......... .......... 97% 25.6M 0s
    ## 132900K .......... .......... .......... .......... .......... 97% 44.4M 0s
    ## 132950K .......... .......... .......... .......... .......... 97% 35.2M 0s
    ## 133000K .......... .......... .......... .......... .......... 97% 31.2M 0s
    ## 133050K .......... .......... .......... .......... .......... 97% 26.4M 0s
    ## 133100K .......... .......... .......... .......... .......... 97% 32.1M 0s
    ## 133150K .......... .......... .......... .......... .......... 97% 34.9M 0s
    ## 133200K .......... .......... .......... .......... .......... 97% 28.2M 0s
    ## 133250K .......... .......... .......... .......... .......... 97% 27.3M 0s
    ## 133300K .......... .......... .......... .......... .......... 97% 35.9M 0s
    ## 133350K .......... .......... .......... .......... .......... 97% 21.0M 0s
    ## 133400K .......... .......... .......... .......... .......... 97% 40.7M 0s
    ## 133450K .......... .......... .......... .......... .......... 97% 36.4M 0s
    ## 133500K .......... .......... .......... .......... .......... 97% 26.8M 0s
    ## 133550K .......... .......... .......... .......... .......... 97% 26.1M 0s
    ## 133600K .......... .......... .......... .......... .......... 97% 35.9M 0s
    ## 133650K .......... .......... .......... .......... .......... 97% 27.9M 0s
    ## 133700K .......... .......... .......... .......... .......... 97% 34.1M 0s
    ## 133750K .......... .......... .......... .......... .......... 97% 50.8M 0s
    ## 133800K .......... .......... .......... .......... .......... 97% 26.8M 0s
    ## 133850K .......... .......... .......... .......... .......... 97% 33.8M 0s
    ## 133900K .......... .......... .......... .......... .......... 97% 21.6M 0s
    ## 133950K .......... .......... .......... .......... .......... 98% 21.5M 0s
    ## 134000K .......... .......... .......... .......... .......... 98% 22.6M 0s
    ## 134050K .......... .......... .......... .......... .......... 98% 24.8M 0s
    ## 134100K .......... .......... .......... .......... .......... 98% 27.4M 0s
    ## 134150K .......... .......... .......... .......... .......... 98% 27.6M 0s
    ## 134200K .......... .......... .......... .......... .......... 98% 41.3M 0s
    ## 134250K .......... .......... .......... .......... .......... 98% 23.2M 0s
    ## 134300K .......... .......... .......... .......... .......... 98% 39.9M 0s
    ## 134350K .......... .......... .......... .......... .......... 98% 30.7M 0s
    ## 134400K .......... .......... .......... .......... .......... 98% 33.8M 0s
    ## 134450K .......... .......... .......... .......... .......... 98% 37.3M 0s
    ## 134500K .......... .......... .......... .......... .......... 98% 35.0M 0s
    ## 134550K .......... .......... .......... .......... .......... 98% 34.8M 0s
    ## 134600K .......... .......... .......... .......... .......... 98% 29.6M 0s
    ## 134650K .......... .......... .......... .......... .......... 98% 33.2M 0s
    ## 134700K .......... .......... .......... .......... .......... 98% 22.1M 0s
    ## 134750K .......... .......... .......... .......... .......... 98% 21.6M 0s
    ## 134800K .......... .......... .......... .......... .......... 98% 29.6M 0s
    ## 134850K .......... .......... .......... .......... .......... 98% 20.9M 0s
    ## 134900K .......... .......... .......... .......... .......... 98% 40.9M 0s
    ## 134950K .......... .......... .......... .......... .......... 98% 25.3M 0s
    ## 135000K .......... .......... .......... .......... .......... 98% 23.4M 0s
    ## 135050K .......... .......... .......... .......... .......... 98% 21.1M 0s
    ## 135100K .......... .......... .......... .......... .......... 98% 18.9M 0s
    ## 135150K .......... .......... .......... .......... .......... 98% 15.3M 0s
    ## 135200K .......... .......... .......... .......... .......... 98% 21.5M 0s
    ## 135250K .......... .......... .......... .......... .......... 98% 19.3M 0s
    ## 135300K .......... .......... .......... .......... .......... 99% 18.4M 0s
    ## 135350K .......... .......... .......... .......... .......... 99% 17.6M 0s
    ## 135400K .......... .......... .......... .......... .......... 99% 17.3M 0s
    ## 135450K .......... .......... .......... .......... .......... 99% 18.0M 0s
    ## 135500K .......... .......... .......... .......... .......... 99% 25.6M 0s
    ## 135550K .......... .......... .......... .......... .......... 99% 34.0M 0s
    ## 135600K .......... .......... .......... .......... .......... 99% 15.7M 0s
    ## 135650K .......... .......... .......... .......... .......... 99% 61.6M 0s
    ## 135700K .......... .......... .......... .......... .......... 99% 19.2M 0s
    ## 135750K .......... .......... .......... .......... .......... 99% 27.4M 0s
    ## 135800K .......... .......... .......... .......... .......... 99% 19.3M 0s
    ## 135850K .......... .......... .......... .......... .......... 99% 33.3M 0s
    ## 135900K .......... .......... .......... .......... .......... 99% 38.1M 0s
    ## 135950K .......... .......... .......... .......... .......... 99% 24.2M 0s
    ## 136000K .......... .......... .......... .......... .......... 99% 33.0M 0s
    ## 136050K .......... .......... .......... .......... .......... 99% 36.1M 0s
    ## 136100K .......... .......... .......... .......... .......... 99% 22.9M 0s
    ## 136150K .......... .......... .......... .......... .......... 99% 25.9M 0s
    ## 136200K .......... .......... .......... .......... .......... 99% 20.3M 0s
    ## 136250K .......... .......... .......... .......... .......... 99% 45.2M 0s
    ## 136300K .......... .......... .......... .......... .......... 99% 28.2M 0s
    ## 136350K .......... .......... .......... .......... .......... 99% 31.5M 0s
    ## 136400K .......... .......... .......... .......... .......... 99% 28.2M 0s
    ## 136450K .......... .......... .......... .......... .......... 99% 17.7M 0s
    ## 136500K .......... .......... .......... .......... .......... 99% 33.0M 0s
    ## 136550K .......... .......... .......... .......... .......... 99% 25.0M 0s
    ## 136600K .......... .......... .......... .......... .......... 99% 14.7M 0s
    ## 136650K .......... .......... .......... .......... .......... 99% 27.1M 0s
    ## 136700K .......... .....                                      100% 22.0M=5.3s
    ## 
    ## 2026-11-03 07:37:19 (25.0 MB/s) - ‘silva_nr99_v138.2_toGenus_trainset.fa.gz.13’ saved [139996892/139996892]

Puis on télécharge la base pour attribuer les espèces.

``` bash
wget https://zenodo.org/records/14169026/files/silva_v138.2_assignSpecies.fa.gz
```

    ## --2026-11-03 07:37:20--  https://zenodo.org/records/14169026/files/silva_v138.2_assignSpecies.fa.gz
    ## Resolving zenodo.org (zenodo.org)... 188.185.42.113, 137.138.121.78, 188.185.47.192, ...
    ## Connecting to zenodo.org (zenodo.org)|188.185.42.113|:443... connected.
    ## HTTP request sent, awaiting response... 200 OK
    ## Length: 69899323 (67M) [application/octet-stream]
    ## Saving to: ‘silva_v138.2_assignSpecies.fa.gz.13’
    ## 
    ##      0K .......... .......... .......... .......... ..........  0% 1.21M 55s
    ##     50K .......... .......... .......... .......... ..........  0% 18.9M 29s
    ##    100K .......... .......... .......... .......... ..........  0% 28.3M 20s
    ##    150K .......... .......... .......... .......... ..........  0% 16.7M 16s
    ##    200K .......... .......... .......... .......... ..........  0% 14.1M 14s
    ##    250K .......... .......... .......... .......... ..........  0% 16.7M 12s
    ##    300K .......... .......... .......... .......... ..........  0% 60.4M 11s
    ##    350K .......... .......... .......... .......... ..........  0% 14.8M 10s
    ##    400K .......... .......... .......... .......... ..........  0% 15.5M 9s
    ##    450K .......... .......... .......... .......... ..........  0% 15.7M 9s
    ##    500K .......... .......... .......... .......... ..........  0% 17.7M 8s
    ##    550K .......... .......... .......... .......... ..........  0% 15.9M 8s
    ##    600K .......... .......... .......... .......... ..........  0% 39.1M 7s
    ##    650K .......... .......... .......... .......... ..........  1% 58.6M 7s
    ##    700K .......... .......... .......... .......... ..........  1% 13.4M 7s
    ##    750K .......... .......... .......... .......... ..........  1% 91.1M 6s
    ##    800K .......... .......... .......... .......... ..........  1% 98.7M 6s
    ##    850K .......... .......... .......... .......... ..........  1% 17.4M 6s
    ##    900K .......... .......... .......... .......... ..........  1% 15.1M 6s
    ##    950K .......... .......... .......... .......... ..........  1% 12.6M 6s
    ##   1000K .......... .......... .......... .......... ..........  1% 88.5M 6s
    ##   1050K .......... .......... .......... .......... ..........  1% 12.4M 6s
    ##   1100K .......... .......... .......... .......... ..........  1% 53.7M 5s
    ##   1150K .......... .......... .......... .......... ..........  1% 14.7M 5s
    ##   1200K .......... .......... .......... .......... ..........  1% 63.4M 5s
    ##   1250K .......... .......... .......... .......... ..........  1% 11.0M 5s
    ##   1300K .......... .......... .......... .......... ..........  1%  106M 5s
    ##   1350K .......... .......... .......... .......... ..........  2% 11.9M 5s
    ##   1400K .......... .......... .......... .......... ..........  2% 87.0M 5s
    ##   1450K .......... .......... .......... .......... ..........  2% 14.1M 5s
    ##   1500K .......... .......... .......... .......... ..........  2% 87.1M 5s
    ##   1550K .......... .......... .......... .......... ..........  2% 14.2M 5s
    ##   1600K .......... .......... .......... .......... ..........  2% 94.6M 5s
    ##   1650K .......... .......... .......... .......... ..........  2% 15.3M 5s
    ##   1700K .......... .......... .......... .......... ..........  2% 14.9M 5s
    ##   1750K .......... .......... .......... .......... ..........  2% 15.1M 5s
    ##   1800K .......... .......... .......... .......... ..........  2% 83.2M 4s
    ##   1850K .......... .......... .......... .......... ..........  2% 15.0M 4s
    ##   1900K .......... .......... .......... .......... ..........  2% 14.6M 4s
    ##   1950K .......... .......... .......... .......... ..........  2% 14.2M 4s
    ##   2000K .......... .......... .......... .......... ..........  3% 77.2M 4s
    ##   2050K .......... .......... .......... .......... ..........  3% 15.9M 4s
    ##   2100K .......... .......... .......... .......... ..........  3% 14.1M 4s
    ##   2150K .......... .......... .......... .......... ..........  3% 43.4M 4s
    ##   2200K .......... .......... .......... .......... ..........  3% 15.8M 4s
    ##   2250K .......... .......... .......... .......... ..........  3% 56.9M 4s
    ##   2300K .......... .......... .......... .......... ..........  3% 14.9M 4s
    ##   2350K .......... .......... .......... .......... ..........  3% 15.0M 4s
    ##   2400K .......... .......... .......... .......... ..........  3% 72.8M 4s
    ##   2450K .......... .......... .......... .......... ..........  3% 18.8M 4s
    ##   2500K .......... .......... .......... .......... ..........  3% 46.9M 4s
    ##   2550K .......... .......... .......... .......... ..........  3% 16.2M 4s
    ##   2600K .......... .......... .......... .......... ..........  3% 80.0M 4s
    ##   2650K .......... .......... .......... .......... ..........  3% 15.7M 4s
    ##   2700K .......... .......... .......... .......... ..........  4% 15.7M 4s
    ##   2750K .......... .......... .......... .......... ..........  4% 58.5M 4s
    ##   2800K .......... .......... .......... .......... ..........  4% 15.1M 4s
    ##   2850K .......... .......... .......... .......... ..........  4% 73.0M 4s
    ##   2900K .......... .......... .......... .......... ..........  4% 14.4M 4s
    ##   2950K .......... .......... .......... .......... ..........  4% 15.4M 4s
    ##   3000K .......... .......... .......... .......... ..........  4% 15.4M 4s
    ##   3050K .......... .......... .......... .......... ..........  4% 55.9M 4s
    ##   3100K .......... .......... .......... .......... ..........  4% 16.1M 4s
    ##   3150K .......... .......... .......... .......... ..........  4% 56.6M 4s
    ##   3200K .......... .......... .......... .......... ..........  4% 16.4M 4s
    ##   3250K .......... .......... .......... .......... ..........  4% 48.7M 4s
    ##   3300K .......... .......... .......... .......... ..........  4% 14.6M 4s
    ##   3350K .......... .......... .......... .......... ..........  4% 66.2M 4s
    ##   3400K .......... .......... .......... .......... ..........  5% 13.9M 4s
    ##   3450K .......... .......... .......... .......... ..........  5% 70.1M 4s
    ##   3500K .......... .......... .......... .......... ..........  5% 13.5M 4s
    ##   3550K .......... .......... .......... .......... ..........  5% 67.6M 4s
    ##   3600K .......... .......... .......... .......... ..........  5% 15.2M 4s
    ##   3650K .......... .......... .......... .......... ..........  5% 58.1M 4s
    ##   3700K .......... .......... .......... .......... ..........  5% 14.7M 4s
    ##   3750K .......... .......... .......... .......... ..........  5% 77.7M 4s
    ##   3800K .......... .......... .......... .......... ..........  5% 16.1M 4s
    ##   3850K .......... .......... .......... .......... ..........  5% 11.7M 4s
    ##   3900K .......... .......... .......... .......... ..........  5% 89.8M 4s
    ##   3950K .......... .......... .......... .......... ..........  5% 17.5M 4s
    ##   4000K .......... .......... .......... .......... ..........  5% 45.4M 4s
    ##   4050K .......... .......... .......... .......... ..........  6% 16.1M 4s
    ##   4100K .......... .......... .......... .......... ..........  6% 54.7M 3s
    ##   4150K .......... .......... .......... .......... ..........  6% 16.7M 3s
    ##   4200K .......... .......... .......... .......... ..........  6% 35.5M 3s
    ##   4250K .......... .......... .......... .......... ..........  6% 13.6M 3s
    ##   4300K .......... .......... .......... .......... ..........  6% 38.4M 3s
    ##   4350K .......... .......... .......... .......... ..........  6% 15.7M 3s
    ##   4400K .......... .......... .......... .......... ..........  6% 13.7M 3s
    ##   4450K .......... .......... .......... .......... ..........  6% 16.8M 3s
    ##   4500K .......... .......... .......... .......... ..........  6% 53.4M 3s
    ##   4550K .......... .......... .......... .......... ..........  6% 16.5M 3s
    ##   4600K .......... .......... .......... .......... ..........  6% 16.4M 3s
    ##   4650K .......... .......... .......... .......... ..........  6% 49.0M 3s
    ##   4700K .......... .......... .......... .......... ..........  6% 16.2M 3s
    ##   4750K .......... .......... .......... .......... ..........  7% 15.6M 3s
    ##   4800K .......... .......... .......... .......... ..........  7% 12.7M 3s
    ##   4850K .......... .......... .......... .......... ..........  7% 67.1M 3s
    ##   4900K .......... .......... .......... .......... ..........  7% 17.2M 3s
    ##   4950K .......... .......... .......... .......... ..........  7% 62.8M 3s
    ##   5000K .......... .......... .......... .......... ..........  7% 14.1M 3s
    ##   5050K .......... .......... .......... .......... ..........  7% 77.8M 3s
    ##   5100K .......... .......... .......... .......... ..........  7% 14.4M 3s
    ##   5150K .......... .......... .......... .......... ..........  7% 13.6M 3s
    ##   5200K .......... .......... .......... .......... ..........  7% 61.1M 3s
    ##   5250K .......... .......... .......... .......... ..........  7% 15.3M 3s
    ##   5300K .......... .......... .......... .......... ..........  7% 74.1M 3s
    ##   5350K .......... .......... .......... .......... ..........  7% 10.4M 3s
    ##   5400K .......... .......... .......... .......... ..........  7% 51.3M 3s
    ##   5450K .......... .......... .......... .......... ..........  8% 16.3M 3s
    ##   5500K .......... .......... .......... .......... ..........  8% 15.0M 3s
    ##   5550K .......... .......... .......... .......... ..........  8% 14.3M 3s
    ##   5600K .......... .......... .......... .......... ..........  8% 14.4M 3s
    ##   5650K .......... .......... .......... .......... ..........  8% 62.3M 3s
    ##   5700K .......... .......... .......... .......... ..........  8% 18.6M 3s
    ##   5750K .......... .......... .......... .......... ..........  8% 58.1M 3s
    ##   5800K .......... .......... .......... .......... ..........  8% 14.7M 3s
    ##   5850K .......... .......... .......... .......... ..........  8% 66.5M 3s
    ##   5900K .......... .......... .......... .......... ..........  8% 14.3M 3s
    ##   5950K .......... .......... .......... .......... ..........  8% 16.5M 3s
    ##   6000K .......... .......... .......... .......... ..........  8% 15.3M 3s
    ##   6050K .......... .......... .......... .......... ..........  8% 15.3M 3s
    ##   6100K .......... .......... .......... .......... ..........  9% 69.6M 3s
    ##   6150K .......... .......... .......... .......... ..........  9% 16.2M 3s
    ##   6200K .......... .......... .......... .......... ..........  9%  302K 5s
    ##   6250K .......... .......... .......... .......... ..........  9% 19.0M 5s
    ##   6300K .......... .......... .......... .......... ..........  9% 25.1M 5s
    ##   6350K .......... .......... .......... .......... ..........  9% 28.5M 5s
    ##   6400K .......... .......... .......... .......... ..........  9% 13.9M 5s
    ##   6450K .......... .......... .......... .......... ..........  9% 23.6M 5s
    ##   6500K .......... .......... .......... .......... ..........  9% 14.3M 5s
    ##   6550K .......... .......... .......... .......... ..........  9% 33.8M 5s
    ##   6600K .......... .......... .......... .......... ..........  9% 17.1M 5s
    ##   6650K .......... .......... .......... .......... ..........  9% 14.3M 5s
    ##   6700K .......... .......... .......... .......... ..........  9% 15.7M 5s
    ##   6750K .......... .......... .......... .......... ..........  9% 36.0M 5s
    ##   6800K .......... .......... .......... .......... .......... 10% 4.01M 5s
    ##   6850K .......... .......... .......... .......... .......... 10% 50.9M 5s
    ##   6900K .......... .......... .......... .......... .......... 10% 12.0M 5s
    ##   6950K .......... .......... .......... .......... .......... 10% 35.4M 5s
    ##   7000K .......... .......... .......... .......... .......... 10% 17.8M 5s
    ##   7050K .......... .......... .......... .......... .......... 10% 73.4M 5s
    ##   7100K .......... .......... .......... .......... .......... 10% 15.0M 5s
    ##   7150K .......... .......... .......... .......... .......... 10% 17.2M 5s
    ##   7200K .......... .......... .......... .......... .......... 10% 36.3M 5s
    ##   7250K .......... .......... .......... .......... .......... 10%  119M 5s
    ##   7300K .......... .......... .......... .......... .......... 10% 15.5M 5s
    ##   7350K .......... .......... .......... .......... .......... 10% 14.2M 5s
    ##   7400K .......... .......... .......... .......... .......... 10% 67.2M 5s
    ##   7450K .......... .......... .......... .......... .......... 10% 13.9M 5s
    ##   7500K .......... .......... .......... .......... .......... 11% 72.9M 5s
    ##   7550K .......... .......... .......... .......... .......... 11% 14.3M 5s
    ##   7600K .......... .......... .......... .......... .......... 11% 70.6M 4s
    ##   7650K .......... .......... .......... .......... .......... 11% 14.8M 4s
    ##   7700K .......... .......... .......... .......... .......... 11% 18.3M 4s
    ##   7750K .......... .......... .......... .......... .......... 11% 27.1M 4s
    ##   7800K .......... .......... .......... .......... .......... 11% 15.7M 4s
    ##   7850K .......... .......... .......... .......... .......... 11% 70.2M 4s
    ##   7900K .......... .......... .......... .......... .......... 11% 14.1M 4s
    ##   7950K .......... .......... .......... .......... .......... 11% 69.0M 4s
    ##   8000K .......... .......... .......... .......... .......... 11% 14.4M 4s
    ##   8050K .......... .......... .......... .......... .......... 11% 16.9M 4s
    ##   8100K .......... .......... .......... .......... .......... 11% 31.6M 4s
    ##   8150K .......... .......... .......... .......... .......... 12% 6.03M 4s
    ##   8200K .......... .......... .......... .......... .......... 12% 89.8M 4s
    ##   8250K .......... .......... .......... .......... .......... 12% 14.6M 4s
    ##   8300K .......... .......... .......... .......... .......... 12% 23.7M 4s
    ##   8350K .......... .......... .......... .......... .......... 12%  100M 4s
    ##   8400K .......... .......... .......... .......... .......... 12% 19.9M 4s
    ##   8450K .......... .......... .......... .......... .......... 12% 39.9M 4s
    ##   8500K .......... .......... .......... .......... .......... 12% 12.4M 4s
    ##   8550K .......... .......... .......... .......... .......... 12% 81.1M 4s
    ##   8600K .......... .......... .......... .......... .......... 12% 16.5M 4s
    ##   8650K .......... .......... .......... .......... .......... 12% 14.2M 4s
    ##   8700K .......... .......... .......... .......... .......... 12% 13.0M 4s
    ##   8750K .......... .......... .......... .......... .......... 12% 66.7M 4s
    ##   8800K .......... .......... .......... .......... .......... 12% 18.5M 4s
    ##   8850K .......... .......... .......... .......... .......... 13% 56.6M 4s
    ##   8900K .......... .......... .......... .......... .......... 13% 14.4M 4s
    ##   8950K .......... .......... .......... .......... .......... 13% 12.5M 4s
    ##   9000K .......... .......... .......... .......... .......... 13% 75.0M 4s
    ##   9050K .......... .......... .......... .......... .......... 13% 14.7M 4s
    ##   9100K .......... .......... .......... .......... .......... 13% 78.4M 4s
    ##   9150K .......... .......... .......... .......... .......... 13% 14.2M 4s
    ##   9200K .......... .......... .......... .......... .......... 13% 73.3M 4s
    ##   9250K .......... .......... .......... .......... .......... 13% 16.2M 4s
    ##   9300K .......... .......... .......... .......... .......... 13% 10.6M 4s
    ##   9350K .......... .......... .......... .......... .......... 13% 11.6M 4s
    ##   9400K .......... .......... .......... .......... .......... 13% 98.7M 4s
    ##   9450K .......... .......... .......... .......... .......... 13% 12.1M 4s
    ##   9500K .......... .......... .......... .......... .......... 13% 99.8M 4s
    ##   9550K .......... .......... .......... .......... .......... 14% 10.9M 4s
    ##   9600K .......... .......... .......... .......... .......... 14% 98.0M 4s
    ##   9650K .......... .......... .......... .......... .......... 14% 12.9M 4s
    ##   9700K .......... .......... .......... .......... .......... 14% 95.3M 4s
    ##   9750K .......... .......... .......... .......... .......... 14% 12.5M 4s
    ##   9800K .......... .......... .......... .......... .......... 14% 98.6M 4s
    ##   9850K .......... .......... .......... .......... .......... 14% 12.2M 4s
    ##   9900K .......... .......... .......... .......... .......... 14% 94.7M 4s
    ##   9950K .......... .......... .......... .......... .......... 14% 17.3M 4s
    ##  10000K .......... .......... .......... .......... .......... 14% 44.0M 4s
    ##  10050K .......... .......... .......... .......... .......... 14% 71.6M 4s
    ##  10100K .......... .......... .......... .......... .......... 14% 14.4M 4s
    ##  10150K .......... .......... .......... .......... .......... 14% 98.9M 4s
    ##  10200K .......... .......... .......... .......... .......... 15% 14.4M 4s
    ##  10250K .......... .......... .......... .......... .......... 15%  106M 4s
    ##  10300K .......... .......... .......... .......... .......... 15% 14.6M 4s
    ##  10350K .......... .......... .......... .......... .......... 15% 82.4M 4s
    ##  10400K .......... .......... .......... .......... .......... 15% 14.7M 4s
    ##  10450K .......... .......... .......... .......... .......... 15% 15.1M 4s
    ##  10500K .......... .......... .......... .......... .......... 15% 87.9M 4s
    ##  10550K .......... .......... .......... .......... .......... 15% 14.7M 4s
    ##  10600K .......... .......... .......... .......... .......... 15% 17.1M 4s
    ##  10650K .......... .......... .......... .......... .......... 15% 54.0M 4s
    ##  10700K .......... .......... .......... .......... .......... 15% 13.8M 4s
    ##  10750K .......... .......... .......... .......... .......... 15% 83.2M 4s
    ##  10800K .......... .......... .......... .......... .......... 15% 13.8M 4s
    ##  10850K .......... .......... .......... .......... .......... 15% 97.8M 4s
    ##  10900K .......... .......... .......... .......... .......... 16% 15.6M 4s
    ##  10950K .......... .......... .......... .......... .......... 16% 14.0M 4s
    ##  11000K .......... .......... .......... .......... .......... 16% 83.5M 4s
    ##  11050K .......... .......... .......... .......... .......... 16% 16.1M 4s
    ##  11100K .......... .......... .......... .......... .......... 16% 14.1M 4s
    ##  11150K .......... .......... .......... .......... .......... 16% 72.1M 4s
    ##  11200K .......... .......... .......... .......... .......... 16% 15.0M 4s
    ##  11250K .......... .......... .......... .......... .......... 16% 15.3M 4s
    ##  11300K .......... .......... .......... .......... .......... 16% 82.2M 4s
    ##  11350K .......... .......... .......... .......... .......... 16% 14.6M 4s
    ##  11400K .......... .......... .......... .......... .......... 16% 82.2M 4s
    ##  11450K .......... .......... .......... .......... .......... 16% 15.0M 4s
    ##  11500K .......... .......... .......... .......... .......... 16% 14.7M 4s
    ##  11550K .......... .......... .......... .......... .......... 16% 15.5M 4s
    ##  11600K .......... .......... .......... .......... .......... 17% 15.4M 4s
    ##  11650K .......... .......... .......... .......... .......... 17% 78.7M 4s
    ##  11700K .......... .......... .......... .......... .......... 17% 15.0M 4s
    ##  11750K .......... .......... .......... .......... .......... 17% 16.0M 4s
    ##  11800K .......... .......... .......... .......... .......... 17% 37.7M 4s
    ##  11850K .......... .......... .......... .......... .......... 17% 98.8M 4s
    ##  11900K .......... .......... .......... .......... .......... 17% 16.2M 4s
    ##  11950K .......... .......... .......... .......... .......... 17% 12.3M 4s
    ##  12000K .......... .......... .......... .......... .......... 17% 78.2M 4s
    ##  12050K .......... .......... .......... .......... .......... 17% 14.7M 4s
    ##  12100K .......... .......... .......... .......... .......... 17% 67.5M 4s
    ##  12150K .......... .......... .......... .......... .......... 17% 17.6M 4s
    ##  12200K .......... .......... .......... .......... .......... 17% 75.5M 4s
    ##  12250K .......... .......... .......... .......... .......... 18% 14.5M 4s
    ##  12300K .......... .......... .......... .......... .......... 18% 85.3M 4s
    ##  12350K .......... .......... .......... .......... .......... 18% 12.0M 4s
    ##  12400K .......... .......... .......... .......... .......... 18% 73.0M 4s
    ##  12450K .......... .......... .......... .......... .......... 18% 16.6M 4s
    ##  12500K .......... .......... .......... .......... .......... 18% 17.6M 4s
    ##  12550K .......... .......... .......... .......... .......... 18% 50.9M 4s
    ##  12600K .......... .......... .......... .......... .......... 18% 16.6M 3s
    ##  12650K .......... .......... .......... .......... .......... 18% 77.9M 3s
    ##  12700K .......... .......... .......... .......... .......... 18% 16.1M 3s
    ##  12750K .......... .......... .......... .......... .......... 18% 17.3M 3s
    ##  12800K .......... .......... .......... .......... .......... 18% 17.3M 3s
    ##  12850K .......... .......... .......... .......... .......... 18% 36.2M 3s
    ##  12900K .......... .......... .......... .......... .......... 18% 89.5M 3s
    ##  12950K .......... .......... .......... .......... .......... 19% 14.6M 3s
    ##  13000K .......... .......... .......... .......... .......... 19%  105M 3s
    ##  13050K .......... .......... .......... .......... .......... 19% 15.6M 3s
    ##  13100K .......... .......... .......... .......... .......... 19% 13.7M 3s
    ##  13150K .......... .......... .......... .......... .......... 19% 80.6M 3s
    ##  13200K .......... .......... .......... .......... .......... 19% 14.0M 3s
    ##  13250K .......... .......... .......... .......... .......... 19%  104M 3s
    ##  13300K .......... .......... .......... .......... .......... 19% 7.77M 3s
    ##  13350K .......... .......... .......... .......... .......... 19% 93.6M 3s
    ##  13400K .......... .......... .......... .......... .......... 19% 14.7M 3s
    ##  13450K .......... .......... .......... .......... .......... 19% 96.1M 3s
    ##  13500K .......... .......... .......... .......... .......... 19% 17.3M 3s
    ##  13550K .......... .......... .......... .......... .......... 19% 15.2M 3s
    ##  13600K .......... .......... .......... .......... .......... 19% 81.9M 3s
    ##  13650K .......... .......... .......... .......... .......... 20% 16.3M 3s
    ##  13700K .......... .......... .......... .......... .......... 20% 17.7M 3s
    ##  13750K .......... .......... .......... .......... .......... 20% 17.0M 3s
    ##  13800K .......... .......... .......... .......... .......... 20% 72.2M 3s
    ##  13850K .......... .......... .......... .......... .......... 20% 13.4M 3s
    ##  13900K .......... .......... .......... .......... .......... 20% 84.1M 3s
    ##  13950K .......... .......... .......... .......... .......... 20% 14.1M 3s
    ##  14000K .......... .......... .......... .......... .......... 20% 56.9M 3s
    ##  14050K .......... .......... .......... .......... .......... 20% 15.9M 3s
    ##  14100K .......... .......... .......... .......... .......... 20% 15.5M 3s
    ##  14150K .......... .......... .......... .......... .......... 20% 82.4M 3s
    ##  14200K .......... .......... .......... .......... .......... 20% 12.2M 3s
    ##  14250K .......... .......... .......... .......... .......... 20% 13.3M 3s
    ##  14300K .......... .......... .......... .......... .......... 21% 70.8M 3s
    ##  14350K .......... .......... .......... .......... .......... 21% 16.2M 3s
    ##  14400K .......... .......... .......... .......... .......... 21% 83.9M 3s
    ##  14450K .......... .......... .......... .......... .......... 21% 14.0M 3s
    ##  14500K .......... .......... .......... .......... .......... 21% 88.6M 3s
    ##  14550K .......... .......... .......... .......... .......... 21% 14.6M 3s
    ##  14600K .......... .......... .......... .......... .......... 21% 12.1M 3s
    ##  14650K .......... .......... .......... .......... .......... 21% 67.2M 3s
    ##  14700K .......... .......... .......... .......... .......... 21% 76.6M 3s
    ##  14750K .......... .......... .......... .......... .......... 21% 17.4M 3s
    ##  14800K .......... .......... .......... .......... .......... 21% 15.1M 3s
    ##  14850K .......... .......... .......... .......... .......... 21% 70.7M 3s
    ##  14900K .......... .......... .......... .......... .......... 21% 14.8M 3s
    ##  14950K .......... .......... .......... .......... .......... 21% 17.2M 3s
    ##  15000K .......... .......... .......... .......... .......... 22% 33.6M 3s
    ##  15050K .......... .......... .......... .......... .......... 22% 13.7M 3s
    ##  15100K .......... .......... .......... .......... .......... 22% 87.6M 3s
    ##  15150K .......... .......... .......... .......... .......... 22% 14.6M 3s
    ##  15200K .......... .......... .......... .......... .......... 22% 72.9M 3s
    ##  15250K .......... .......... .......... .......... .......... 22% 13.7M 3s
    ##  15300K .......... .......... .......... .......... .......... 22% 74.0M 3s
    ##  15350K .......... .......... .......... .......... .......... 22% 14.0M 3s
    ##  15400K .......... .......... .......... .......... .......... 22% 16.9M 3s
    ##  15450K .......... .......... .......... .......... .......... 22% 37.3M 3s
    ##  15500K .......... .......... .......... .......... .......... 22% 17.1M 3s
    ##  15550K .......... .......... .......... .......... .......... 22% 49.9M 3s
    ##  15600K .......... .......... .......... .......... .......... 22% 16.3M 3s
    ##  15650K .......... .......... .......... .......... .......... 22% 16.5M 3s
    ##  15700K .......... .......... .......... .......... .......... 23% 17.3M 3s
    ##  15750K .......... .......... .......... .......... .......... 23% 15.9M 3s
    ##  15800K .......... .......... .......... .......... .......... 23% 49.8M 3s
    ##  15850K .......... .......... .......... .......... .......... 23% 16.8M 3s
    ##  15900K .......... .......... .......... .......... .......... 23% 52.6M 3s
    ##  15950K .......... .......... .......... .......... .......... 23% 15.1M 3s
    ##  16000K .......... .......... .......... .......... .......... 23% 69.3M 3s
    ##  16050K .......... .......... .......... .......... .......... 23% 15.7M 3s
    ##  16100K .......... .......... .......... .......... .......... 23% 17.4M 3s
    ##  16150K .......... .......... .......... .......... .......... 23% 14.3M 3s
    ##  16200K .......... .......... .......... .......... .......... 23% 15.6M 3s
    ##  16250K .......... .......... .......... .......... .......... 23% 70.9M 3s
    ##  16300K .......... .......... .......... .......... .......... 23% 15.3M 3s
    ##  16350K .......... .......... .......... .......... .......... 24% 13.6M 3s
    ##  16400K .......... .......... .......... .......... .......... 24% 11.5M 3s
    ##  16450K .......... .......... .......... .......... .......... 24% 98.2M 3s
    ##  16500K .......... .......... .......... .......... .......... 24% 11.7M 3s
    ##  16550K .......... .......... .......... .......... .......... 24% 73.7M 3s
    ##  16600K .......... .......... .......... .......... .......... 24% 15.0M 3s
    ##  16650K .......... .......... .......... .......... .......... 24% 83.6M 3s
    ##  16700K .......... .......... .......... .......... .......... 24% 14.8M 3s
    ##  16750K .......... .......... .......... .......... .......... 24% 17.5M 3s
    ##  16800K .......... .......... .......... .......... .......... 24% 68.7M 3s
    ##  16850K .......... .......... .......... .......... .......... 24% 16.8M 3s
    ##  16900K .......... .......... .......... .......... .......... 24% 15.0M 3s
    ##  16950K .......... .......... .......... .......... .......... 24% 76.2M 3s
    ##  17000K .......... .......... .......... .......... .......... 24% 15.0M 3s
    ##  17050K .......... .......... .......... .......... .......... 25% 75.3M 3s
    ##  17100K .......... .......... .......... .......... .......... 25% 14.0M 3s
    ##  17150K .......... .......... .......... .......... .......... 25% 70.7M 3s
    ##  17200K .......... .......... .......... .......... .......... 25% 16.2M 3s
    ##  17250K .......... .......... .......... .......... .......... 25% 76.6M 3s
    ##  17300K .......... .......... .......... .......... .......... 25% 14.5M 3s
    ##  17350K .......... .......... .......... .......... .......... 25% 13.2M 3s
    ##  17400K .......... .......... .......... .......... .......... 25% 65.4M 3s
    ##  17450K .......... .......... .......... .......... .......... 25% 15.3M 3s
    ##  17500K .......... .......... .......... .......... .......... 25% 57.7M 3s
    ##  17550K .......... .......... .......... .......... .......... 25% 17.4M 3s
    ##  17600K .......... .......... .......... .......... .......... 25% 85.3M 3s
    ##  17650K .......... .......... .......... .......... .......... 25% 13.0M 3s
    ##  17700K .......... .......... .......... .......... .......... 26% 80.0M 3s
    ##  17750K .......... .......... .......... .......... .......... 26% 14.9M 3s
    ##  17800K .......... .......... .......... .......... .......... 26% 86.7M 3s
    ##  17850K .......... .......... .......... .......... .......... 26% 14.9M 3s
    ##  17900K .......... .......... .......... .......... .......... 26% 77.7M 3s
    ##  17950K .......... .......... .......... .......... .......... 26% 16.0M 3s
    ##  18000K .......... .......... .......... .......... .......... 26% 18.1M 3s
    ##  18050K .......... .......... .......... .......... .......... 26% 39.0M 3s
    ##  18100K .......... .......... .......... .......... .......... 26% 14.8M 3s
    ##  18150K .......... .......... .......... .......... .......... 26% 15.9M 3s
    ##  18200K .......... .......... .......... .......... .......... 26% 81.2M 3s
    ##  18250K .......... .......... .......... .......... .......... 26% 14.9M 3s
    ##  18300K .......... .......... .......... .......... .......... 26% 85.4M 3s
    ##  18350K .......... .......... .......... .......... .......... 26% 15.6M 3s
    ##  18400K .......... .......... .......... .......... .......... 27% 84.4M 3s
    ##  18450K .......... .......... .......... .......... .......... 27% 12.6M 3s
    ##  18500K .......... .......... .......... .......... .......... 27% 82.9M 3s
    ##  18550K .......... .......... .......... .......... .......... 27% 15.1M 3s
    ##  18600K .......... .......... .......... .......... .......... 27% 83.0M 3s
    ##  18650K .......... .......... .......... .......... .......... 27% 16.1M 3s
    ##  18700K .......... .......... .......... .......... .......... 27% 14.3M 3s
    ##  18750K .......... .......... .......... .......... .......... 27% 70.5M 3s
    ##  18800K .......... .......... .......... .......... .......... 27% 14.7M 3s
    ##  18850K .......... .......... .......... .......... .......... 27% 15.5M 3s
    ##  18900K .......... .......... .......... .......... .......... 27% 82.0M 3s
    ##  18950K .......... .......... .......... .......... .......... 27% 14.4M 3s
    ##  19000K .......... .......... .......... .......... .......... 27% 80.1M 3s
    ##  19050K .......... .......... .......... .......... .......... 27% 15.3M 3s
    ##  19100K .......... .......... .......... .......... .......... 28% 85.3M 3s
    ##  19150K .......... .......... .......... .......... .......... 28% 14.0M 3s
    ##  19200K .......... .......... .......... .......... .......... 28% 14.3M 3s
    ##  19250K .......... .......... .......... .......... .......... 28% 84.7M 3s
    ##  19300K .......... .......... .......... .......... .......... 28% 13.2M 3s
    ##  19350K .......... .......... .......... .......... .......... 28% 84.9M 3s
    ##  19400K .......... .......... .......... .......... .......... 28% 14.7M 3s
    ##  19450K .......... .......... .......... .......... .......... 28% 8.18M 3s
    ##  19500K .......... .......... .......... .......... .......... 28% 17.9M 3s
    ##  19550K .......... .......... .......... .......... .......... 28% 28.4M 3s
    ##  19600K .......... .......... .......... .......... .......... 28% 16.2M 3s
    ##  19650K .......... .......... .......... .......... .......... 28% 16.9M 3s
    ##  19700K .......... .......... .......... .......... .......... 28% 47.5M 3s
    ##  19750K .......... .......... .......... .......... .......... 29% 17.1M 3s
    ##  19800K .......... .......... .......... .......... .......... 29% 51.7M 3s
    ##  19850K .......... .......... .......... .......... .......... 29% 14.3M 3s
    ##  19900K .......... .......... .......... .......... .......... 29% 72.1M 3s
    ##  19950K .......... .......... .......... .......... .......... 29% 13.5M 3s
    ##  20000K .......... .......... .......... .......... .......... 29% 78.3M 3s
    ##  20050K .......... .......... .......... .......... .......... 29% 15.0M 3s
    ##  20100K .......... .......... .......... .......... .......... 29% 84.2M 3s
    ##  20150K .......... .......... .......... .......... .......... 29% 16.1M 3s
    ##  20200K .......... .......... .......... .......... .......... 29% 14.4M 3s
    ##  20250K .......... .......... .......... .......... .......... 29% 70.9M 3s
    ##  20300K .......... .......... .......... .......... .......... 29% 16.4M 3s
    ##  20350K .......... .......... .......... .......... .......... 29% 13.5M 3s
    ##  20400K .......... .......... .......... .......... .......... 29% 72.0M 3s
    ##  20450K .......... .......... .......... .......... .......... 30% 15.2M 3s
    ##  20500K .......... .......... .......... .......... .......... 30% 74.9M 3s
    ##  20550K .......... .......... .......... .......... .......... 30% 16.1M 3s
    ##  20600K .......... .......... .......... .......... .......... 30% 76.4M 3s
    ##  20650K .......... .......... .......... .......... .......... 30% 15.4M 3s
    ##  20700K .......... .......... .......... .......... .......... 30% 14.5M 3s
    ##  20750K .......... .......... .......... .......... .......... 30% 80.1M 3s
    ##  20800K .......... .......... .......... .......... .......... 30% 14.4M 3s
    ##  20850K .......... .......... .......... .......... .......... 30% 14.5M 3s
    ##  20900K .......... .......... .......... .......... .......... 30% 76.9M 3s
    ##  20950K .......... .......... .......... .......... .......... 30% 16.4M 3s
    ##  21000K .......... .......... .......... .......... .......... 30% 17.7M 3s
    ##  21050K .......... .......... .......... .......... .......... 30% 51.2M 3s
    ##  21100K .......... .......... .......... .......... .......... 30% 15.2M 3s
    ##  21150K .......... .......... .......... .......... .......... 31% 50.7M 3s
    ##  21200K .......... .......... .......... .......... .......... 31% 16.9M 3s
    ##  21250K .......... .......... .......... .......... .......... 31% 38.2M 3s
    ##  21300K .......... .......... .......... .......... .......... 31% 89.3M 3s
    ##  21350K .......... .......... .......... .......... .......... 31% 17.3M 3s
    ##  21400K .......... .......... .......... .......... .......... 31% 15.5M 3s
    ##  21450K .......... .......... .......... .......... .......... 31% 11.8M 3s
    ##  21500K .......... .......... .......... .......... .......... 31% 71.5M 3s
    ##  21550K .......... .......... .......... .......... .......... 31% 12.3M 3s
    ##  21600K .......... .......... .......... .......... .......... 31% 97.4M 3s
    ##  21650K .......... .......... .......... .......... .......... 31% 11.1M 3s
    ##  21700K .......... .......... .......... .......... .......... 31% 97.0M 3s
    ##  21750K .......... .......... .......... .......... .......... 31%  109M 3s
    ##  21800K .......... .......... .......... .......... .......... 32% 13.1M 3s
    ##  21850K .......... .......... .......... .......... .......... 32% 10.3M 3s
    ##  21900K .......... .......... .......... .......... .......... 32% 94.7M 3s
    ##  21950K .......... .......... .......... .......... .......... 32%  104M 3s
    ##  22000K .......... .......... .......... .......... .......... 32% 14.0M 3s
    ##  22050K .......... .......... .......... .......... .......... 32% 72.5M 3s
    ##  22100K .......... .......... .......... .......... .......... 32% 97.3M 3s
    ##  22150K .......... .......... .......... .......... .......... 32% 18.6M 3s
    ##  22200K .......... .......... .......... .......... .......... 32% 14.9M 3s
    ##  22250K .......... .......... .......... .......... .......... 32% 13.2M 3s
    ##  22300K .......... .......... .......... .......... .......... 32% 52.4M 3s
    ##  22350K .......... .......... .......... .......... .......... 32% 14.7M 3s
    ##  22400K .......... .......... .......... .......... .......... 32% 15.8M 3s
    ##  22450K .......... .......... .......... .......... .......... 32% 48.4M 3s
    ##  22500K .......... .......... .......... .......... .......... 33% 16.6M 3s
    ##  22550K .......... .......... .......... .......... .......... 33% 33.5M 3s
    ##  22600K .......... .......... .......... .......... .......... 33% 14.8M 3s
    ##  22650K .......... .......... .......... .......... .......... 33% 30.9M 3s
    ##  22700K .......... .......... .......... .......... .......... 33%  112M 2s
    ##  22750K .......... .......... .......... .......... .......... 33% 13.1M 2s
    ##  22800K .......... .......... .......... .......... .......... 33% 38.3M 2s
    ##  22850K .......... .......... .......... .......... .......... 33% 12.0M 2s
    ##  22900K .......... .......... .......... .......... .......... 33% 36.4M 2s
    ##  22950K .......... .......... .......... .......... .......... 33% 19.6M 2s
    ##  23000K .......... .......... .......... .......... .......... 33% 27.5M 2s
    ##  23050K .......... .......... .......... .......... .......... 33% 12.7M 2s
    ##  23100K .......... .......... .......... .......... .......... 33% 38.9M 2s
    ##  23150K .......... .......... .......... .......... .......... 33% 14.5M 2s
    ##  23200K .......... .......... .......... .......... .......... 34% 39.1M 2s
    ##  23250K .......... .......... .......... .......... .......... 34% 15.1M 2s
    ##  23300K .......... .......... .......... .......... .......... 34% 44.8M 2s
    ##  23350K .......... .......... .......... .......... .......... 34% 18.4M 2s
    ##  23400K .......... .......... .......... .......... .......... 34% 15.7M 2s
    ##  23450K .......... .......... .......... .......... .......... 34% 37.7M 2s
    ##  23500K .......... .......... .......... .......... .......... 34% 16.5M 2s
    ##  23550K .......... .......... .......... .......... .......... 34% 16.9M 2s
    ##  23600K .......... .......... .......... .......... .......... 34% 15.7M 2s
    ##  23650K .......... .......... .......... .......... .......... 34% 35.4M 2s
    ##  23700K .......... .......... .......... .......... .......... 34% 19.0M 2s
    ##  23750K .......... .......... .......... .......... .......... 34% 14.5M 2s
    ##  23800K .......... .......... .......... .......... .......... 34% 39.3M 2s
    ##  23850K .......... .......... .......... .......... .......... 35% 17.9M 2s
    ##  23900K .......... .......... .......... .......... .......... 35% 40.5M 2s
    ##  23950K .......... .......... .......... .......... .......... 35% 18.1M 2s
    ##  24000K .......... .......... .......... .......... .......... 35% 41.1M 2s
    ##  24050K .......... .......... .......... .......... .......... 35% 15.4M 2s
    ##  24100K .......... .......... .......... .......... .......... 35% 19.1M 2s
    ##  24150K .......... .......... .......... .......... .......... 35% 50.9M 2s
    ##  24200K .......... .......... .......... .......... .......... 35% 15.1M 2s
    ##  24250K .......... .......... .......... .......... .......... 35% 74.9M 2s
    ##  24300K .......... .......... .......... .......... .......... 35% 14.3M 2s
    ##  24350K .......... .......... .......... .......... .......... 35% 15.0M 2s
    ##  24400K .......... .......... .......... .......... .......... 35% 17.6M 2s
    ##  24450K .......... .......... .......... .......... .......... 35% 37.5M 2s
    ##  24500K .......... .......... .......... .......... .......... 35% 76.9M 2s
    ##  24550K .......... .......... .......... .......... .......... 36% 12.6M 2s
    ##  24600K .......... .......... .......... .......... .......... 36% 66.7M 2s
    ##  24650K .......... .......... .......... .......... .......... 36% 11.2M 2s
    ##  24700K .......... .......... .......... .......... .......... 36% 65.2M 2s
    ##  24750K .......... .......... .......... .......... .......... 36% 14.3M 2s
    ##  24800K .......... .......... .......... .......... .......... 36% 71.6M 2s
    ##  24850K .......... .......... .......... .......... .......... 36% 10.9M 2s
    ##  24900K .......... .......... .......... .......... .......... 36% 14.1M 2s
    ##  24950K .......... .......... .......... .......... .......... 36% 64.0M 2s
    ##  25000K .......... .......... .......... .......... .......... 36% 16.8M 2s
    ##  25050K .......... .......... .......... .......... .......... 36% 57.9M 2s
    ##  25100K .......... .......... .......... .......... .......... 36% 14.7M 2s
    ##  25150K .......... .......... .......... .......... .......... 36% 69.2M 2s
    ##  25200K .......... .......... .......... .......... .......... 36% 16.1M 2s
    ##  25250K .......... .......... .......... .......... .......... 37% 53.0M 2s
    ##  25300K .......... .......... .......... .......... .......... 37% 13.2M 2s
    ##  25350K .......... .......... .......... .......... .......... 37% 13.7M 2s
    ##  25400K .......... .......... .......... .......... .......... 37% 62.0M 2s
    ##  25450K .......... .......... .......... .......... .......... 37% 18.2M 2s
    ##  25500K .......... .......... .......... .......... .......... 37% 63.0M 2s
    ##  25550K .......... .......... .......... .......... .......... 37% 15.9M 2s
    ##  25600K .......... .......... .......... .......... .......... 37% 70.2M 2s
    ##  25650K .......... .......... .......... .......... .......... 37% 14.0M 2s
    ##  25700K .......... .......... .......... .......... .......... 37% 11.4M 2s
    ##  25750K .......... .......... .......... .......... .......... 37% 83.5M 2s
    ##  25800K .......... .......... .......... .......... .......... 37% 15.3M 2s
    ##  25850K .......... .......... .......... .......... .......... 37% 68.9M 2s
    ##  25900K .......... .......... .......... .......... .......... 38% 10.8M 2s
    ##  25950K .......... .......... .......... .......... .......... 38% 72.1M 2s
    ##  26000K .......... .......... .......... .......... .......... 38% 14.2M 2s
    ##  26050K .......... .......... .......... .......... .......... 38% 14.4M 2s
    ##  26100K .......... .......... .......... .......... .......... 38% 52.3M 2s
    ##  26150K .......... .......... .......... .......... .......... 38% 16.1M 2s
    ##  26200K .......... .......... .......... .......... .......... 38% 67.4M 2s
    ##  26250K .......... .......... .......... .......... .......... 38% 12.1M 2s
    ##  26300K .......... .......... .......... .......... .......... 38% 75.9M 2s
    ##  26350K .......... .......... .......... .......... .......... 38% 13.5M 2s
    ##  26400K .......... .......... .......... .......... .......... 38% 61.8M 2s
    ##  26450K .......... .......... .......... .......... .......... 38% 14.8M 2s
    ##  26500K .......... .......... .......... .......... .......... 38% 15.8M 2s
    ##  26550K .......... .......... .......... .......... .......... 38% 68.9M 2s
    ##  26600K .......... .......... .......... .......... .......... 39% 13.3M 2s
    ##  26650K .......... .......... .......... .......... .......... 39% 92.6M 2s
    ##  26700K .......... .......... .......... .......... .......... 39% 17.0M 2s
    ##  26750K .......... .......... .......... .......... .......... 39% 13.8M 2s
    ##  26800K .......... .......... .......... .......... .......... 39% 90.1M 2s
    ##  26850K .......... .......... .......... .......... .......... 39% 15.2M 2s
    ##  26900K .......... .......... .......... .......... .......... 39% 15.3M 2s
    ##  26950K .......... .......... .......... .......... .......... 39% 70.2M 2s
    ##  27000K .......... .......... .......... .......... .......... 39% 13.9M 2s
    ##  27050K .......... .......... .......... .......... .......... 39% 17.1M 2s
    ##  27100K .......... .......... .......... .......... .......... 39% 50.5M 2s
    ##  27150K .......... .......... .......... .......... .......... 39% 16.2M 2s
    ##  27200K .......... .......... .......... .......... .......... 39% 12.0M 2s
    ##  27250K .......... .......... .......... .......... .......... 39% 68.1M 2s
    ##  27300K .......... .......... .......... .......... .......... 40% 17.0M 2s
    ##  27350K .......... .......... .......... .......... .......... 40% 49.6M 2s
    ##  27400K .......... .......... .......... .......... .......... 40% 16.6M 2s
    ##  27450K .......... .......... .......... .......... .......... 40% 52.9M 2s
    ##  27500K .......... .......... .......... .......... .......... 40% 16.3M 2s
    ##  27550K .......... .......... .......... .......... .......... 40% 71.2M 2s
    ##  27600K .......... .......... .......... .......... .......... 40% 11.7M 2s
    ##  27650K .......... .......... .......... .......... .......... 40% 70.8M 2s
    ##  27700K .......... .......... .......... .......... .......... 40% 18.3M 2s
    ##  27750K .......... .......... .......... .......... .......... 40% 46.0M 2s
    ##  27800K .......... .......... .......... .......... .......... 40% 17.3M 2s
    ##  27850K .......... .......... .......... .......... .......... 40% 41.2M 2s
    ##  27900K .......... .......... .......... .......... .......... 40% 16.8M 2s
    ##  27950K .......... .......... .......... .......... .......... 41% 13.5M 2s
    ##  28000K .......... .......... .......... .......... .......... 41% 57.7M 2s
    ##  28050K .......... .......... .......... .......... .......... 41% 11.6M 2s
    ##  28100K .......... .......... .......... .......... .......... 41% 87.7M 2s
    ##  28150K .......... .......... .......... .......... .......... 41% 13.1M 2s
    ##  28200K .......... .......... .......... .......... .......... 41% 95.6M 2s
    ##  28250K .......... .......... .......... .......... .......... 41% 14.3M 2s
    ##  28300K .......... .......... .......... .......... .......... 41% 56.0M 2s
    ##  28350K .......... .......... .......... .......... .......... 41% 12.5M 2s
    ##  28400K .......... .......... .......... .......... .......... 41%  104M 2s
    ##  28450K .......... .......... .......... .......... .......... 41% 14.1M 2s
    ##  28500K .......... .......... .......... .......... .......... 41% 73.0M 2s
    ##  28550K .......... .......... .......... .......... .......... 41% 16.0M 2s
    ##  28600K .......... .......... .......... .......... .......... 41% 14.8M 2s
    ##  28650K .......... .......... .......... .......... .......... 42% 84.6M 2s
    ##  28700K .......... .......... .......... .......... .......... 42% 11.8M 2s
    ##  28750K .......... .......... .......... .......... .......... 42% 48.9M 2s
    ##  28800K .......... .......... .......... .......... .......... 42% 15.4M 2s
    ##  28850K .......... .......... .......... .......... .......... 42% 81.6M 2s
    ##  28900K .......... .......... .......... .......... .......... 42% 14.0M 2s
    ##  28950K .......... .......... .......... .......... .......... 42%  104M 2s
    ##  29000K .......... .......... .......... .......... .......... 42% 14.2M 2s
    ##  29050K .......... .......... .......... .......... .......... 42% 83.0M 2s
    ##  29100K .......... .......... .......... .......... .......... 42% 16.3M 2s
    ##  29150K .......... .......... .......... .......... .......... 42% 16.6M 2s
    ##  29200K .......... .......... .......... .......... .......... 42% 16.2M 2s
    ##  29250K .......... .......... .......... .......... .......... 42% 18.1M 2s
    ##  29300K .......... .......... .......... .......... .......... 42% 51.4M 2s
    ##  29350K .......... .......... .......... .......... .......... 43% 14.2M 2s
    ##  29400K .......... .......... .......... .......... .......... 43% 70.6M 2s
    ##  29450K .......... .......... .......... .......... .......... 43% 15.9M 2s
    ##  29500K .......... .......... .......... .......... .......... 43% 13.4M 2s
    ##  29550K .......... .......... .......... .......... .......... 43% 83.2M 2s
    ##  29600K .......... .......... .......... .......... .......... 43% 13.7M 2s
    ##  29650K .......... .......... .......... .......... .......... 43% 84.6M 2s
    ##  29700K .......... .......... .......... .......... .......... 43% 15.2M 2s
    ##  29750K .......... .......... .......... .......... .......... 43% 88.0M 2s
    ##  29800K .......... .......... .......... .......... .......... 43% 16.3M 2s
    ##  29850K .......... .......... .......... .......... .......... 43% 73.7M 2s
    ##  29900K .......... .......... .......... .......... .......... 43% 14.9M 2s
    ##  29950K .......... .......... .......... .......... .......... 43% 16.0M 2s
    ##  30000K .......... .......... .......... .......... .......... 44% 69.1M 2s
    ##  30050K .......... .......... .......... .......... .......... 44% 14.8M 2s
    ##  30100K .......... .......... .......... .......... .......... 44% 17.0M 2s
    ##  30150K .......... .......... .......... .......... .......... 44% 36.5M 2s
    ##  30200K .......... .......... .......... .......... .......... 44%  101M 2s
    ##  30250K .......... .......... .......... .......... .......... 44% 11.9M 2s
    ##  30300K .......... .......... .......... .......... .......... 44% 17.1M 2s
    ##  30350K .......... .......... .......... .......... .......... 44% 64.6M 2s
    ##  30400K .......... .......... .......... .......... .......... 44% 13.6M 2s
    ##  30450K .......... .......... .......... .......... .......... 44% 69.4M 2s
    ##  30500K .......... .......... .......... .......... .......... 44% 15.3M 2s
    ##  30550K .......... .......... .......... .......... .......... 44% 16.3M 2s
    ##  30600K .......... .......... .......... .......... .......... 44% 35.6M 2s
    ##  30650K .......... .......... .......... .......... .......... 44% 13.6M 2s
    ##  30700K .......... .......... .......... .......... .......... 45% 70.5M 2s
    ##  30750K .......... .......... .......... .......... .......... 45% 16.6M 2s
    ##  30800K .......... .......... .......... .......... .......... 45% 62.3M 2s
    ##  30850K .......... .......... .......... .......... .......... 45% 14.6M 2s
    ##  30900K .......... .......... .......... .......... .......... 45% 30.2M 2s
    ##  30950K .......... .......... .......... .......... .......... 45% 18.4M 2s
    ##  31000K .......... .......... .......... .......... .......... 45% 96.2M 2s
    ##  31050K .......... .......... .......... .......... .......... 45% 14.4M 2s
    ##  31100K .......... .......... .......... .......... .......... 45% 13.4M 2s
    ##  31150K .......... .......... .......... .......... .......... 45% 14.1M 2s
    ##  31200K .......... .......... .......... .......... .......... 45% 12.1M 2s
    ##  31250K .......... .......... .......... .......... .......... 45% 64.6M 2s
    ##  31300K .......... .......... .......... .......... .......... 45% 16.9M 2s
    ##  31350K .......... .......... .......... .......... .......... 45% 49.7M 2s
    ##  31400K .......... .......... .......... .......... .......... 46% 13.2M 2s
    ##  31450K .......... .......... .......... .......... .......... 46% 72.8M 2s
    ##  31500K .......... .......... .......... .......... .......... 46% 15.1M 2s
    ##  31550K .......... .......... .......... .......... .......... 46% 81.8M 2s
    ##  31600K .......... .......... .......... .......... .......... 46% 15.9M 2s
    ##  31650K .......... .......... .......... .......... .......... 46% 17.3M 2s
    ##  31700K .......... .......... .......... .......... .......... 46% 54.0M 2s
    ##  31750K .......... .......... .......... .......... .......... 46% 16.5M 2s
    ##  31800K .......... .......... .......... .......... .......... 46% 16.1M 2s
    ##  31850K .......... .......... .......... .......... .......... 46% 63.1M 2s
    ##  31900K .......... .......... .......... .......... .......... 46% 14.2M 2s
    ##  31950K .......... .......... .......... .......... .......... 46% 75.2M 2s
    ##  32000K .......... .......... .......... .......... .......... 46% 15.7M 2s
    ##  32050K .......... .......... .......... .......... .......... 47% 75.4M 2s
    ##  32100K .......... .......... .......... .......... .......... 47% 14.1M 2s
    ##  32150K .......... .......... .......... .......... .......... 47% 13.4M 2s
    ##  32200K .......... .......... .......... .......... .......... 47% 65.3M 2s
    ##  32250K .......... .......... .......... .......... .......... 47% 13.0M 2s
    ##  32300K .......... .......... .......... .......... .......... 47% 69.3M 2s
    ##  32350K .......... .......... .......... .......... .......... 47% 16.1M 2s
    ##  32400K .......... .......... .......... .......... .......... 47% 75.2M 2s
    ##  32450K .......... .......... .......... .......... .......... 47% 14.0M 2s
    ##  32500K .......... .......... .......... .......... .......... 47% 68.5M 2s
    ##  32550K .......... .......... .......... .......... .......... 47% 15.2M 2s
    ##  32600K .......... .......... .......... .......... .......... 47% 51.8M 2s
    ##  32650K .......... .......... .......... .......... .......... 47% 11.8M 2s
    ##  32700K .......... .......... .......... .......... .......... 47% 71.6M 2s
    ##  32750K .......... .......... .......... .......... .......... 48% 12.0M 2s
    ##  32800K .......... .......... .......... .......... .......... 48% 83.6M 2s
    ##  32850K .......... .......... .......... .......... .......... 48% 12.9M 2s
    ##  32900K .......... .......... .......... .......... .......... 48% 66.3M 2s
    ##  32950K .......... .......... .......... .......... .......... 48% 14.5M 2s
    ##  33000K .......... .......... .......... .......... .......... 48% 54.5M 2s
    ##  33050K .......... .......... .......... .......... .......... 48% 20.6M 2s
    ##  33100K .......... .......... .......... .......... .......... 48% 55.1M 2s
    ##  33150K .......... .......... .......... .......... .......... 48% 12.4M 2s
    ##  33200K .......... .......... .......... .......... .......... 48% 61.3M 2s
    ##  33250K .......... .......... .......... .......... .......... 48% 16.2M 2s
    ##  33300K .......... .......... .......... .......... .......... 48% 69.1M 2s
    ##  33350K .......... .......... .......... .......... .......... 48% 12.5M 2s
    ##  33400K .......... .......... .......... .......... .......... 49% 16.0M 2s
    ##  33450K .......... .......... .......... .......... .......... 49% 64.3M 2s
    ##  33500K .......... .......... .......... .......... .......... 49% 14.1M 2s
    ##  33550K .......... .......... .......... .......... .......... 49% 98.5M 2s
    ##  33600K .......... .......... .......... .......... .......... 49% 15.5M 2s
    ##  33650K .......... .......... .......... .......... .......... 49% 15.7M 2s
    ##  33700K .......... .......... .......... .......... .......... 49% 15.2M 2s
    ##  33750K .......... .......... .......... .......... .......... 49% 81.1M 2s
    ##  33800K .......... .......... .......... .......... .......... 49% 14.5M 2s
    ##  33850K .......... .......... .......... .......... .......... 49% 15.1M 2s
    ##  33900K .......... .......... .......... .......... .......... 49% 76.4M 2s
    ##  33950K .......... .......... .......... .......... .......... 49% 15.4M 2s
    ##  34000K .......... .......... .......... .......... .......... 49% 79.3M 2s
    ##  34050K .......... .......... .......... .......... .......... 49% 15.5M 2s
    ##  34100K .......... .......... .......... .......... .......... 50% 72.0M 2s
    ##  34150K .......... .......... .......... .......... .......... 50% 13.3M 2s
    ##  34200K .......... .......... .......... .......... .......... 50% 17.2M 2s
    ##  34250K .......... .......... .......... .......... .......... 50% 37.8M 2s
    ##  34300K .......... .......... .......... .......... .......... 50% 84.3M 2s
    ##  34350K .......... .......... .......... .......... .......... 50% 14.6M 2s
    ##  34400K .......... .......... .......... .......... .......... 50% 83.5M 2s
    ##  34450K .......... .......... .......... .......... .......... 50% 14.4M 2s
    ##  34500K .......... .......... .......... .......... .......... 50% 80.7M 2s
    ##  34550K .......... .......... .......... .......... .......... 50% 15.2M 2s
    ##  34600K .......... .......... .......... .......... .......... 50% 16.5M 2s
    ##  34650K .......... .......... .......... .......... .......... 50% 56.0M 2s
    ##  34700K .......... .......... .......... .......... .......... 50% 15.2M 2s
    ##  34750K .......... .......... .......... .......... .......... 50% 17.4M 2s
    ##  34800K .......... .......... .......... .......... .......... 51% 51.1M 2s
    ##  34850K .......... .......... .......... .......... .......... 51% 15.4M 2s
    ##  34900K .......... .......... .......... .......... .......... 51% 78.6M 2s
    ##  34950K .......... .......... .......... .......... .......... 51% 14.1M 2s
    ##  35000K .......... .......... .......... .......... .......... 51% 15.4M 2s
    ##  35050K .......... .......... .......... .......... .......... 51% 78.6M 2s
    ##  35100K .......... .......... .......... .......... .......... 51% 16.3M 2s
    ##  35150K .......... .......... .......... .......... .......... 51% 72.9M 2s
    ##  35200K .......... .......... .......... .......... .......... 51% 15.8M 2s
    ##  35250K .......... .......... .......... .......... .......... 51% 16.6M 2s
    ##  35300K .......... .......... .......... .......... .......... 51% 41.1M 2s
    ##  35350K .......... .......... .......... .......... .......... 51% 16.3M 2s
    ##  35400K .......... .......... .......... .......... .......... 51% 58.6M 2s
    ##  35450K .......... .......... .......... .......... .......... 52% 17.9M 2s
    ##  35500K .......... .......... .......... .......... .......... 52% 14.5M 2s
    ##  35550K .......... .......... .......... .......... .......... 52% 18.0M 2s
    ##  35600K .......... .......... .......... .......... .......... 52% 50.8M 2s
    ##  35650K .......... .......... .......... .......... .......... 52% 15.7M 2s
    ##  35700K .......... .......... .......... .......... .......... 52% 16.7M 2s
    ##  35750K .......... .......... .......... .......... .......... 52% 49.6M 2s
    ##  35800K .......... .......... .......... .......... .......... 52% 17.3M 2s
    ##  35850K .......... .......... .......... .......... .......... 52% 68.9M 2s
    ##  35900K .......... .......... .......... .......... .......... 52% 14.9M 2s
    ##  35950K .......... .......... .......... .......... .......... 52% 64.4M 2s
    ##  36000K .......... .......... .......... .......... .......... 52% 15.9M 2s
    ##  36050K .......... .......... .......... .......... .......... 52% 15.1M 2s
    ##  36100K .......... .......... .......... .......... .......... 52% 77.1M 2s
    ##  36150K .......... .......... .......... .......... .......... 53% 15.5M 2s
    ##  36200K .......... .......... .......... .......... .......... 53% 15.1M 2s
    ##  36250K .......... .......... .......... .......... .......... 53% 58.9M 2s
    ##  36300K .......... .......... .......... .......... .......... 53% 14.3M 2s
    ##  36350K .......... .......... .......... .......... .......... 53% 54.7M 2s
    ##  36400K .......... .......... .......... .......... .......... 53% 13.9M 2s
    ##  36450K .......... .......... .......... .......... .......... 53% 68.0M 2s
    ##  36500K .......... .......... .......... .......... .......... 53% 15.5M 2s
    ##  36550K .......... .......... .......... .......... .......... 53% 13.4M 2s
    ##  36600K .......... .......... .......... .......... .......... 53% 71.9M 2s
    ##  36650K .......... .......... .......... .......... .......... 53%  108M 2s
    ##  36700K .......... .......... .......... .......... .......... 53% 14.1M 2s
    ##  36750K .......... .......... .......... .......... .......... 53% 75.2M 2s
    ##  36800K .......... .......... .......... .......... .......... 53% 16.2M 2s
    ##  36850K .......... .......... .......... .......... .......... 54% 15.9M 2s
    ##  36900K .......... .......... .......... .......... .......... 54% 51.2M 2s
    ##  36950K .......... .......... .......... .......... .......... 54% 14.3M 2s
    ##  37000K .......... .......... .......... .......... .......... 54% 70.6M 2s
    ##  37050K .......... .......... .......... .......... .......... 54% 16.4M 2s
    ##  37100K .......... .......... .......... .......... .......... 54% 84.0M 2s
    ##  37150K .......... .......... .......... .......... .......... 54% 14.7M 2s
    ##  37200K .......... .......... .......... .......... .......... 54% 13.3M 2s
    ##  37250K .......... .......... .......... .......... .......... 54% 70.5M 2s
    ##  37300K .......... .......... .......... .......... .......... 54% 16.8M 2s
    ##  37350K .......... .......... .......... .......... .......... 54% 66.8M 2s
    ##  37400K .......... .......... .......... .......... .......... 54% 16.5M 2s
    ##  37450K .......... .......... .......... .......... .......... 54% 78.4M 2s
    ##  37500K .......... .......... .......... .......... .......... 55% 15.0M 2s
    ##  37550K .......... .......... .......... .......... .......... 55% 16.4M 2s
    ##  37600K .......... .......... .......... .......... .......... 55% 44.7M 2s
    ##  37650K .......... .......... .......... .......... .......... 55% 15.2M 2s
    ##  37700K .......... .......... .......... .......... .......... 55% 73.3M 2s
    ##  37750K .......... .......... .......... .......... .......... 55% 14.7M 2s
    ##  37800K .......... .......... .......... .......... .......... 55% 14.3M 2s
    ##  37850K .......... .......... .......... .......... .......... 55% 87.5M 2s
    ##  37900K .......... .......... .......... .......... .......... 55% 15.3M 2s
    ##  37950K .......... .......... .......... .......... .......... 55% 54.9M 2s
    ##  38000K .......... .......... .......... .......... .......... 55% 14.1M 2s
    ##  38050K .......... .......... .......... .......... .......... 55% 76.8M 2s
    ##  38100K .......... .......... .......... .......... .......... 55% 15.1M 2s
    ##  38150K .......... .......... .......... .......... .......... 55% 16.5M 2s
    ##  38200K .......... .......... .......... .......... .......... 56% 54.3M 2s
    ##  38250K .......... .......... .......... .......... .......... 56% 15.1M 2s
    ##  38300K .......... .......... .......... .......... .......... 56% 15.8M 2s
    ##  38350K .......... .......... .......... .......... .......... 56% 14.3M 2s
    ##  38400K .......... .......... .......... .......... .......... 56% 75.6M 2s
    ##  38450K .......... .......... .......... .......... .......... 56% 14.0M 2s
    ##  38500K .......... .......... .......... .......... .......... 56% 74.7M 2s
    ##  38550K .......... .......... .......... .......... .......... 56% 13.3M 2s
    ##  38600K .......... .......... .......... .......... .......... 56% 71.7M 2s
    ##  38650K .......... .......... .......... .......... .......... 56% 12.4M 2s
    ##  38700K .......... .......... .......... .......... .......... 56% 73.1M 1s
    ##  38750K .......... .......... .......... .......... .......... 56% 13.4M 1s
    ##  38800K .......... .......... .......... .......... .......... 56% 57.4M 1s
    ##  38850K .......... .......... .......... .......... .......... 56% 15.9M 1s
    ##  38900K .......... .......... .......... .......... .......... 57% 54.0M 1s
    ##  38950K .......... .......... .......... .......... .......... 57% 12.1M 1s
    ##  39000K .......... .......... .......... .......... .......... 57% 73.7M 1s
    ##  39050K .......... .......... .......... .......... .......... 57% 18.1M 1s
    ##  39100K .......... .......... .......... .......... .......... 57% 43.4M 1s
    ##  39150K .......... .......... .......... .......... .......... 57% 15.0M 1s
    ##  39200K .......... .......... .......... .......... .......... 57% 78.4M 1s
    ##  39250K .......... .......... .......... .......... .......... 57% 14.2M 1s
    ##  39300K .......... .......... .......... .......... .......... 57% 70.9M 1s
    ##  39350K .......... .......... .......... .......... .......... 57% 16.3M 1s
    ##  39400K .......... .......... .......... .......... .......... 57% 80.3M 1s
    ##  39450K .......... .......... .......... .......... .......... 57% 15.8M 1s
    ##  39500K .......... .......... .......... .......... .......... 57% 12.3M 1s
    ##  39550K .......... .......... .......... .......... .......... 58% 91.0M 1s
    ##  39600K .......... .......... .......... .......... .......... 58% 13.9M 1s
    ##  39650K .......... .......... .......... .......... .......... 58% 92.2M 1s
    ##  39700K .......... .......... .......... .......... .......... 58% 15.8M 1s
    ##  39750K .......... .......... .......... .......... .......... 58% 14.1M 1s
    ##  39800K .......... .......... .......... .......... .......... 58% 73.1M 1s
    ##  39850K .......... .......... .......... .......... .......... 58% 81.9M 1s
    ##  39900K .......... .......... .......... .......... .......... 58% 13.6M 1s
    ##  39950K .......... .......... .......... .......... .......... 58% 15.4M 1s
    ##  40000K .......... .......... .......... .......... .......... 58% 78.3M 1s
    ##  40050K .......... .......... .......... .......... .......... 58% 14.9M 1s
    ##  40100K .......... .......... .......... .......... .......... 58% 88.7M 1s
    ##  40150K .......... .......... .......... .......... .......... 58% 13.9M 1s
    ##  40200K .......... .......... .......... .......... .......... 58% 70.7M 1s
    ##  40250K .......... .......... .......... .......... .......... 59% 12.2M 1s
    ##  40300K .......... .......... .......... .......... .......... 59% 89.7M 1s
    ##  40350K .......... .......... .......... .......... .......... 59% 18.2M 1s
    ##  40400K .......... .......... .......... .......... .......... 59% 15.1M 1s
    ##  40450K .......... .......... .......... .......... .......... 59% 81.6M 1s
    ##  40500K .......... .......... .......... .......... .......... 59% 15.3M 1s
    ##  40550K .......... .......... .......... .......... .......... 59% 72.7M 1s
    ##  40600K .......... .......... .......... .......... .......... 59% 15.2M 1s
    ##  40650K .......... .......... .......... .......... .......... 59% 15.8M 1s
    ##  40700K .......... .......... .......... .......... .......... 59% 34.4M 1s
    ##  40750K .......... .......... .......... .......... .......... 59% 87.6M 1s
    ##  40800K .......... .......... .......... .......... .......... 59% 14.9M 1s
    ##  40850K .......... .......... .......... .......... .......... 59% 15.8M 1s
    ##  40900K .......... .......... .......... .......... .......... 59% 23.0M 1s
    ##  40950K .......... .......... .......... .......... .......... 60%  100M 1s
    ##  41000K .......... .......... .......... .......... .......... 60% 15.9M 1s
    ##  41050K .......... .......... .......... .......... .......... 60% 14.8M 1s
    ##  41100K .......... .......... .......... .......... .......... 60% 70.0M 1s
    ##  41150K .......... .......... .......... .......... .......... 60% 16.3M 1s
    ##  41200K .......... .......... .......... .......... .......... 60% 17.8M 1s
    ##  41250K .......... .......... .......... .......... .......... 60% 78.3M 1s
    ##  41300K .......... .......... .......... .......... .......... 60% 46.0M 1s
    ##  41350K .......... .......... .......... .......... .......... 60% 15.5M 1s
    ##  41400K .......... .......... .......... .......... .......... 60% 13.0M 1s
    ##  41450K .......... .......... .......... .......... .......... 60% 67.4M 1s
    ##  41500K .......... .......... .......... .......... .......... 60% 16.6M 1s
    ##  41550K .......... .......... .......... .......... .......... 60% 74.0M 1s
    ##  41600K .......... .......... .......... .......... .......... 61% 12.9M 1s
    ##  41650K .......... .......... .......... .......... .......... 61% 94.7M 1s
    ##  41700K .......... .......... .......... .......... .......... 61% 14.7M 1s
    ##  41750K .......... .......... .......... .......... .......... 61% 85.6M 1s
    ##  41800K .......... .......... .......... .......... .......... 61% 14.1M 1s
    ##  41850K .......... .......... .......... .......... .......... 61% 18.0M 1s
    ##  41900K .......... .......... .......... .......... .......... 61% 53.5M 1s
    ##  41950K .......... .......... .......... .......... .......... 61% 13.3M 1s
    ##  42000K .......... .......... .......... .......... .......... 61% 71.8M 1s
    ##  42050K .......... .......... .......... .......... .......... 61% 15.3M 1s
    ##  42100K .......... .......... .......... .......... .......... 61% 75.6M 1s
    ##  42150K .......... .......... .......... .......... .......... 61% 14.8M 1s
    ##  42200K .......... .......... .......... .......... .......... 61% 13.8M 1s
    ##  42250K .......... .......... .......... .......... .......... 61% 14.6M 1s
    ##  42300K .......... .......... .......... .......... .......... 62% 58.9M 1s
    ##  42350K .......... .......... .......... .......... .......... 62% 16.7M 1s
    ##  42400K .......... .......... .......... .......... .......... 62% 17.1M 1s
    ##  42450K .......... .......... .......... .......... .......... 62% 64.1M 1s
    ##  42500K .......... .......... .......... .......... .......... 62% 13.8M 1s
    ##  42550K .......... .......... .......... .......... .......... 62% 17.0M 1s
    ##  42600K .......... .......... .......... .......... .......... 62% 51.1M 1s
    ##  42650K .......... .......... .......... .......... .......... 62% 13.6M 1s
    ##  42700K .......... .......... .......... .......... .......... 62% 57.9M 1s
    ##  42750K .......... .......... .......... .......... .......... 62% 16.5M 1s
    ##  42800K .......... .......... .......... .......... .......... 62% 79.1M 1s
    ##  42850K .......... .......... .......... .......... .......... 62% 13.0M 1s
    ##  42900K .......... .......... .......... .......... .......... 62% 64.0M 1s
    ##  42950K .......... .......... .......... .......... .......... 62% 13.9M 1s
    ##  43000K .......... .......... .......... .......... .......... 63% 14.4M 1s
    ##  43050K .......... .......... .......... .......... .......... 63% 77.1M 1s
    ##  43100K .......... .......... .......... .......... .......... 63% 14.6M 1s
    ##  43150K .......... .......... .......... .......... .......... 63% 17.4M 1s
    ##  43200K .......... .......... .......... .......... .......... 63% 54.7M 1s
    ##  43250K .......... .......... .......... .......... .......... 63% 16.6M 1s
    ##  43300K .......... .......... .......... .......... .......... 63% 16.5M 1s
    ##  43350K .......... .......... .......... .......... .......... 63% 12.1M 1s
    ##  43400K .......... .......... .......... .......... .......... 63% 62.9M 1s
    ##  43450K .......... .......... .......... .......... .......... 63% 83.7M 1s
    ##  43500K .......... .......... .......... .......... .......... 63% 15.4M 1s
    ##  43550K .......... .......... .......... .......... .......... 63% 89.3M 1s
    ##  43600K .......... .......... .......... .......... .......... 63% 15.1M 1s
    ##  43650K .......... .......... .......... .......... .......... 64% 17.6M 1s
    ##  43700K .......... .......... .......... .......... .......... 64% 43.0M 1s
    ##  43750K .......... .......... .......... .......... .......... 64% 15.4M 1s
    ##  43800K .......... .......... .......... .......... .......... 64% 55.7M 1s
    ##  43850K .......... .......... .......... .......... .......... 64% 10.7M 1s
    ##  43900K .......... .......... .......... .......... .......... 64% 72.4M 1s
    ##  43950K .......... .......... .......... .......... .......... 64% 15.2M 1s
    ##  44000K .......... .......... .......... .......... .......... 64% 71.1M 1s
    ##  44050K .......... .......... .......... .......... .......... 64% 16.2M 1s
    ##  44100K .......... .......... .......... .......... .......... 64% 16.1M 1s
    ##  44150K .......... .......... .......... .......... .......... 64% 53.9M 1s
    ##  44200K .......... .......... .......... .......... .......... 64% 70.9M 1s
    ##  44250K .......... .......... .......... .......... .......... 64% 16.4M 1s
    ##  44300K .......... .......... .......... .......... .......... 64% 18.6M 1s
    ##  44350K .......... .......... .......... .......... .......... 65% 64.1M 1s
    ##  44400K .......... .......... .......... .......... .......... 65% 14.7M 1s
    ##  44450K .......... .......... .......... .......... .......... 65% 16.0M 1s
    ##  44500K .......... .......... .......... .......... .......... 65% 15.0M 1s
    ##  44550K .......... .......... .......... .......... .......... 65% 48.9M 1s
    ##  44600K .......... .......... .......... .......... .......... 65% 16.6M 1s
    ##  44650K .......... .......... .......... .......... .......... 65% 52.8M 1s
    ##  44700K .......... .......... .......... .......... .......... 65% 12.8M 1s
    ##  44750K .......... .......... .......... .......... .......... 65% 55.7M 1s
    ##  44800K .......... .......... .......... .......... .......... 65% 14.1M 1s
    ##  44850K .......... .......... .......... .......... .......... 65% 16.1M 1s
    ##  44900K .......... .......... .......... .......... .......... 65% 54.9M 1s
    ##  44950K .......... .......... .......... .......... .......... 65% 16.5M 1s
    ##  45000K .......... .......... .......... .......... .......... 65% 56.0M 1s
    ##  45050K .......... .......... .......... .......... .......... 66% 17.1M 1s
    ##  45100K .......... .......... .......... .......... .......... 66% 63.5M 1s
    ##  45150K .......... .......... .......... .......... .......... 66% 16.1M 1s
    ##  45200K .......... .......... .......... .......... .......... 66% 81.2M 1s
    ##  45250K .......... .......... .......... .......... .......... 66% 16.1M 1s
    ##  45300K .......... .......... .......... .......... .......... 66% 48.4M 1s
    ##  45350K .......... .......... .......... .......... .......... 66% 16.1M 1s
    ##  45400K .......... .......... .......... .......... .......... 66% 14.9M 1s
    ##  45450K .......... .......... .......... .......... .......... 66% 68.0M 1s
    ##  45500K .......... .......... .......... .......... .......... 66% 15.2M 1s
    ##  45550K .......... .......... .......... .......... .......... 66% 68.9M 1s
    ##  45600K .......... .......... .......... .......... .......... 66% 13.4M 1s
    ##  45650K .......... .......... .......... .......... .......... 66% 85.5M 1s
    ##  45700K .......... .......... .......... .......... .......... 67% 15.8M 1s
    ##  45750K .......... .......... .......... .......... .......... 67% 18.1M 1s
    ##  45800K .......... .......... .......... .......... .......... 67% 48.8M 1s
    ##  45850K .......... .......... .......... .......... .......... 67% 15.6M 1s
    ##  45900K .......... .......... .......... .......... .......... 67% 72.0M 1s
    ##  45950K .......... .......... .......... .......... .......... 67% 15.3M 1s
    ##  46000K .......... .......... .......... .......... .......... 67% 15.0M 1s
    ##  46050K .......... .......... .......... .......... .......... 67% 15.9M 1s
    ##  46100K .......... .......... .......... .......... .......... 67% 13.0M 1s
    ##  46150K .......... .......... .......... .......... .......... 67% 58.6M 1s
    ##  46200K .......... .......... .......... .......... .......... 67% 16.5M 1s
    ##  46250K .......... .......... .......... .......... .......... 67% 56.2M 1s
    ##  46300K .......... .......... .......... .......... .......... 67% 16.9M 1s
    ##  46350K .......... .......... .......... .......... .......... 67% 15.2M 1s
    ##  46400K .......... .......... .......... .......... .......... 68% 55.9M 1s
    ##  46450K .......... .......... .......... .......... .......... 68% 14.3M 1s
    ##  46500K .......... .......... .......... .......... .......... 68% 79.5M 1s
    ##  46550K .......... .......... .......... .......... .......... 68% 15.8M 1s
    ##  46600K .......... .......... .......... .......... .......... 68% 77.2M 1s
    ##  46650K .......... .......... .......... .......... .......... 68% 12.4M 1s
    ##  46700K .......... .......... .......... .......... .......... 68% 81.2M 1s
    ##  46750K .......... .......... .......... .......... .......... 68% 16.1M 1s
    ##  46800K .......... .......... .......... .......... .......... 68% 54.3M 1s
    ##  46850K .......... .......... .......... .......... .......... 68% 14.5M 1s
    ##  46900K .......... .......... .......... .......... .......... 68% 18.0M 1s
    ##  46950K .......... .......... .......... .......... .......... 68% 62.3M 1s
    ##  47000K .......... .......... .......... .......... .......... 68% 15.1M 1s
    ##  47050K .......... .......... .......... .......... .......... 68% 80.3M 1s
    ##  47100K .......... .......... .......... .......... .......... 69% 15.9M 1s
    ##  47150K .......... .......... .......... .......... .......... 69% 14.5M 1s
    ##  47200K .......... .......... .......... .......... .......... 69% 60.5M 1s
    ##  47250K .......... .......... .......... .......... .......... 69% 16.2M 1s
    ##  47300K .......... .......... .......... .......... .......... 69% 55.2M 1s
    ##  47350K .......... .......... .......... .......... .......... 69% 16.5M 1s
    ##  47400K .......... .......... .......... .......... .......... 69% 56.2M 1s
    ##  47450K .......... .......... .......... .......... .......... 69% 15.8M 1s
    ##  47500K .......... .......... .......... .......... .......... 69% 16.1M 1s
    ##  47550K .......... .......... .......... .......... .......... 69% 67.8M 1s
    ##  47600K .......... .......... .......... .......... .......... 69% 52.4M 1s
    ##  47650K .......... .......... .......... .......... .......... 69% 14.0M 1s
    ##  47700K .......... .......... .......... .......... .......... 69% 13.3M 1s
    ##  47750K .......... .......... .......... .......... .......... 70% 63.7M 1s
    ##  47800K .......... .......... .......... .......... .......... 70% 15.6M 1s
    ##  47850K .......... .......... .......... .......... .......... 70% 69.0M 1s
    ##  47900K .......... .......... .......... .......... .......... 70% 13.2M 1s
    ##  47950K .......... .......... .......... .......... .......... 70% 81.8M 1s
    ##  48000K .......... .......... .......... .......... .......... 70% 15.2M 1s
    ##  48050K .......... .......... .......... .......... .......... 70% 76.5M 1s
    ##  48100K .......... .......... .......... .......... .......... 70% 15.0M 1s
    ##  48150K .......... .......... .......... .......... .......... 70% 72.8M 1s
    ##  48200K .......... .......... .......... .......... .......... 70% 16.0M 1s
    ##  48250K .......... .......... .......... .......... .......... 70% 13.6M 1s
    ##  48300K .......... .......... .......... .......... .......... 70% 52.3M 1s
    ##  48350K .......... .......... .......... .......... .......... 70% 14.3M 1s
    ##  48400K .......... .......... .......... .......... .......... 70% 86.2M 1s
    ##  48450K .......... .......... .......... .......... .......... 71% 13.4M 1s
    ##  48500K .......... .......... .......... .......... .......... 71% 61.6M 1s
    ##  48550K .......... .......... .......... .......... .......... 71% 14.9M 1s
    ##  48600K .......... .......... .......... .......... .......... 71% 16.9M 1s
    ##  48650K .......... .......... .......... .......... .......... 71% 45.1M 1s
    ##  48700K .......... .......... .......... .......... .......... 71% 14.2M 1s
    ##  48750K .......... .......... .......... .......... .......... 71% 18.5M 1s
    ##  48800K .......... .......... .......... .......... .......... 71% 32.2M 1s
    ##  48850K .......... .......... .......... .......... .......... 71% 83.0M 1s
    ##  48900K .......... .......... .......... .......... .......... 71% 16.5M 1s
    ##  48950K .......... .......... .......... .......... .......... 71% 17.9M 1s
    ##  49000K .......... .......... .......... .......... .......... 71% 49.0M 1s
    ##  49050K .......... .......... .......... .......... .......... 71% 13.2M 1s
    ##  49100K .......... .......... .......... .......... .......... 72% 85.6M 1s
    ##  49150K .......... .......... .......... .......... .......... 72% 15.3M 1s
    ##  49200K .......... .......... .......... .......... .......... 72% 16.2M 1s
    ##  49250K .......... .......... .......... .......... .......... 72% 51.8M 1s
    ##  49300K .......... .......... .......... .......... .......... 72% 14.9M 1s
    ##  49350K .......... .......... .......... .......... .......... 72% 52.6M 1s
    ##  49400K .......... .......... .......... .......... .......... 72% 16.7M 1s
    ##  49450K .......... .......... .......... .......... .......... 72% 15.7M 1s
    ##  49500K .......... .......... .......... .......... .......... 72% 64.8M 1s
    ##  49550K .......... .......... .......... .......... .......... 72% 15.2M 1s
    ##  49600K .......... .......... .......... .......... .......... 72% 70.0M 1s
    ##  49650K .......... .......... .......... .......... .......... 72% 15.4M 1s
    ##  49700K .......... .......... .......... .......... .......... 72% 17.4M 1s
    ##  49750K .......... .......... .......... .......... .......... 72% 37.5M 1s
    ##  49800K .......... .......... .......... .......... .......... 73% 14.8M 1s
    ##  49850K .......... .......... .......... .......... .......... 73% 68.3M 1s
    ##  49900K .......... .......... .......... .......... .......... 73% 15.3M 1s
    ##  49950K .......... .......... .......... .......... .......... 73% 18.1M 1s
    ##  50000K .......... .......... .......... .......... .......... 73% 37.6M 1s
    ##  50050K .......... .......... .......... .......... .......... 73%  102M 1s
    ##  50100K .......... .......... .......... .......... .......... 73% 15.0M 1s
    ##  50150K .......... .......... .......... .......... .......... 73% 68.6M 1s
    ##  50200K .......... .......... .......... .......... .......... 73% 13.4M 1s
    ##  50250K .......... .......... .......... .......... .......... 73% 12.0M 1s
    ##  50300K .......... .......... .......... .......... .......... 73% 53.4M 1s
    ##  50350K .......... .......... .......... .......... .......... 73% 85.1M 1s
    ##  50400K .......... .......... .......... .......... .......... 73% 20.5M 1s
    ##  50450K .......... .......... .......... .......... .......... 73% 59.3M 1s
    ##  50500K .......... .......... .......... .......... .......... 74% 13.4M 1s
    ##  50550K .......... .......... .......... .......... .......... 74% 45.0M 1s
    ##  50600K .......... .......... .......... .......... .......... 74% 14.4M 1s
    ##  50650K .......... .......... .......... .......... .......... 74% 16.9M 1s
    ##  50700K .......... .......... .......... .......... .......... 74% 50.0M 1s
    ##  50750K .......... .......... .......... .......... .......... 74% 10.4M 1s
    ##  50800K .......... .......... .......... .......... .......... 74% 82.1M 1s
    ##  50850K .......... .......... .......... .......... .......... 74% 16.4M 1s
    ##  50900K .......... .......... .......... .......... .......... 74% 46.7M 1s
    ##  50950K .......... .......... .......... .......... .......... 74% 14.6M 1s
    ##  51000K .......... .......... .......... .......... .......... 74% 73.0M 1s
    ##  51050K .......... .......... .......... .......... .......... 74% 14.9M 1s
    ##  51100K .......... .......... .......... .......... .......... 74% 14.5M 1s
    ##  51150K .......... .......... .......... .......... .......... 75% 82.5M 1s
    ##  51200K .......... .......... .......... .......... .......... 75% 14.4M 1s
    ##  51250K .......... .......... .......... .......... .......... 75% 71.1M 1s
    ##  51300K .......... .......... .......... .......... .......... 75% 17.3M 1s
    ##  51350K .......... .......... .......... .......... .......... 75% 47.7M 1s
    ##  51400K .......... .......... .......... .......... .......... 75% 14.8M 1s
    ##  51450K .......... .......... .......... .......... .......... 75% 16.6M 1s
    ##  51500K .......... .......... .......... .......... .......... 75% 15.1M 1s
    ##  51550K .......... .......... .......... .......... .......... 75% 87.9M 1s
    ##  51600K .......... .......... .......... .......... .......... 75% 14.4M 1s
    ##  51650K .......... .......... .......... .......... .......... 75% 13.5M 1s
    ##  51700K .......... .......... .......... .......... .......... 75% 66.0M 1s
    ##  51750K .......... .......... .......... .......... .......... 75% 16.3M 1s
    ##  51800K .......... .......... .......... .......... .......... 75% 17.6M 1s
    ##  51850K .......... .......... .......... .......... .......... 76% 34.7M 1s
    ##  51900K .......... .......... .......... .......... .......... 76% 93.5M 1s
    ##  51950K .......... .......... .......... .......... .......... 76% 14.5M 1s
    ##  52000K .......... .......... .......... .......... .......... 76% 87.3M 1s
    ##  52050K .......... .......... .......... .......... .......... 76% 13.6M 1s
    ##  52100K .......... .......... .......... .......... .......... 76% 14.2M 1s
    ##  52150K .......... .......... .......... .......... .......... 76% 61.6M 1s
    ##  52200K .......... .......... .......... .......... .......... 76% 17.2M 1s
    ##  52250K .......... .......... .......... .......... .......... 76% 66.1M 1s
    ##  52300K .......... .......... .......... .......... .......... 76% 14.6M 1s
    ##  52350K .......... .......... .......... .......... .......... 76% 71.9M 1s
    ##  52400K .......... .......... .......... .......... .......... 76% 16.7M 1s
    ##  52450K .......... .......... .......... .......... .......... 76% 17.8M 1s
    ##  52500K .......... .......... .......... .......... .......... 76%  405K 1s
    ##  52550K .......... .......... .......... .......... .......... 77% 18.9M 1s
    ##  52600K .......... .......... .......... .......... .......... 77% 17.8M 1s
    ##  52650K .......... .......... .......... .......... .......... 77% 18.7M 1s
    ##  52700K .......... .......... .......... .......... .......... 77% 14.8M 1s
    ##  52750K .......... .......... .......... .......... .......... 77% 49.4M 1s
    ##  52800K .......... .......... .......... .......... .......... 77% 16.1M 1s
    ##  52850K .......... .......... .......... .......... .......... 77% 17.3M 1s
    ##  52900K .......... .......... .......... .......... .......... 77% 12.9M 1s
    ##  52950K .......... .......... .......... .......... .......... 77% 44.0M 1s
    ##  53000K .......... .......... .......... .......... .......... 77% 16.5M 1s
    ##  53050K .......... .......... .......... .......... .......... 77% 45.8M 1s
    ##  53100K .......... .......... .......... .......... .......... 77% 19.4M 1s
    ##  53150K .......... .......... .......... .......... .......... 77% 19.3M 1s
    ##  53200K .......... .......... .......... .......... .......... 78% 34.5M 1s
    ##  53250K .......... .......... .......... .......... .......... 78% 16.3M 1s
    ##  53300K .......... .......... .......... .......... .......... 78% 49.5M 1s
    ##  53350K .......... .......... .......... .......... .......... 78% 14.1M 1s
    ##  53400K .......... .......... .......... .......... .......... 78% 18.8M 1s
    ##  53450K .......... .......... .......... .......... .......... 78% 29.7M 1s
    ##  53500K .......... .......... .......... .......... .......... 78% 19.3M 1s
    ##  53550K .......... .......... .......... .......... .......... 78% 33.4M 1s
    ##  53600K .......... .......... .......... .......... .......... 78% 18.9M 1s
    ##  53650K .......... .......... .......... .......... .......... 78% 57.5M 1s
    ##  53700K .......... .......... .......... .......... .......... 78% 13.7M 1s
    ##  53750K .......... .......... .......... .......... .......... 78% 17.3M 1s
    ##  53800K .......... .......... .......... .......... .......... 78% 56.4M 1s
    ##  53850K .......... .......... .......... .......... .......... 78% 12.8M 1s
    ##  53900K .......... .......... .......... .......... .......... 79% 98.3M 1s
    ##  53950K .......... .......... .......... .......... .......... 79% 14.3M 1s
    ##  54000K .......... .......... .......... .......... .......... 79% 17.1M 1s
    ##  54050K .......... .......... .......... .......... .......... 79% 16.0M 1s
    ##  54100K .......... .......... .......... .......... .......... 79% 52.9M 1s
    ##  54150K .......... .......... .......... .......... .......... 79% 13.3M 1s
    ##  54200K .......... .......... .......... .......... .......... 79% 92.1M 1s
    ##  54250K .......... .......... .......... .......... .......... 79% 16.4M 1s
    ##  54300K .......... .......... .......... .......... .......... 79% 14.9M 1s
    ##  54350K .......... .......... .......... .......... .......... 79% 17.2M 1s
    ##  54400K .......... .......... .......... .......... .......... 79% 61.3M 1s
    ##  54450K .......... .......... .......... .......... .......... 79% 16.4M 1s
    ##  54500K .......... .......... .......... .......... .......... 79% 55.7M 1s
    ##  54550K .......... .......... .......... .......... .......... 79% 13.7M 1s
    ##  54600K .......... .......... .......... .......... .......... 80% 59.9M 1s
    ##  54650K .......... .......... .......... .......... .......... 80% 16.3M 1s
    ##  54700K .......... .......... .......... .......... .......... 80% 65.3M 1s
    ##  54750K .......... .......... .......... .......... .......... 80% 12.9M 1s
    ##  54800K .......... .......... .......... .......... .......... 80% 90.1M 1s
    ##  54850K .......... .......... .......... .......... .......... 80% 16.6M 1s
    ##  54900K .......... .......... .......... .......... .......... 80% 17.8M 1s
    ##  54950K .......... .......... .......... .......... .......... 80% 33.8M 1s
    ##  55000K .......... .......... .......... .......... .......... 80% 88.7M 1s
    ##  55050K .......... .......... .......... .......... .......... 80% 13.8M 1s
    ##  55100K .......... .......... .......... .......... .......... 80% 70.5M 1s
    ##  55150K .......... .......... .......... .......... .......... 80% 14.8M 1s
    ##  55200K .......... .......... .......... .......... .......... 80% 57.0M 1s
    ##  55250K .......... .......... .......... .......... .......... 81% 18.9M 1s
    ##  55300K .......... .......... .......... .......... .......... 81% 37.8M 1s
    ##  55350K .......... .......... .......... .......... .......... 81% 55.1M 1s
    ##  55400K .......... .......... .......... .......... .......... 81% 17.2M 1s
    ##  55450K .......... .......... .......... .......... .......... 81% 16.0M 1s
    ##  55500K .......... .......... .......... .......... .......... 81% 56.8M 1s
    ##  55550K .......... .......... .......... .......... .......... 81% 15.1M 1s
    ##  55600K .......... .......... .......... .......... .......... 81% 52.1M 1s
    ##  55650K .......... .......... .......... .......... .......... 81% 16.3M 1s
    ##  55700K .......... .......... .......... .......... .......... 81% 17.5M 1s
    ##  55750K .......... .......... .......... .......... .......... 81% 14.8M 1s
    ##  55800K .......... .......... .......... .......... .......... 81% 40.2M 1s
    ##  55850K .......... .......... .......... .......... .......... 81% 16.1M 1s
    ##  55900K .......... .......... .......... .......... .......... 81% 51.3M 1s
    ##  55950K .......... .......... .......... .......... .......... 82% 17.7M 1s
    ##  56000K .......... .......... .......... .......... .......... 82% 19.5M 1s
    ##  56050K .......... .......... .......... .......... .......... 82% 35.1M 1s
    ##  56100K .......... .......... .......... .......... .......... 82% 18.4M 1s
    ##  56150K .......... .......... .......... .......... .......... 82% 35.6M 1s
    ##  56200K .......... .......... .......... .......... .......... 82% 17.9M 1s
    ##  56250K .......... .......... .......... .......... .......... 82% 41.2M 1s
    ##  56300K .......... .......... .......... .......... .......... 82% 17.9M 1s
    ##  56350K .......... .......... .......... .......... .......... 82% 15.2M 1s
    ##  56400K .......... .......... .......... .......... .......... 82% 15.8M 1s
    ##  56450K .......... .......... .......... .......... .......... 82% 40.9M 1s
    ##  56500K .......... .......... .......... .......... .......... 82% 18.2M 1s
    ##  56550K .......... .......... .......... .......... .......... 82% 12.5M 1s
    ##  56600K .......... .......... .......... .......... .......... 82% 21.6M 1s
    ##  56650K .......... .......... .......... .......... .......... 83% 33.8M 1s
    ##  56700K .......... .......... .......... .......... .......... 83% 16.7M 1s
    ##  56750K .......... .......... .......... .......... .......... 83% 16.9M 1s
    ##  56800K .......... .......... .......... .......... .......... 83% 32.9M 1s
    ##  56850K .......... .......... .......... .......... .......... 83% 11.7M 1s
    ##  56900K .......... .......... .......... .......... .......... 83% 18.0M 1s
    ##  56950K .......... .......... .......... .......... .......... 83% 34.6M 1s
    ##  57000K .......... .......... .......... .......... .......... 83% 14.0M 1s
    ##  57050K .......... .......... .......... .......... .......... 83% 36.2M 1s
    ##  57100K .......... .......... .......... .......... .......... 83% 15.9M 1s
    ##  57150K .......... .......... .......... .......... .......... 83% 18.0M 1s
    ##  57200K .......... .......... .......... .......... .......... 83% 25.2M 1s
    ##  57250K .......... .......... .......... .......... .......... 83% 11.0M 1s
    ##  57300K .......... .......... .......... .......... .......... 84% 34.0M 1s
    ##  57350K .......... .......... .......... .......... .......... 84% 13.4M 1s
    ##  57400K .......... .......... .......... .......... .......... 84% 13.6M 1s
    ##  57450K .......... .......... .......... .......... .......... 84% 13.9M 1s
    ##  57500K .......... .......... .......... .......... .......... 84% 43.0M 1s
    ##  57550K .......... .......... .......... .......... .......... 84% 9.93M 1s
    ##  57600K .......... .......... .......... .......... .......... 84% 89.3M 1s
    ##  57650K .......... .......... .......... .......... .......... 84% 14.0M 1s
    ##  57700K .......... .......... .......... .......... .......... 84% 63.7M 1s
    ##  57750K .......... .......... .......... .......... .......... 84% 11.2M 1s
    ##  57800K .......... .......... .......... .......... .......... 84% 50.3M 1s
    ##  57850K .......... .......... .......... .......... .......... 84% 17.4M 1s
    ##  57900K .......... .......... .......... .......... .......... 84% 28.8M 1s
    ##  57950K .......... .......... .......... .......... .......... 84% 11.8M 1s
    ##  58000K .......... .......... .......... .......... .......... 85% 43.5M 1s
    ##  58050K .......... .......... .......... .......... .......... 85% 17.1M 1s
    ##  58100K .......... .......... .......... .......... .......... 85% 31.2M 1s
    ##  58150K .......... .......... .......... .......... .......... 85% 14.8M 1s
    ##  58200K .......... .......... .......... .......... .......... 85% 10.2M 1s
    ##  58250K .......... .......... .......... .......... .......... 85% 30.9M 1s
    ##  58300K .......... .......... .......... .......... .......... 85% 12.6M 1s
    ##  58350K .......... .......... .......... .......... .......... 85% 62.4M 1s
    ##  58400K .......... .......... .......... .......... .......... 85% 11.1M 0s
    ##  58450K .......... .......... .......... .......... .......... 85% 15.7M 0s
    ##  58500K .......... .......... .......... .......... .......... 85% 23.1M 0s
    ##  58550K .......... .......... .......... .......... .......... 85% 68.3M 0s
    ##  58600K .......... .......... .......... .......... .......... 85% 13.3M 0s
    ##  58650K .......... .......... .......... .......... .......... 85% 16.0M 0s
    ##  58700K .......... .......... .......... .......... .......... 86% 45.4M 0s
    ##  58750K .......... .......... .......... .......... .......... 86% 12.9M 0s
    ##  58800K .......... .......... .......... .......... .......... 86% 11.3M 0s
    ##  58850K .......... .......... .......... .......... .......... 86% 61.9M 0s
    ##  58900K .......... .......... .......... .......... .......... 86% 14.1M 0s
    ##  58950K .......... .......... .......... .......... .......... 86% 16.4M 0s
    ##  59000K .......... .......... .......... .......... .......... 86% 28.1M 0s
    ##  59050K .......... .......... .......... .......... .......... 86% 12.1M 0s
    ##  59100K .......... .......... .......... .......... .......... 86% 62.6M 0s
    ##  59150K .......... .......... .......... .......... .......... 86% 17.5M 0s
    ##  59200K .......... .......... .......... .......... .......... 86% 38.9M 0s
    ##  59250K .......... .......... .......... .......... .......... 86% 13.0M 0s
    ##  59300K .......... .......... .......... .......... .......... 86% 63.6M 0s
    ##  59350K .......... .......... .......... .......... .......... 87% 17.0M 0s
    ##  59400K .......... .......... .......... .......... .......... 87% 73.6M 0s
    ##  59450K .......... .......... .......... .......... .......... 87% 14.9M 0s
    ##  59500K .......... .......... .......... .......... .......... 87% 14.9M 0s
    ##  59550K .......... .......... .......... .......... .......... 87% 15.4M 0s
    ##  59600K .......... .......... .......... .......... .......... 87% 17.2M 0s
    ##  59650K .......... .......... .......... .......... .......... 87% 72.3M 0s
    ##  59700K .......... .......... .......... .......... .......... 87% 15.3M 0s
    ##  59750K .......... .......... .......... .......... .......... 87% 17.3M 0s
    ##  59800K .......... .......... .......... .......... .......... 87% 56.8M 0s
    ##  59850K .......... .......... .......... .......... .......... 87% 13.5M 0s
    ##  59900K .......... .......... .......... .......... .......... 87% 61.5M 0s
    ##  59950K .......... .......... .......... .......... .......... 87% 14.4M 0s
    ##  60000K .......... .......... .......... .......... .......... 87% 72.9M 0s
    ##  60050K .......... .......... .......... .......... .......... 88% 12.7M 0s
    ##  60100K .......... .......... .......... .......... .......... 88%  104M 0s
    ##  60150K .......... .......... .......... .......... .......... 88% 15.3M 0s
    ##  60200K .......... .......... .......... .......... .......... 88% 14.6M 0s
    ##  60250K .......... .......... .......... .......... .......... 88% 52.4M 0s
    ##  60300K .......... .......... .......... .......... .......... 88% 10.7M 0s
    ##  60350K .......... .......... .......... .......... .......... 88% 74.9M 0s
    ##  60400K .......... .......... .......... .......... .......... 88% 12.4M 0s
    ##  60450K .......... .......... .......... .......... .......... 88% 99.4M 0s
    ##  60500K .......... .......... .......... .......... .......... 88% 15.7M 0s
    ##  60550K .......... .......... .......... .......... .......... 88% 15.4M 0s
    ##  60600K .......... .......... .......... .......... .......... 88% 18.2M 0s
    ##  60650K .......... .......... .......... .......... .......... 88% 53.2M 0s
    ##  60700K .......... .......... .......... .......... .......... 88% 13.7M 0s
    ##  60750K .......... .......... .......... .......... .......... 89% 80.0M 0s
    ##  60800K .......... .......... .......... .......... .......... 89% 16.3M 0s
    ##  60850K .......... .......... .......... .......... .......... 89% 16.9M 0s
    ##  60900K .......... .......... .......... .......... .......... 89% 38.5M 0s
    ##  60950K .......... .......... .......... .......... .......... 89% 79.4M 0s
    ##  61000K .......... .......... .......... .......... .......... 89% 14.5M 0s
    ##  61050K .......... .......... .......... .......... .......... 89% 13.3M 0s
    ##  61100K .......... .......... .......... .......... .......... 89% 84.7M 0s
    ##  61150K .......... .......... .......... .......... .......... 89% 15.0M 0s
    ##  61200K .......... .......... .......... .......... .......... 89% 81.0M 0s
    ##  61250K .......... .......... .......... .......... .......... 89% 16.0M 0s
    ##  61300K .......... .......... .......... .......... .......... 89% 15.2M 0s
    ##  61350K .......... .......... .......... .......... .......... 89% 83.5M 0s
    ##  61400K .......... .......... .......... .......... .......... 90% 13.1M 0s
    ##  61450K .......... .......... .......... .......... .......... 90% 16.0M 0s
    ##  61500K .......... .......... .......... .......... .......... 90% 68.1M 0s
    ##  61550K .......... .......... .......... .......... .......... 90% 16.8M 0s
    ##  61600K .......... .......... .......... .......... .......... 90% 15.9M 0s
    ##  61650K .......... .......... .......... .......... .......... 90% 17.1M 0s
    ##  61700K .......... .......... .......... .......... .......... 90% 48.8M 0s
    ##  61750K .......... .......... .......... .......... .......... 90% 16.7M 0s
    ##  61800K .......... .......... .......... .......... .......... 90% 16.2M 0s
    ##  61850K .......... .......... .......... .......... .......... 90% 70.4M 0s
    ##  61900K .......... .......... .......... .......... .......... 90% 42.6M 0s
    ##  61950K .......... .......... .......... .......... .......... 90% 16.6M 0s
    ##  62000K .......... .......... .......... .......... .......... 90% 57.0M 0s
    ##  62050K .......... .......... .......... .......... .......... 90% 15.5M 0s
    ##  62100K .......... .......... .......... .......... .......... 91% 17.7M 0s
    ##  62150K .......... .......... .......... .......... .......... 91% 69.0M 0s
    ##  62200K .......... .......... .......... .......... .......... 91% 14.7M 0s
    ##  62250K .......... .......... .......... .......... .......... 91% 15.1M 0s
    ##  62300K .......... .......... .......... .......... .......... 91% 16.9M 0s
    ##  62350K .......... .......... .......... .......... .......... 91% 36.9M 0s
    ##  62400K .......... .......... .......... .......... .......... 91% 95.9M 0s
    ##  62450K .......... .......... .......... .......... .......... 91% 15.9M 0s
    ##  62500K .......... .......... .......... .......... .......... 91% 16.6M 0s
    ##  62550K .......... .......... .......... .......... .......... 91% 14.5M 0s
    ##  62600K .......... .......... .......... .......... .......... 91% 14.3M 0s
    ##  62650K .......... .......... .......... .......... .......... 91% 72.2M 0s
    ##  62700K .......... .......... .......... .......... .......... 91% 14.5M 0s
    ##  62750K .......... .......... .......... .......... .......... 91% 66.0M 0s
    ##  62800K .......... .......... .......... .......... .......... 92% 16.1M 0s
    ##  62850K .......... .......... .......... .......... .......... 92% 80.1M 0s
    ##  62900K .......... .......... .......... .......... .......... 92% 15.3M 0s
    ##  62950K .......... .......... .......... .......... .......... 92% 11.4M 0s
    ##  63000K .......... .......... .......... .......... .......... 92% 93.8M 0s
    ##  63050K .......... .......... .......... .......... .......... 92% 17.9M 0s
    ##  63100K .......... .......... .......... .......... .......... 92% 29.4M 0s
    ##  63150K .......... .......... .......... .......... .......... 92%  116M 0s
    ##  63200K .......... .......... .......... .......... .......... 92% 12.3M 0s
    ##  63250K .......... .......... .......... .......... .......... 92%  111M 0s
    ##  63300K .......... .......... .......... .......... .......... 92% 11.1M 0s
    ##  63350K .......... .......... .......... .......... .......... 92% 74.1M 0s
    ##  63400K .......... .......... .......... .......... .......... 92% 13.8M 0s
    ##  63450K .......... .......... .......... .......... .......... 93% 89.1M 0s
    ##  63500K .......... .......... .......... .......... .......... 93% 12.4M 0s
    ##  63550K .......... .......... .......... .......... .......... 93%  105M 0s
    ##  63600K .......... .......... .......... .......... .......... 93% 13.5M 0s
    ##  63650K .......... .......... .......... .......... .......... 93% 81.2M 0s
    ##  63700K .......... .......... .......... .......... .......... 93% 11.9M 0s
    ##  63750K .......... .......... .......... .......... .......... 93%  107M 0s
    ##  63800K .......... .......... .......... .......... .......... 93% 12.4M 0s
    ##  63850K .......... .......... .......... .......... .......... 93%  104M 0s
    ##  63900K .......... .......... .......... .......... .......... 93% 12.5M 0s
    ##  63950K .......... .......... .......... .......... .......... 93% 95.9M 0s
    ##  64000K .......... .......... .......... .......... .......... 93% 12.5M 0s
    ##  64050K .......... .......... .......... .......... .......... 93%  101M 0s
    ##  64100K .......... .......... .......... .......... .......... 93% 12.3M 0s
    ##  64150K .......... .......... .......... .......... .......... 94% 98.4M 0s
    ##  64200K .......... .......... .......... .......... .......... 94% 10.7M 0s
    ##  64250K .......... .......... .......... .......... .......... 94%  100M 0s
    ##  64300K .......... .......... .......... .......... .......... 94% 19.2M 0s
    ##  64350K .......... .......... .......... .......... .......... 94% 93.3M 0s
    ##  64400K .......... .......... .......... .......... .......... 94% 15.5M 0s
    ##  64450K .......... .......... .......... .......... .......... 94% 13.0M 0s
    ##  64500K .......... .......... .......... .......... .......... 94% 76.7M 0s
    ##  64550K .......... .......... .......... .......... .......... 94% 12.3M 0s
    ##  64600K .......... .......... .......... .......... .......... 94% 86.5M 0s
    ##  64650K .......... .......... .......... .......... .......... 94% 12.6M 0s
    ##  64700K .......... .......... .......... .......... .......... 94% 99.1M 0s
    ##  64750K .......... .......... .......... .......... .......... 94% 12.6M 0s
    ##  64800K .......... .......... .......... .......... .......... 95%  102M 0s
    ##  64850K .......... .......... .......... .......... .......... 95% 12.0M 0s
    ##  64900K .......... .......... .......... .......... .......... 95% 12.8M 0s
    ##  64950K .......... .......... .......... .......... .......... 95% 83.5M 0s
    ##  65000K .......... .......... .......... .......... .......... 95% 12.4M 0s
    ##  65050K .......... .......... .......... .......... .......... 95% 68.8M 0s
    ##  65100K .......... .......... .......... .......... .......... 95% 12.5M 0s
    ##  65150K .......... .......... .......... .......... .......... 95% 82.8M 0s
    ##  65200K .......... .......... .......... .......... .......... 95% 12.6M 0s
    ##  65250K .......... .......... .......... .......... .......... 95% 60.7M 0s
    ##  65300K .......... .......... .......... .......... .......... 95% 11.9M 0s
    ##  65350K .......... .......... .......... .......... .......... 95%  100M 0s
    ##  65400K .......... .......... .......... .......... .......... 95% 13.3M 0s
    ##  65450K .......... .......... .......... .......... .......... 95% 99.2M 0s
    ##  65500K .......... .......... .......... .......... .......... 96% 12.4M 0s
    ##  65550K .......... .......... .......... .......... .......... 96% 98.8M 0s
    ##  65600K .......... .......... .......... .......... .......... 96% 11.8M 0s
    ##  65650K .......... .......... .......... .......... .......... 96% 57.6M 0s
    ##  65700K .......... .......... .......... .......... .......... 96% 16.6M 0s
    ##  65750K .......... .......... .......... .......... .......... 96% 63.9M 0s
    ##  65800K .......... .......... .......... .......... .......... 96% 13.6M 0s
    ##  65850K .......... .......... .......... .......... .......... 96% 59.2M 0s
    ##  65900K .......... .......... .......... .......... .......... 96% 12.3M 0s
    ##  65950K .......... .......... .......... .......... .......... 96% 53.1M 0s
    ##  66000K .......... .......... .......... .......... .......... 96% 79.8M 0s
    ##  66050K .......... .......... .......... .......... .......... 96% 13.1M 0s
    ##  66100K .......... .......... .......... .......... .......... 96%  103M 0s
    ##  66150K .......... .......... .......... .......... .......... 96% 16.7M 0s
    ##  66200K .......... .......... .......... .......... .......... 97% 44.6M 0s
    ##  66250K .......... .......... .......... .......... .......... 97% 15.7M 0s
    ##  66300K .......... .......... .......... .......... .......... 97% 42.7M 0s
    ##  66350K .......... .......... .......... .......... .......... 97% 12.0M 0s
    ##  66400K .......... .......... .......... .......... .......... 97% 67.7M 0s
    ##  66450K .......... .......... .......... .......... .......... 97% 14.1M 0s
    ##  66500K .......... .......... .......... .......... .......... 97% 87.8M 0s
    ##  66550K .......... .......... .......... .......... .......... 97% 15.1M 0s
    ##  66600K .......... .......... .......... .......... .......... 97% 16.0M 0s
    ##  66650K .......... .......... .......... .......... .......... 97% 17.8M 0s
    ##  66700K .......... .......... .......... .......... .......... 97% 54.3M 0s
    ##  66750K .......... .......... .......... .......... .......... 97% 15.4M 0s
    ##  66800K .......... .......... .......... .......... .......... 97% 13.2M 0s
    ##  66850K .......... .......... .......... .......... .......... 98% 12.4M 0s
    ##  66900K .......... .......... .......... .......... .......... 98% 84.9M 0s
    ##  66950K .......... .......... .......... .......... .......... 98% 99.8M 0s
    ##  67000K .......... .......... .......... .......... .......... 98% 11.2M 0s
    ##  67050K .......... .......... .......... .......... .......... 98% 69.7M 0s
    ##  67100K .......... .......... .......... .......... .......... 98% 16.3M 0s
    ##  67150K .......... .......... .......... .......... .......... 98% 79.1M 0s
    ##  67200K .......... .......... .......... .......... .......... 98% 11.8M 0s
    ##  67250K .......... .......... .......... .......... .......... 98%  109M 0s
    ##  67300K .......... .......... .......... .......... .......... 98% 12.3M 0s
    ##  67350K .......... .......... .......... .......... .......... 98%  108M 0s
    ##  67400K .......... .......... .......... .......... .......... 98% 11.0M 0s
    ##  67450K .......... .......... .......... .......... .......... 98% 98.7M 0s
    ##  67500K .......... .......... .......... .......... .......... 98% 9.30M 0s
    ##  67550K .......... .......... .......... .......... .......... 99% 11.1M 0s
    ##  67600K .......... .......... .......... .......... .......... 99% 61.0M 0s
    ##  67650K .......... .......... .......... .......... .......... 99% 12.4M 0s
    ##  67700K .......... .......... .......... .......... .......... 99% 79.5M 0s
    ##  67750K .......... .......... .......... .......... .......... 99% 12.6M 0s
    ##  67800K .......... .......... .......... .......... .......... 99% 85.3M 0s
    ##  67850K .......... .......... .......... .......... .......... 99% 12.5M 0s
    ##  67900K .......... .......... .......... .......... .......... 99% 44.7M 0s
    ##  67950K .......... .......... .......... .......... .......... 99%  109M 0s
    ##  68000K .......... .......... .......... .......... .......... 99% 12.0M 0s
    ##  68050K .......... .......... .......... .......... .......... 99%  103M 0s
    ##  68100K .......... .......... .......... .......... .......... 99% 14.2M 0s
    ##  68150K .......... .......... .......... .......... .......... 99% 70.0M 0s
    ##  68200K .......... .......... .......... .......... .......... 99%  108M 0s
    ##  68250K .......... .                                          100% 5.06M=3.4s
    ## 
    ## 2026-11-03 07:37:24 (19.5 MB/s) - ‘silva_v138.2_assignSpecies.fa.gz.13’ saved [69899323/69899323]

Assignement de la taxonomie

``` r
# On assigne à nos échantillons les différents rangs taxonomiques.
taxa <- assignTaxonomy(seqtab.nochim, "~/Dada2/silva_nr99_v138.2_toGenus_trainset.fa.gz", multithread=TRUE)

taxa <- addSpecies(taxa, "~/Dada2/silva_v138.2_assignSpecies.fa.gz")

# On peut créer un tableau taxonomique
taxa.print <- taxa
rownames(taxa.print) <- NULL # Pour un affichage plus clair, on peut supprimer les noms des lignes

# On affiche ensuite notre tableau
head(taxa.print)
```

    ##      Kingdom    Phylum         Class         Order           Family          
    ## [1,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [2,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [3,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [4,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ## [5,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Bacteroidaceae"
    ## [6,] "Bacteria" "Bacteroidota" "Bacteroidia" "Bacteroidales" "Muribaculaceae"
    ##      Genus         Species
    ## [1,] NA            NA     
    ## [2,] NA            NA     
    ## [3,] NA            NA     
    ## [4,] NA            NA     
    ## [5,] "Bacteroides" NA     
    ## [6,] NA            NA

\#Evaluation de la précision de Dada2

``` r
# On utilise une communauté connue que l'on compare à nos résultats afin d'évaluer la précision de Dada2. Mock est le nom de l'échantillon témoin utilisé.
unqs.mock <- seqtab.nochim["Mock", ] # Se base sur les résultats sans les chimères.

unqs.mock <- sort(unqs.mock[unqs.mock>0], decreasing=TRUE) # Ne tient pas compte des séquences non présentes dans "Mock" et tri les résultats par ordre d'abondance décroissant.

# on peut afficher les résultats des séquences présentes dans l'échantillon "Mock"
cat("DADA2 inferred", length(unqs.mock), "sample sequences present in the Mock community.\n")
```

    ## DADA2 inferred 20 sample sequences present in the Mock community.

``` r
# On peut extraire les séquences en spécifiant le chemin où se trouve les données.
mock.ref <- getSequences(file.path(path, "HMP_MOCK.v35.fasta"))

# On compare alors les résultats en créant une fonction qui recherche une correspondance exacte entre séquences.
match.ref <- sum(sapply(names(unqs.mock), function(x) any(grepl(x, mock.ref))))

# On affiche nos résultats
cat("Of those,", sum(match.ref), "were exact matches to the expected reference sequences.\n")
```

    ## Of those, 20 were exact matches to the expected reference sequences.

\#installation phyloseq

``` r
install.packages("igraph", type = "source")
```

    ## Installing package into '/usr/local/lib/R/site-library'
    ## (as 'lib' is unspecified)

``` r
BiocManager::install("phyloseq", update = FALSE)
```

    ## 'getOption("repos")' replaces Bioconductor standard repositories, see
    ## 'help("repositories", package = "BiocManager")' for details.
    ## Replacement repositories:
    ##     CRAN: https://p3m.dev/cran/__linux__/noble/latest

    ## Bioconductor version 3.23 (BiocManager 1.30.27), R 4.6.1 (2026-06-24)

    ## Warning: package(s) not installed when version(s) same as or greater than current; use
    ##   `force = TRUE` to re-install: 'phyloseq'

On charge alors Phyloseq et les packages associés et on défini le thème
de base.

``` r
library(phyloseq); packageVersion("phyloseq")
```

    ## [1] '1.56.0'

``` r
library(Biostrings); packageVersion("Biostrings")
```

    ## Loading required package: BiocGenerics

    ## Loading required package: generics

    ## 
    ## Attaching package: 'generics'

    ## The following objects are masked from 'package:base':
    ## 
    ##     as.difftime, as.factor, as.ordered, intersect, is.element, setdiff,
    ##     setequal, union

    ## 
    ## Attaching package: 'BiocGenerics'

    ## The following objects are masked from 'package:stats':
    ## 
    ##     IQR, mad, sd, var, xtabs

    ## The following objects are masked from 'package:base':
    ## 
    ##     anyDuplicated, aperm, append, as.data.frame, basename, cbind,
    ##     colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
    ##     get, grep, grepl, is.unsorted, lapply, Map, mapply, match, mget,
    ##     order, paste, pmax, pmax.int, pmin, pmin.int, Position, rank,
    ##     rbind, Reduce, rownames, sapply, saveRDS, table, tapply, unique,
    ##     unsplit, which.max, which.min

    ## Loading required package: S4Vectors

    ## Loading required package: stats4

    ## 
    ## Attaching package: 'S4Vectors'

    ## The following object is masked from 'package:utils':
    ## 
    ##     findMatches

    ## The following objects are masked from 'package:base':
    ## 
    ##     expand.grid, I, unname

    ## Loading required package: IRanges

    ## 
    ## Attaching package: 'IRanges'

    ## The following object is masked from 'package:phyloseq':
    ## 
    ##     distance

    ## Loading required package: XVector

    ## Loading required package: Seqinfo

    ## 
    ## Attaching package: 'Biostrings'

    ## The following object is masked from 'package:base':
    ## 
    ##     strsplit

    ## [1] '2.80.2'

``` r
library(ggplot2); packageVersion("ggplot2")
```

    ## [1] '4.0.3'

``` r
theme_set(theme_bw())

# On peut extraire les noms de nos échantillons ainsi que les informations associées
samples.out <- rownames(seqtab.nochim)
subject <- sapply(strsplit(samples.out, "D"), `[`, 1) # Extrait l'identifiant de la séquence
gender <- substr(subject,1,1) # Extrait le genre
subject <- substr(subject,2,999)
day <- as.integer(sapply(strsplit(samples.out, "D"), `[`, 2)) # Extrait le jour de prélèvement

# On peut alors créer un tableau qui regroupe clairement ces informations, chaque ligne est une séquence avec son identifiant et chaque colonne une information sur celle-ci.
samdf <- data.frame(Subject=subject, Gender=gender, Day=day)

# On peut créer des catégories temporelles en fonction du jour de prélèvement.
samdf$When <- "Early"
samdf$When[samdf$Day>100] <- "Late"

# Relie les données aux séquences
rownames(samdf) <- samples.out
```

On crée ensuite un objet phyloseq contenant toutes les informations
choisies précédement

``` r
ps <- phyloseq(otu_table(seqtab.nochim, taxa_are_rows=FALSE),
               sample_data(samdf),
               tax_table(taxa))
ps <- prune_samples(sample_names(ps) != "Mock", ps) # On peut retirer l'objet "Mock" qui n'est plus utile.

dna <- Biostrings::DNAStringSet(taxa_names(ps))
names(dna) <- taxa_names(ps)
ps <- merge_phyloseq(ps, dna)
taxa_names(ps) <- paste0("ASV", seq(ntaxa(ps)))

# Affiche le contenu
ps
```

    ## phyloseq-class experiment-level object
    ## otu_table()   OTU Table:         [ 232 taxa and 19 samples ]
    ## sample_data() Sample Data:       [ 19 samples by 4 sample variables ]
    ## tax_table()   Taxonomy Table:    [ 232 taxa by 7 taxonomic ranks ]
    ## refseq()      DNAStringSet:      [ 232 reference sequences ]

Visualisation de la richesse

``` r
# On crée un graphique pour observer la diversité alpha
plot_richness(ps, x="Day", measures=c("Shannon", "Simpson"), color="When")
```

    ## Warning in estimate_richness(physeq, split = TRUE, measures = measures): The data you have provided does not have
    ## any singletons. This is highly suspicious. Results of richness
    ## estimates (for example) are probably unreliable, or wrong, if you have already
    ## trimmed low-abundance taxa from the data.
    ## 
    ## We recommended that you find the un-trimmed data and retry.

    ## Warning: `aes_string()` was deprecated in ggplot2 3.0.0.
    ## ℹ Please use tidy evaluation idioms with `aes()`.
    ## ℹ See also `vignette("ggplot2-in-packages")` for more information.
    ## ℹ The deprecated feature was likely used in the phyloseq package.
    ##   Please report the issue at <https://github.com/joey711/phyloseq/issues>.
    ## This warning is displayed once per session.
    ## Call `lifecycle::last_lifecycle_warnings()` to see where this warning was
    ## generated.

![](Dada2_2_files/figure-gfm/unnamed-chunk-28-1.png)<!-- -->

``` r
# Shannon nous permet d'observer l'abondance.
# Simpson nous permet d'obsesrver la diversité à partir de la dominance des séquences.
# Les données sont présentées selon le jour de prélèvement.
```

Ordination des données

``` r
# on crée une fonction afin de transformer l'abondance en proportion pour comparer les compositions microbiennes de manière indépendante du nombre de lecture.
ps.prop <- transform_sample_counts(ps, function(otu) otu/sum(otu))

# On calcule la différence de composition entre communauté avec la distance Bray.
ord.nmds.bray <- ordinate(ps.prop, method="NMDS", distance="bray")
```

    ## Run 0 stress 0.08043117 
    ## Run 1 stress 0.08616061 
    ## Run 2 stress 0.09477225 
    ## Run 3 stress 0.09477208 
    ## Run 4 stress 0.1212044 
    ## Run 5 stress 0.08076339 
    ## ... Procrustes: rmse 0.01054369  max resid 0.03245726 
    ## Run 6 stress 0.08043117 
    ## ... New best solution
    ## ... Procrustes: rmse 8.661381e-07  max resid 2.236766e-06 
    ## ... Similar to previous best
    ## Run 7 stress 0.1228545 
    ## Run 8 stress 0.1212044 
    ## Run 9 stress 0.08616061 
    ## Run 10 stress 0.08076337 
    ## ... Procrustes: rmse 0.01051504  max resid 0.03236376 
    ## Run 11 stress 0.08616061 
    ## Run 12 stress 0.0947722 
    ## Run 13 stress 0.1327107 
    ## Run 14 stress 0.08076342 
    ## ... Procrustes: rmse 0.010577  max resid 0.03256617 
    ## Run 15 stress 0.1212044 
    ## Run 16 stress 0.08043117 
    ## ... Procrustes: rmse 4.312028e-06  max resid 1.296939e-05 
    ## ... Similar to previous best
    ## Run 17 stress 0.08043117 
    ## ... Procrustes: rmse 1.743872e-06  max resid 4.530378e-06 
    ## ... Similar to previous best
    ## Run 18 stress 0.08616061 
    ## Run 19 stress 0.08616061 
    ## Run 20 stress 0.08616061 
    ## *** Best solution repeated 3 times

``` r
# On sort le graphique correspondant, plus les communautés sont proches plus elles sont similaires.
plot_ordination(ps.prop, ord.nmds.bray, color="When", title="Bray NMDS")
```

![](Dada2_2_files/figure-gfm/unnamed-chunk-29-1.png)<!-- -->

``` r
# On y voit une nette séparation entre les modalités de dates donc peu de similarités.
```

\#Barplot

``` r
# On calcule l'abondance totale et on ressort les 20 échantillons les plus abondants par ordre décroissant.
top20 <- names(sort(taxa_sums(ps), decreasing=TRUE))[1:20]

# On transforme l'abondance en proportion
ps.top20 <- transform_sample_counts(ps, function(OTU) OTU/sum(OTU))

# On ne garde que les 20 premières.
ps.top20 <- prune_taxa(top20, ps.top20)

# On affiche le résultat sous forme de diagramme 
plot_bar(ps.top20, x="Day", fill="Family") + facet_wrap(~When, scales="free_x")
```

![](Dada2_2_files/figure-gfm/unnamed-chunk-30-1.png)<!-- -->

``` r
# On remarque un dominance de Muribaculaceae. On ne peut cependant pas dire si elles sont plus présentes naturellement ou si elles ont été plus séquencées que d'autres.
```
