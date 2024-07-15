# Database construction

Araport11 (2016 version) and the TAIR10 genome were adopted in this example. For any other species, the key is to get a genome annotation GFF3 file and a genome assembly file, where the annotation and assembly are matching to each other, including sequence (chromosome) names.

### Download Araport11 GFF file (2016 version) and TAIR10 genome assembly

The *current* version of Araport11 genome annotation in the TAIR website is not exactly the same with the original one. To obtain the 2016 version Araport11 genome annotation, it is needed to go to the [archive page](https://www.arabidopsis.org/download/list?dir=Genes%2FAraport11_genome_release%2Farchived) and download file `Araport11_GFF3_genes_transposons.Jun2016.gff.gz`. Its MD5 check sum is `6eb0c6219aa15e73f76937bafc4fd833`.

```
wdlin@comp02:somewhere$ md5sum Araport11_GFF3_genes_transposons.Jun2016.gff.gz
6eb0c6219aa15e73f76937bafc4fd833  Araport11_GFF3_genes_transposons.Jun2016.gff.gz

wdlin@comp02:somewhere$ gzip -d Araport11_GFF3_genes_transposons.Jun2016.gff.gz

wdlin@comp02:somewhere$ head Araport11_GFF3_genes_transposons.Jun2016.gff | cut -f 1-6
##gff-version   3
Chr1    Araport11       gene    3631    5899    .
Chr1    Araport11       mRNA    3631    5899    .
Chr1    Araport11       five_prime_UTR  3631    3759    .
Chr1    Araport11       exon    3631    3913    .
Chr1    Araport11       CDS     3760    3913    .
Chr1    Araport11       exon    3996    4276    .
Chr1    Araport11       CDS     3996    4276    .
Chr1    Araport11       exon    4486    4605    .
Chr1    Araport11       CDS     4486    4605    .
```
Note that chromosome names in this Araport11 GFF3 file is in format `Chr1`, `Chr2`, ..., `Chr5`, `ChrM`, and `ChrC`.

The Araport11 genome annotation is based on the original TARI10 genome assembly. The *current* version of TAIR10 genome assembly in the TAIR website is actually `TAIR10.1` but not `TAIR10` (the difference is mitochondria). To obtain original TAIR10 genome assembly for matching the original Araport11 genome annotation, we download the genome assembly from [EnsemblPlants](https://plants.ensembl.org/Arabidopsis_thaliana/Info/Index).

```
wdlin@comp02:somewhere$ wget https://ftp.ensemblgenomes.ebi.ac.uk/pub/plants/release-59/fasta/arabidopsis_thaliana/dna/Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz

wdlin@comp02:somewhere$ gzip -d Arabidopsis_thaliana.TAIR10.dna.toplevel.fa.gz

wdlin@comp02:somewhere$ grep ">" Arabidopsis_thaliana.TAIR10.dna.toplevel.fa
>1 dna:chromosome chromosome:TAIR10:1:1:30427671:1 REF
>2 dna:chromosome chromosome:TAIR10:2:1:19698289:1 REF
>3 dna:chromosome chromosome:TAIR10:3:1:23459830:1 REF
>4 dna:chromosome chromosome:TAIR10:4:1:18585056:1 REF
>5 dna:chromosome chromosome:TAIR10:5:1:26975502:1 REF
>Mt dna:chromosome chromosome:TAIR10:Mt:1:366924:1 REF
>Pt dna:chromosome chromosome:TAIR10:Pt:1:154478:1 REF
```
Note that sequence names in the assembly file were not the same as those in the GFF3 file. So we manually modified sequence names in the assembly file and save it in another filename `TAIR10_chr_all.fas`.
```
wdlin@comp02:~/testm$ grep ">" TAIR10_chr_all.fas
>Chr1
>Chr2
>Chr3
>Chr4
>Chr5
>ChrM
>ChrC
```

### Extract transcriptome coordinates from the genome annotation

For convenience, all above files were moved into a `DB` folder`. Our next step was to observe the organized *feature structure* inside the GFF3 file and extract genomic coordinates of the database transcriptome.

```
wdlin@HPC3:/RAID3/Projects/20221221_Schmidt/20221223_T1_T3/testDB$ java -classpath /home/wdlin/Project1/rackJ/rackj.jar misc.GffTree
GFF filename (-I) not assigned
wdlin@HPC3:/RAID3/Projects/20221221_Schmidt/20221223_T1_T3/testDB$ java -classpath /home/wdlin/Project1/rackJ/rackj.jar misc.GffTree -I Araport11_GFF3_genes_transposons.Jun2016.gff
ID attribute (-idAttr) not assigned, using default: ID
parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
program: GffTree
input GFF file (-I): Araport11_GFF3_genes_transposons.Jun2016.gff
ID attribute (-idAttr): ID
parent attribute list (-parentAttr): [Parent, Derives_from]

wdlin@HPC3:/RAID3/Projects/20221221_Schmidt/20221223_T1_T3/testDB$ cat Araport11_GFF3_genes_transposons.Jun2016.gff.features
GffRoot
  gene*
    mRNA*
      five_prime_UTR*
      exon*
      CDS*
      three_prime_UTR*
      protein*
    lnc_RNA*
      exon*
    antisense_lncRNA*
      exon*
    miRNA_primary_transcript*
      miRNA*
    transcript_region*
      exon*
    tRNA*
      exon*
    antisense_RNA*
      exon*
    snoRNA*
      exon*
    ncRNA*
      exon*
    snRNA*
      exon*
    uORF*
    rRNA*
      exon*
  transposable_element*
    transposon_fragment*
  pseudogene*
    pseudogenic_transcript*
      pseudogenic_exon*
    pseudogenic_tRNA*
      pseudogenic_exon*
  transposable_element_gene*
    mRNA*
      exon*
```