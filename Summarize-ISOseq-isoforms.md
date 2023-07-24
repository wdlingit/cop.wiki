This page describes programs and terminologies applied in the paper _An improved repertoire of splicing variants and their potential roles in Arabidopsis photomorphogenic development_ (PMID: 35139889). The programs and scripts applied are aimed to:

1. compare isoforms detected in ISOseq reads against database gene models and report alternative splicing events in reads
1. summarize detected existing and novel isoforms for comparing samples in terms of expressed isoforms

### The terminology

In order to identify isoforms, a system of noting a read alignment against a gene model was invented: square brackets were used to represent exons and parentheses were used to represent alignment blocks of a read. For example, `(-6[1])-([2])-([3]+19)` is representing that the alignment is agreeing intron junctions of the gene model composed of three exons, i.e., `[1]`, `[2]`, and `[3]`, and 6bp shrinking (19bp extension) at the 5' (3') end. For another example, `(-6[1]=[2])-(+3[3]+19)` is representing that the first intron was retained and the second donor was altered with 3bp extension. With this noting system, two alignments were considered belonging to the same isoform if (i) they were mapped to the same gene model, and (ii) their alignment representing strings were exactly the same except the two numbers that the 5' and 3' ends. 

### Getting representative gene model

The above described terminology would be consistent if a representative gene model is selected exactly for one gene locus. In so doing, long reads aligning to the same gene would be noted relative to the same reference. Accordingly, computing representative gene models for gene locus is an important task.

In this example, we start with genome annotation GFF3 file of IRGSP-1.0 from the RAP database. Note that their GFF3 files were separated for gene and non-gene (mRNA, exon, ... etc) records. We will have to merge them and make some _correction_. The merge and correction steps should be non-necessary if dealing with an all-in-one GFF3 file.

```
ubuntu@ubuntu20:~$ wget https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/IRGSP-1.0_representative_2023-03-15.tar.gz
ubuntu@ubuntu20:~$ wget https://rapdb.dna.affrc.go.jp/download/archive/irgsp1/IRGSP-1.0_predicted_2023-03-15.tar.gz

ubuntu@ubuntu20:~$ tar -zxvf IRGSP-1.0_representative_2023-03-15.tar.gz
IRGSP-1.0_representative/
IRGSP-1.0_representative/locus.gff
IRGSP-1.0_representative/transcripts.gff
IRGSP-1.0_representative/transcripts_exon.gff

ubuntu@ubuntu20:~$ tar -zxvf IRGSP-1.0_predicted_2023-03-15.tar.gz
IRGSP-1.0_predicted/
IRGSP-1.0_predicted/locus.gff
IRGSP-1.0_predicted/transcripts.gff
IRGSP-1.0_predicted/transcripts_exon.gff
```

By some simple observation, it was noticed that `IRGSP-1.0_predicted` is containing predicted genome annotation of genes much fewer than those in `IRGSP-1.0_representative`. As we decide to include genome annotation from the two directories, we also noticed that `locus.gff` contains only `gene` records and `transcripts.gff` contains features like `mRNA`, `five_prime_UTR`, `three_prime_UTR`, and `CDS`. As there is no connections between `mRNA` and `gene` records in the two files, we will have to take care about this when merging all the files.

```
ubuntu@ubuntu20:~$ cat IRGSP-1.0_representative/transcripts.gff | perl -ne 'chomp; @t=split(/\t/); $t[8].=";"; $t[8]=~s/Locus_id=/Parent=/; print join("\t",@t)."\n"' > merged.gff
ubuntu@ubuntu20:~$ cat IRGSP-1.0_predicted/transcripts.gff | perl -ne 'chomp; @t=split(/\t/); $t[8].=";"; $t[8]=~s/Locus_id=/Parent=/; print join("\t",@t)."\n"' >> merged.gff
ubuntu@ubuntu20:~$ cat IRGSP-1.0_representative/locus.gff IRGSP-1.0_predicted/locus.gff >> merged.gff
```

The perl one-liner in the first two lines are for replacing attributes `Locus_id` of `mRNA` records (in the source gff files) into `Parent` attributes so that `mRNA` would have a `Parent` as some `gene`.

Next, do some feature hierarchy check using the rackj toolkit. Refer the [environment setting](General-setup) if needed.

```
ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/Tools/rackJ/rackj.jar misc.GffTree -I merged.gff
ID attribute (-idAttr) not assigned, using default: ID
parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
program: GffTree
input GFF file (-I): merged.gff
ID attribute (-idAttr): ID
parent attribute list (-parentAttr): [Parent, Derives_from]

ubuntu@ubuntu20:~$ cat merged.gff.features
GffRoot
  gene*
    mRNA*
      five_prime_UTR
      CDS
      three_prime_UTR
      exon
```

It is confirmed that `merged.gff` contains correct gene-mRNA relationships so that they have parent-child relationship in the tree.

All alternative splicing (AS) events were identified based on TAIR10 representative gene models plus additional exons from non-representative gene models. Introns fully subsumed by the neighbor exons were labeled as intron retained (IR) events. Overlapping exons that differed at their splice junctions were considered as alternative splicing donor or acceptor change events (AltD or AltA), respectively. Exons absent in its representative isoform were considered as exon skipping (ES) events. Finally, splicing events within the representative exon or intron were labeled as cryptic intron (CI) or cryptic exon (CE) events.

(not finished)