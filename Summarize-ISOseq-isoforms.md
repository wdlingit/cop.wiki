This page describes programs and terminologies applied in the paper _An improved repertoire of splicing variants and their potential roles in Arabidopsis photomorphogenic development_ (PMID: 35139889). The programs and scripts applied are aimed to:

1. compare isoforms detected in ISOseq reads against database gene models and report alternative splicing events in reads
1. summarize detected existing and novel isoforms for comparing samples in terms of expressed isoforms

### The terminology

In order to identify isoforms, a system of noting a read alignment against a gene model was invented: square brackets (`[]`) were used to represent exons and parentheses (`()`) were used to represent alignment blocks of a read. For example, `(-6[1])-([2])-([3]+19)` is representing that the alignment is agreeing intron junctions of the gene model composed of three exons, i.e., `[1]`, `[2]`, and `[3]`, and 6bp shrinking (19bp extension) at the 5' (3') end. For another example, `(-6[1]=[2])-(+3[3]+19)` is representing that the first intron was retained and the second donor was altered with 3bp extension. With this noting system, two alignments were considered belonging to the same isoform if (i) they were mapped to the same gene model, and (ii) their alignment representing strings were exactly the same except the two numbers that the 5' and 3' ends. 

### Getting representative gene models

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

So it is confirmed that `merged.gff` contains correct gene-mRNA relationships so that they have parent-child relationship in the feature hierarchy tree.

For some genome annotation database, there is no suggestion of representative gene modes for multi-model genes. In this case, it is reasonable to take longest gene models as representative.

```
ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/Tools/rackJ/rackj.jar misc.ModelCGFF -GFF3 merged.gff -GRE gene mRNA exon:CDS:five_prime_UTR:three_prime_UTR -O rice.test
ID attribute (-idAttr) not assigned, using default: ID
parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
program: ModelCGFF
GFF3 filename (-GFF3): merged.gff
ID attribute (-idAttr): ID
parent attribute list (-parentAttr)): [Parent, Derives_from]
gene-rna-exon feature triples (-GRE): [[gene, mRNA, exon:CDS:five_prime_UTR:three_prime_UTR]]
intron preserving merged model (-IP)): false
representative list (-rep): null
output prefix (-O): rice.test
```

In so doing, we will have a file named `rice.test.model` that contains exon coordinates and gene IDs for all gene models.

```
ubuntu@ubuntu20:~$ cat rice.test.model | head
>Os01t0100100-01        chr01   2983    10815   +       Os01g0100100
2983    3268
3354    3616
4357    4455
5457    5560
7136    7944
8028    8150
8232    8320
8408    8608
9210    9615
```

So the following perl one-liner helps us to find the longest gene model for each gene.

```
ubuntu@ubuntu20:~$ cat rice.test.model | perl -ne 'chomp; @t=split; if(/^>(\S+)/){ $mID=$1; $gmHash{$t[-1]}{$mID}=1; }else{ $lenHash{$mID}+=($t[1]-$t[0]+1) } if(eof){ for $g (sort keys %gmHash){ @m=keys %{$gmHash{$g}}; @m=sort {$lenHash{$b}<=>$lenHash{$a}} @m; print "$g\t$m[0]\n"; } }' > rice.test.repMap
```

And we run the same java program `misc.ModelCGFF` again, but with the representative information.

```
ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/Tools/rackJ/rackj.jar misc.ModelCGFF -GFF3 merged.gff -GRE gene mRNA exon:CDS:five_prime_UTR:three_prime_UTR -O rice.RAP -rep rice.test.repMap
ID attribute (-idAttr) not assigned, using default: ID
parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
program: ModelCGFF
GFF3 filename (-GFF3): merged.gff
ID attribute (-idAttr): ID
parent attribute list (-parentAttr)): [Parent, Derives_from]
gene-rna-exon feature triples (-GRE): [[gene, mRNA, exon:CDS:five_prime_UTR:three_prime_UTR]]
intron preserving merged model (-IP)): false
representative list (-rep): rice.test.repMap
output prefix (-O): rice.RAP
```

In so doing, we will have a `rice.RAP.hybridCgff`. This file would contain the following information for each gene:
1. exon coordinates of the representative model
2. exon coordinates of non-representative models that are not overlapping the representative
3. representative exons numbered 1, 2, ... in gene orientation
4. non-representative exons numbered as x^y for y-th additional exon behind x-th representative exon

```
>Os01t0103600-01        chr01   186250  190904  -
186250  186771  3^1
187345  189715  3
189841  189990  2
190087  190904  1
>Os01t0103650-00        chr01   187545  188586  +
187545  188020  1
188060  188385  2
188455  188586  3
```

In other words, in some sense, `rice.RAP.hybridCgff` contains all exon coordinates of all genes in the database. This file will will not be used in the following commands but it can help us to understand the coordinates.

### Compute AS/isoform information of long reads

All alternative splicing (AS) events were identified based on TAIR10 representative gene models plus additional exons from non-representative gene models. Introns fully subsumed by the neighbor exons were labeled as intron retained (IR) events. Overlapping exons that differed at their splice junctions were considered as alternative splicing donor or acceptor change events (AltD or AltA), respectively. Exons absent in its representative isoform were considered as exon skipping (ES) events. Finally, splicing events within the representative exon or intron were labeled as cryptic intron (CI) or cryptic exon (CE) events.

(not finished)