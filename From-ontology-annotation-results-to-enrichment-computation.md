Based on a whole genome functional annotation table, it would be great to extract ontological information into files in [GMT](https://docs.gsea-msigdb.org/#GSEA/Data_Formats/#gmt-gene-matrix-transposed-file-format-gmt) for [GSEA](https://www.gsea-msigdb.org/gsea/). This would be helpful for doing downstream analysis like GSEA or ontology enrichment.

### From functional annotation tables to gene-ontologyID entries

Assuming that we have a table made by using [Trinotate](https://github.com/Trinotate/Trinotate/wiki) that is with many columns of different kinds of annotation.

```
ubuntu@ubuntu20:~$ head -1 myTrinotate.tsv | perl -ne 'chomp; @t=split(/\t/); for($i=0;$i<@t;$i++){ print "$i\t$t[$i]\n" }'
0       #gene_id
1       transcript_id
2       sprot_Top_BLASTX_hit
3       infernal
4       prot_id
5       prot_coords
6       sprot_Top_BLASTP_hit
7       Pfam
8       SignalP
9       TmHMM
10      eggnog
11      Kegg
12      gene_ontology_BLASTX
13      gene_ontology_BLASTP
14      gene_ontology_Pfam
15      EggNM.seed_ortholog
16      EggNM.evalue
17      EggNM.score
18      EggNM.eggNOG_OGs
19      EggNM.max_annot_lvl
20      EggNM.COG_category
21      EggNM.Description
22      EggNM.Preferred_name
23      EggNM.GOs
24      EggNM.EC
25      EggNM.KEGG_ko
26      EggNM.KEGG_Pathway
27      EggNM.KEGG_Module
28      EggNM.KEGG_Reaction
29      EggNM.KEGG_rclass
30      EggNM.BRITE
31      EggNM.KEGG_TC
32      EggNM.CAZy
33      EggNM.BiGG_Reaction
34      EggNM.PFAMs
35      transcript
36      peptide
```

Suppose that we would like to extract GO annotations (columns 12,13,14 and 23) and KEGG Pathway/Module annotations (columns 26 & 27) for further use. The first thing to do is to extract them into a list of gene-ontologyID entries. For the GO part, we did the following.

```
ubuntu@ubuntu20:~$ cat myTrinotate.tsv | perl -ne 'chomp; @t=split(/\t/); print "$t[0]\t".join("\t",@t[12..14,23])."\n"' | perl -ne 'chomp; @t=split(/\t/); $id=shift @t; for $x (@t){ while($x=~/(GO:\d{7})/g){ print "$id\t$1\n" } }' > myGO.txt

ubuntu@ubuntu20:~$ head myGO.txt
Dongsha4_18805  GO:0016779
Dongsha4_18770  GO:0003677
Dongsha4_18770  GO:0006310
Dongsha4_18770  GO:0015074
Dongsha4_18750  GO:0005524
Dongsha4_18750  GO:0003677
Dongsha4_18750  GO:0009035
Dongsha4_18750  GO:0009307
Dongsha4_18750  GO:0005524
Dongsha4_18750  GO:0003677

ubuntu@ubuntu20:~$ cat myGO.txt | perl -ne '@t=split; $hash{$t[0]}=1; if(eof){ $cnt=keys %hash; print "$cnt\n" }'
2277
```

The first command is composed of two piped perl one-liners. The first one-liner `perl -ne 'chomp; @t=split(/\t/); print "$t[0]\t".join("\t",@t[12..14,23])."\n"'` is to extract gene IDs and corresponding GO informations into lines. The second one-liner is to take the first token from every line as the gene ID and extract every GOIDs from rest tokens and print gene ID-GOID entries. The last perl one-liner showed that 2277 genes were associated with at least one GO terms.

For the KEGG part, we did the following.
```
ubuntu@ubuntu20:~$ cat myTrinotate.tsv | perl -ne 'next if $.==1; chomp; @t=split(/\t/); print "$t[0]\t$t[26]\n" if $t[26] ne "."' | perl -ne 'chomp; @t=split(/\t/); @s=split(/,/,$t[1]); for $x (@s){ print "$t[0]\t$x\n" if $x=~/^map/ }' > myKO.txt

ubuntu@ubuntu20:~$ cat myTrinotate.tsv | perl -ne 'next if $.==1; chomp; @t=split(/\t/); print "$t[0]\t$t[27]\n" if $t[27] ne "."' | perl -ne 'chomp; @t=split(/\t/); @s=split(/,/,$t[1]); for $x (@s){ print "$t[0]\t$x\n" }' >> myKO.txt

ubuntu@ubuntu20:~$ head myKO.txt
Dongsha4_18635  map00230
Dongsha4_18635  map00240
Dongsha4_18635  map01100
Dongsha4_18635  map03030
Dongsha4_18635  map03410
Dongsha4_18635  map03420
Dongsha4_18635  map03440
Dongsha4_18705  map00230
Dongsha4_18705  map00240
Dongsha4_18705  map01100

ubuntu@ubuntu20:~$ cat myKO.txt | perl -ne '@t=split; $hash{$t[0]}=1; if(eof){ $cnt=keys %hash; print "$cnt\n" }'
1106
```

The first command is to skip the first line and extract column 27 as avoiding no data (`.`). KEGG IDs in this column that started with `k` were found to be duplicated with those started with `map` so only those entries with mapXXXX were outputted (`if $x=~/^map/`). The second command is to skip the first line and extract column 28 as avoiding no data (`.`). Note that the output was appended (`>>`) to the previous output file.

### Transferring the gene-GOID entries into a GOBU tree

(You may consider this part as a self-advertisement)

As we mentioned to transfer information into GMT format, we are not going to do this for the GO part because I would like to honor the _true path rule_ (geneX is associated with GO_A AND GO_A `is_a` child of GO_B => geneX is associated with GO_B). To do that, we build a GOBU tree and do corresponding GO computation using [GOBU](https://gobu.sourceforge.io/).

Download the software and extract it.
```
ubuntu@ubuntu20:~$ wget https://downloads.sourceforge.net/project/gobu/20230301/gobu20230301.zip

ubuntu@ubuntu20:~$ unzip gobu20230301.zip
```

The first step to build the GOBU tree is to build a _backbone_ (myTree) and prepare _leaves_ (myGO) for attaching them to the backbone.
```
ubuntu@ubuntu20:~$ cat myTrinotate.tsv | perl -ne 'next if $.==1; @t=split; print "reference\tRP:$t[0]\n"' > myTree.0.m

ubuntu@ubuntu20:~$ cat myGO.txt | perl -ne 'chomp; @t=split(/\t/); print "RP:$t[0]\t$t[1]\n"' > myGO.m
```

The GOBU java commands need to be run in the install(extracted) directory. The first command is to transfer the tab-delimited file (`myTree.0.m`) into a tree file.
```
ubuntu@ubuntu20:~$ cd gobu/

ubuntu@ubuntu20:~/gobu$ java -classpath gobu.jar bio301.goutil.gobu.data.TreeFileMaker -I ../myTree.0.m -O ../myTree.0.tree -OBO data/gene_ontology.1_2.obo
program: TreeFileMaker
input filename (-I): ../myTree.0.m
output filename (-O): ../myTree.0.tree
OBO filename (-OBO): data/gene_ontology.1_2.obo
```

The second command is to attach the GO annotation leaves to the tree.
```
ubuntu@ubuntu20:~/gobu$ java -classpath gobu.jar bio301.goutil.gobu.data.AddAnnotation -I ../myTree.0.tree -S ../myGO.m -O ../myTree.1.tree -OBO data/gene_ontology.1_2.obo
program: AddAnnotation
input filename (-I): ../myTree.0.tree
subtree filename (-S): ../myGO.m
output filename (-O): ../myTree.1.tree
OBO filename (-OBO): data/gene_ontology.1_2.obo
coverage check (-C): false
```

This last step is optional. This is to sort the GO annotation items in user data to follow their actual order in the GO hierarchy. Sorting them would make it rather comfortable when browsing the GOBU tree in the GOBU program. The program would report GOIDs (in numbers) that were not found in the GO OBO file. This would be due to the inconsistency between the annotation database and the GO vocabulary database. As we have 36198 GO associations in this case, the number of missing GOIDs is relatively small and acceptable.
```
ubuntu@ubuntu20:~/gobu$ java -classpath gobu.jar bio301.goutil.gobu.data.TreeSorter -I ../myTree.1.tree -O ../myTree.sorted.tree -OBO data/gene_ontology.1_2.obo
program: TreeSorter
input filename (-I): ../myTree.1.tree
output filename (-O): ../myTree.sorted.tree
OBO filename (-OBO): data/gene_ontology.1_2.obo

55114 not in GO tree, its parent: Dongsha4_00040
5623 not in GO tree, its parent: Dongsha4_00310
18065 not in GO tree, its parent: Dongsha4_01190
6732 not in GO tree, its parent: Dongsha4_01385
5451 not in GO tree, its parent: Dongsha4_01470
8144 not in GO tree, its parent: Dongsha4_01820
48037 not in GO tree, its parent: Dongsha4_02080
51186 not in GO tree, its parent: Dongsha4_04510
44421 not in GO tree, its parent: Dongsha4_06450
44425 not in GO tree, its parent: Dongsha4_07000
70035 not in GO tree, its parent: Dongsha4_07020
51181 not in GO tree, its parent: Dongsha4_07045
51704 not in GO tree, its parent: Dongsha4_09560
453 not in GO tree, its parent: Dongsha4_14320
```

### Transferring the gene-KEGG ID entries into a GMT file

Recall that there is a description field in the [GMT](https://docs.gsea-msigdb.org/#GSEA/Data_Formats/#gmt-gene-matrix-transposed-file-format-gmt) format and we got only KEGG IDs in file `myKO.txt`. We applied the KEGG REST API for getting names of KEGG IDs.

```
ubuntu@ubuntu20:~$ cat myKO.txt | perl -ne 'chomp; @t=split; $hash{$t[1]}=1; if(eof){ for $x (sort keys %hash){ print "$x\n"} }' | perl -ne 'chomp; $restURL="https://rest.kegg.jp/get/$_"; $cmd="wget -q -O /dev/stdout $restURL"; $msg=`$cmd`; $name=""; if($msg=~/^NAME\s+(.+)$/m){ $name="$1" } print "$_\t$name\n";' > KO.names
```

The first piped perl one-liner is to output a non-redundant list of KEGG IDs for query because every calling of the KEGG REST API takes a few seconds. The second piped perl one-liner is to use `wget` to access the API and extract `NAME` from the output. In this practice, a number of KEGG IDs were found without API output and they were found not in the database. This might be due to the inconsistency between the annotation database and the KEGG database.

The next command collect gene IDs with the same KEGG IDs into lists, and then output lines of KEGG ID, KEGG NAME, and gene IDs (the [GMT](https://docs.gsea-msigdb.org/#GSEA/Data_Formats/#gmt-gene-matrix-transposed-file-format-gmt) format).
```
ubuntu@ubuntu20:~$ cat myKO.txt | perl -ne 'if($.==1){ open(FILE,"<KO.names"); while($line=<FILE>){ chomp $line; @s=split(/\t/,$line); $defHash{$s[0]}=$s[1]; } close FILE } chomp; @t=split(/\t/); $hash{$t[1]}{$t[0]}=1; if(eof){ for $set (sort keys %hash){ @arr=keys %{$hash{$set}}; print "$set\t$defHash{$set}\t".join("\t",@arr)."\n" if length($defHash{$set})>0 } }' > KO.gmt
```

This file can be used as a database file for [GSEA](https://www.gsea-msigdb.org/gsea/).

(not finished)
