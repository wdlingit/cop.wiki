This document describes my process of handling TAIR12 GFF3 file at date 20260910. Refer the [environment setting](General-setup) if needed.

```
$ date
Thu Sep 10 11:32:23 CST 2026

$ ls -l
total 80523
-rwxrwxrwx 1 ubuntu ubuntu 16465862 Sep 10 14:29 Araport11_GFF3_genes_transposons.20250813.gff.gz
-rwxrwxrwx 1 ubuntu ubuntu 39229219 Sep 10 14:29 Col-CC_v2_genome.fasta.gz
-rwxrwxrwx 1 ubuntu ubuntu 37482399 Jun 17  2023 GCF_000001735.4_TAIR10.1_genomic.fna.gz
-rwxrwxrwx 1 ubuntu ubuntu   156517 Sep 10 14:32 TAIR10_chrC.fas
-rwxrwxrwx 1 ubuntu ubuntu   371653 Sep 10 14:32 TAIR10_chrM.fas
-rwxrwxrwx 1 ubuntu ubuntu 11093467 Sep 10 14:29 TAIR12_1Feb26.gff3.gz
```

File descriptions:
1. Col-CC_v2_genome.fasta.gz: TAIR12 genome assembly, contains Chr1~5
2. TAIR12_1Feb26.gff3.gz: TAIR12 genome annotation
3. Araport11_GFF3_genes_transposons.20250813.gff.gz: Newest Araport11 genome annotation in the TAIR dabase
4. GCF_000001735.4_TAIR10.1_genomic.fna.gz: One possible source for ChrC and ChrM, from [NCBI TAIR10.1](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001735.4/)
5. TAIR10_chrC.fas and TAIR10_chrM.fas: Another possible source for ChrC and ChrM, from [TAIR](https://www.arabidopsis.org/download/list?dir=Sequences%2FAssemblies%2FTAIR10)

Quote from [README_whole_chromosomes.txt](https://www.arabidopsis.org/download/file?path=Sequences%2FAssemblies%2FREADME_whole_chromosomes.txt) in TAIR.
```
--- Organellar chromosomes (used by TAIR12, unchanged) ---

TAIR12 did not re-assemble or re-curate the chloroplast or mitochondrial genomes.
They remain the TAIR10 sequences, in TAIR10/:

  TAIR10/TAIR10_chrC.fas   (chloroplast)
  TAIR10/TAIR10_chrM.fas   (mitochondria)
```

Quote from [README of TAIR12](https://www.arabidopsis.org/download/file?path=Genes%2FTAIR12_genome_release%2FREADME.md).
```
Mitochondrial and chloroplast genomes were not updated or re-curated in TAIR12-- their gene models remain identical to those in Araport11.
```

### Initial parse of GFF3

Some preprocessing of adding ChrC and ChrM.
```
# extract ChrC ChrM part from Araport11 genome annotation
$ cat Araport11_GFF3_genes_transposons.20250813.gff | perl -ne 'print if /^ChrC/ || /^ChrM/' > Araport11_GFF3.chrCchrM.gff

# put Chr1~5/C/M genome annotation together into file TAIR12_1Feb26.ChrC_ChrM.gff3
$ cp TAIR12_1Feb26.gff3 TAIR12_1Feb26.ChrC_ChrM.gff3
$ cat Araport11_GFF3.chrCchrM.gff >> TAIR12_1Feb26.ChrC_ChrM.gff3
```

It was found that some CDS records are sharing the same IDs. The following command was applied to removing those ID's.
```
$ cat TAIR12_1Feb26.ChrC_ChrM.gff3 | perl -ne 'if(/^#/){ print }else{ chomp; @t=split(/\t/); if($t[2] eq "CDS"){ $t[8]=~s/ID=.+?;// } print join("\t",@t)."\n"; }' > TAIR12_1Feb26.ChrC_ChrM.fixed.gff
```

It was also found that two tRNA's got no exon records, and they were manually added.
```
$ diff TAIR12_1Feb26.ChrC_ChrM.fixed.gff TAIR12_1Feb26.ChrC_ChrM.fixed1.gff
797357a797358
> ChrM  Araport11       exon    149673  149743  .       +       .       Parent=ATMG00030.1;
797456a797458
> ChrM  Araport11       exon    250307  250380  .       +       .       Parent=ATMG00460.1;
```

Applied `misc.GffTree` to check and parse the GFF3 file.
```
$ java misc.GffTree -I TAIR12_1Feb26.ChrC_ChrM.fixed1.gff
ID attribute (-idAttr) not assigned, using default: ID
parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
program: GffTree
input GFF file (-I): TAIR12_1Feb26.ChrC_ChrM.fixed1.gff
ID attribute (-idAttr): ID
parent attribute list (-parentAttr): [Parent, Derives_from]

# feature structure inside the GFF3 file
wdlin@comp01:/RAID2/R418/20260831_Grillet/DB/tair12_ex$ cat TAIR12_1Feb26.ChrC_ChrM.fixed1.gff.features
GffRoot
  repeat_region*
    repeat_region*
    mobile_element*
  gene*
    mRNA*
      exon
      CDS
      misc_feature*
      protein*
    ncRNA*
      exon
    tRNA*
      exon
    transcript*
      exon
      misc_feature*
    miRNA_primary_transcript*
      exon
    gene*
      ncRNA*
        exon
    rRNA*
      exon
    precursor_RNA*
    misc_feature*
    misc_RNA*
      exon
    uORF*
    exon
  mobile_element*
    mobile_element*
    repeat_region*
  pseudogene*
    transcript*
      exon
      misc_feature*
    misc_RNA*
      exon
    misc_feature*
    pseudogenic_tRNA*
      pseudogenic_exon*
```

### Second-level feature extraction

Since there are gene records that might be mRNA, rRNA, ncRNA... etc (at second level of the feature tree). It is desirable to classify gene categories following the info inside the GFF3 file. Firstly, second-level features were listed in `second.features`.
```
$ cat second.features
mRNA
ncRNA
tRNA
transcript
miRNA_primary_transcript
rRNA
misc_RNA
transcript
misc_RNA
pseudogenic_tRNA
```

However, some features like `misc_RNA` and `transcript` may not be desirable name of categories because they belong to first-level features `gene` and `pseudogene` at the same time. So for `misc_RNA` and `transcript` records actually under `pseudogene`, `pseudogene` should be the appropriate category name. Accordingly, the category assienment process should take features of parents into consideration.


```
$ cat TAIR12_1Feb26.ChrC_ChrM.fixed1.gff | perl -ne '
	if($.==1){ 
		open(FILE,"<second.features"); 
		while($line=<FILE>){ 
			chomp $line; 
			$hash{$line}=1 
		} 
		close FILE 
	} 
	
	chomp; 
	@t=split(/\t/); 
	$t[8].=";"; 
	if($t[8]=~/ID=(.+?);/){ 
		$feature0{$1}=$t[2]; 
	} 
	if(exists $hash{$t[2]}){ 
		$t[8]=~/Parent=(.+?);/ || $t[8]=~/Derives_from=(.+?);/; 
		$feature{$1}{$t[2]}=1 
	} 
	
	if(eof STDIN){ 
		print "geneID\tfeature\n"; 
		for $k (sort keys %feature){ 
			$feature{$k}{$feature0{$k}}=1 if exists $feature0{$k}; 
			@features=sort keys %{$feature{$k}}; 
			print "$k\t@features\n"
		} 
	}
' | perl -ne '
	chomp; 
	@t=split; 
	$id=shift @t; 
	if($t[0] eq "gene"){ shift @t } 
	if(($t[0] eq "pseudogene") && ($t[1] eq "transcript")){ pop @t } 
	if(($t[0] eq "pseudogene") && @t>1){ shift @t } 
	if(($t[0] eq "misc_RNA") && @t>1){ shift @t } 
	if(($t[0] eq "miRNA_primary_transcript") && @t>1){ pop @t } 
	
	print "$id\t@t\n"
' > gene.features
```

Some further checking showed that a set of genes were assigned with mRNA children and uORF children, and no genes was assigned with only uORF children. Considering that assigning a gene as mRNA gene would be rather meaningful than uORF gene. uORF was removed from `second.features`. Also, transposable_element_gene records have mRNA children and we want them keep being classified as transposable_element_gene.

	ubuntu@ubuntu20:~$ cat Araport11_GFF3_genes_transposons.fixed.gff | perl -ne 'if($.==1){ open(FILE,"<second.features"); while($line=<FILE>){ chomp $line; $hash{$line}=1 } close FILE; } chomp; @t=split(/\t/); if(exists $hash{$t[2]}){ $t[8].=";"; $t[8]=~/Parent=(.+?);/ || $t[8]=~/Derives_from=(.+?);/; $feature{$1}{$t[2]}=1 } if($t[2] eq "transposable_element_gene"){ $t[8].=";"; $t[8]=~/ID=(.+?);/; $teHash{$1}=1 } if(eof){ for $k (sort keys %feature){ @features=keys %{$feature{$k}}; if(exists $teHash{$k}){ print "$k\ttransposable_element_gene\n" }else{ print "$k\t@features\n" } } }' > gene.features

### Interval extraction

Applied `misc.ModelCGFF` for interval coordinate extraction. Note that the `-GRE` triple for miRNA_primary_transcript is `-GRE gene miRNA_primary_transcript miRNA_primary_transcript`.

	ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/Tools/rackJ/rackj.jar misc.ModelCGFF -GFF3 Araport11_GFF3_genes_transposons.fixed.gff -GRE gene mRNA:tRNA:antisense_lncRNA:snoRNA:lnc_RNA:antisense_RNA:transcript_region:snRNA:ncRNA:rRNA five_prime_UTR:exon:CDS:three_prime_UTR -GRE gene miRNA_primary_transcript miRNA_primary_transcript -GRE pseudogene pseudogenic_transcript:pseudogenic_tRNA pseudogenic_exon -GRE transposable_element_gene mRNA exon -O Araport11 -IP true
	ID attribute (-idAttr) not assigned, using default: ID
	parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
	program: ModelCGFF
	GFF3 filename (-GFF3): Araport11_GFF3_genes_transposons.fixed.gff
	ID attribute (-idAttr): ID
	parent attribute list (-parentAttr)): [Parent, Derives_from]
	gene-rna-exon feature triples (-GRE): [[gene, mRNA:tRNA:antisense_lncRNA:snoRNA:lnc_RNA:antisense_RNA:transcript_region:snRNA:ncRNA:rRNA, five_prime_UTR:exon:CDS:three_prime_UTR], [gene, miRNA_primary_transcript, miRNA_primary_transcript], [pseudogene, pseudogenic_transcript:pseudogenic_tRNA, pseudogenic_exon], [transposable_element_gene, mRNA, exon]]
	intron preserving merged model (-IP)): true
	representative list (-rep): null
	output prefix (-O): Araport11
	
	ubuntu@ubuntu20:~$ head Araport11.cgff
	>AT1G01010      Chr1    3631    5899    +
	3631    3913
	3996    4276
	4486    4605
	4706    5095
	5174    5326
	5439    5899
	>AT1G01020      Chr1    6788    9130    -
	6788    7069
	7157    7232
	ubuntu@ubuntu20:~$ head Araport11.model
	>AT1G01010.1    Chr1    3631    5899    +       AT1G01010
	3631    3913
	3996    4276
	4486    4605
	4706    5095
	5174    5326
	5439    5899
	>AT1G01020.2    Chr1    6788    8737    -       AT1G01020
	6788    7069
	7157    7450

### Gene info extraction

File `features` lists interested features and their level in the feature tree.

	ubuntu@ubuntu20:~$ cat features
	1       gene
	1       pseudogene
	1       transposable_element_gene
	2       mRNA
	2       lnc_RNA
	2       antisense_lncRNA
	2       miRNA_primary_transcript
	2       transcript_region
	2       tRNA
	2       antisense_RNA
	2       snoRNA
	2       ncRNA
	2       snRNA
	2       rRNA
	2       pseudogenic_transcript
	2       pseudogenic_tRNA

Numbers of attributes associated to level-1 features and level-2 features were observed.

	ubuntu@ubuntu20:~$ cat Araport11_GFF3_genes_transposons.fixed.gff | perl -ne 'if($.==1){ open(FILE,"<features"); while($line=<FILE>){ chomp $line; @s=split(/\s+/,$line); $feature{$s[1]}=$s[0]; } close FILE; } chomp; @t=split(/\t/); if($feature{$t[2]}==1){ $t[8].=";" if $t[8]!~/;$/; $tmpstr=$t[8]; while($tmpstr=~/^([^,;=]+?)=(.+)$/){ $key=$1; $hash{$key}++; $tmpstr=$2; if($tmpstr=~/(.+?);\s*([\S^=]+?=.+)/){ $val=$1; $tmpstr=$2 }else{ ($val)=$tmpstr=~/(.+);/; $tmpstr=""; } } } if(eof){ for $k (sort keys %hash){ print "$k\t$hash{$k}\n" } }'
	Alias   1
	Dbxref  9049
	ID      38089
	Name    38065
	Note    13829
	computational_description       13538
	curator_summary 8059
	description     1069
	exception       1
	full_name       9854
	gbkey   57
	gene    57
	gene_synonym    8
	id2     57
	locus   23699
	locus_type      37927
	nochangenat-description 44
	part    1
	partial 1
	pseudo  3
	start_range     1
	symbol  10135
	ubuntu@ubuntu20:~$ cat Araport11_GFF3_genes_transposons.fixed.gff | perl -ne 'if($.==1){ open(FILE,"<features"); while($line=<FILE>){ chomp $line; @s=split(/\s+/,$line); $feature{$s[1]}=$s[0]; } close FILE; } chomp; @t=split(/\t/); if($feature{$t[2]}==2){ $t[8].=";" if $t[8]!~/;$/; $tmpstr=$t[8]; while($tmpstr=~/^([^,;=]+?)=(.+)$/){ $key=$1; $hash{$key}++; $tmpstr=$2; if($tmpstr=~/(.+?);\s*([\S^=]+?=.+)/){ $val=$1; $tmpstr=$2 }else{ ($val)=$tmpstr=~/(.+);/; $tmpstr=""; } } } if(eof){ for $k (sort keys %hash){ print "$k\t$hash{$k}\n" } }'
	Dbxref  31869
	ID      59672
	NEWNote 3
	Name    59666
	Note    59652
	Parent  59672
	UniProt 1
	computational_description       59146
	conf_class      34463
	conf_rating     34148
	curator_summary 59392
	description     6
	exception       2
	full_name       17956
	gbkey   54
	gene    12710
	gene_synonym    6
	id2     54
	index   4901
	locus_type      29
	parent2 25
	part    1
	partial 1
	product 25
	start_range     1
	symbol  59360

For this time, it was decided to extract attributes from level-2 features.

	ubuntu@ubuntu20:~$ cat Araport11_GFF3_genes_transposons.fixed.gff | perl -ne 'if($.==1){ open(FILE,"<features"); while($line=<FILE>){ chomp $line; @s=split(/\s+/,$line); $feature{$s[1]}=$s[0]; } close FILE; } chomp; @t=split(/\t/); if($feature{$t[2]}==2){ $t[8].=";" if $t[8]!~/;$/; ($id)=$t[8]=~/ID=(.+?);/; $tmpstr=$t[8]; while($tmpstr=~/^([^,;=]+?)=(.+)$/){ $key=$1; $tmpstr=$2; if($tmpstr=~/(.+?);\s*([\S^=]+?=.+)/){ $val=$1; $tmpstr=$2 }else{ ($val)=$tmpstr=~/(.+);/; } $hash{$id}{$key}=$val; } } if(eof STDIN){ print "#transcript\tNote\tcomputational_description\tcurator_summary\n"; for $id (sort keys %hash){ print "$id"; for $k ("Note","computational_description","curator_summary"){ if(exists $hash{$id}{$k}){ print "\t$hash{$id}{$k}" } else{ print "\t" } } print "\n" } }' > Araport11.description.txt

The following process is the my current best practice to fix unprocessable text. Firstly, visually confirm the following code decodes those encoded text, as there might be some unprocessable spots.

	ubuntu@ubuntu20:~$ cat Araport11.description.txt | perl -ne 'print if /\%/' | perl -MHTML::Entities -Xne 'while(/(\S+\s+)/g){ $x=$1; $x=~s/%([0-9A-Fa-f]{2})/chr(hex($1))/eg; print decode_entities($x) }' | less

Some of them really cannot be processed by the above code. The following perl one-liner identified them (by `/[^[:ascii:]]/`) and some manual operations were involved. You might have to use a text editor that can edit in hex mode.

	ubuntu@ubuntu20:~$ cp Araport11.description.txt Araport11.description.fix0.txt

	ubuntu@ubuntu20:~$ cat Araport11.description.fix0.txt | perl -MHTML::Entities -Xne 'while(/(\S+\s+)/g){ $x=$1; $x=~s/%([0-9A-Fa-f]{2})/chr(hex($1))/eg; print decode_entities($x) }' | perl -ne 'print if /[^[:ascii:]]/' | less

After manual corrections on `Araport11.description.fix0.txt`, the following perl one-liner was applied to get a final version.

	ubuntu@ubuntu20:~$ cat Araport11.description.fix0.txt | perl -MHTML::Entities -Xne 'while(/(\S+\s+)/g){ $x=$1; $x=~s/%([0-9A-Fa-f]{2})/chr(hex($1))/eg; print decode_entities($x) }' > Araport11.description.fix1.txt
