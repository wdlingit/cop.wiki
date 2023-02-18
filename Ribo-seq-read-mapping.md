
### Environment setting

	ubuntu@ubuntu20:~$ mkdir Tools
	ubuntu@ubuntu20:~$ cd Tools/

(download rackJ)

	ubuntu@ubuntu20:~/Tools$ wget https://downloads.sourceforge.net/project/rackj/0.99a/rackJ.tar.gz
	ubuntu@ubuntu20:~/Tools$ tar -zxvf rackJ.tar.gz

(related package, picard)

	ubuntu@ubuntu20:~/Tools$ wget https://downloads.sourceforge.net/project/picard/sam-jdk/1.89/sam-1.89.jar

(install R for ubuntu, steps from R offical website)

	ubuntu@ubuntu20:~/Tools$ sudo apt update -qq
	ubuntu@ubuntu20:~/Tools$ sudo apt install --no-install-recommends software-properties-common dirmngr
	ubuntu@ubuntu20:~/Tools$ wget -qO- https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc | sudo tee -a /etc/apt/trusted.gpg.d/cran_ubuntu_key.asc
	ubuntu@ubuntu20:~/Tools$ sudo add-apt-repository "deb https://cloud.r-project.org/bin/linux/ubuntu $(lsb_release -cs)-cran40/"
	ubuntu@ubuntu20:~/Tools$ sudo apt install --no-install-recommends r-base

(install bioperl, necessary perl libraries, make, and java compiler)

	ubuntu@ubuntu20:~/Tools$ sudo apt install bioperl make openjdk-11-jdk-headless
	ubuntu@ubuntu20:~/Tools$ sudo cpan Statistics::Distributions
	ubuntu@ubuntu20:~/Tools$ sudo cpan Statistics::R

(download & install bowtie2)

	ubuntu@ubuntu20:~/Tools$ sudo apt install unzip
	ubuntu@ubuntu20:~/Tools$ sudo apt install python
	ubuntu@ubuntu20:~/Tools$ wget https://downloads.sourceforge.net/project/bowtie-bio/bowtie2/2.4.4/bowtie2-2.4.4-linux-x86_64.zip
	ubuntu@ubuntu20:~/Tools$ unzip bowtie2-2.4.4-linux-x86_64.zip

(download & install blat)

	ubuntu@ubuntu20:~/Tools$ wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/blat/blat

	ubuntu@ubuntu20:~/Tools$ chmod 755 blat

(set PATH environment)

	ubuntu@ubuntu20:~/Tools$ echo "PATH=\"/home/ubuntu/Tools/rackJ/scripts:\$PATH\"" >> ~/.profile
	ubuntu@ubuntu20:~/Tools$ echo "PATH=\"/home/ubuntu/Tools/bowtie2-2.4.4-linux-x86_64:\$PATH\"" >> ~/.profile
	ubuntu@ubuntu20:~/Tools$ echo "PATH=\"/home/ubuntu/Tools:\$PATH\"" >> ~/.profile
	ubuntu@ubuntu20:~/Tools$ echo "INC=\"/home/ubuntu/Tools/rackJ/scripts/PerlLib\"" >> ~/.profile
	
	ubuntu@ubuntu20:~/Tools$ source ~/.profile

### parse GFF3 annotation file

	ubuntu@ubuntu20:~/DB$ java -classpath /home/ubuntu/rackJ/rackj.jar misc.GffTree -I Araport11_GFF3_genes_transposons.201606.gff
	ID attribute (-idAttr) not assigned, using default: ID
	parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
	program: GffTree
	input GFF file (-I): Araport11_GFF3_genes_transposons.201606.gff
	ID attribute (-idAttr): ID
	parent attribute list (-parentAttr): [Parent, Derives_from]

	ubuntu@ubuntu20:~/DB$ cat Araport11_GFF3_genes_transposons.201606.gff.features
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

(extract coordinates of tRNAs, miRNAs, siRNAs, snoRNAs, snRNAs and rRNAs)

	ubuntu@ubuntu20:~/DB$ java -classpath /home/ubuntu/rackJ/rackj.jar misc.CanonicalGFF -I Araport11_GFF3_genes_transposons.201606.gff -GE tRNA:snoRNA:snRNA:rRNA:miRNA_primary_transcript exon:miRNA_primary_transcript -O filter.cgff
	ID attribute (-idAttr) not assigned, using default: ID
	parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
	program: CanonicalGFF
	input GFF file (-I): Araport11_GFF3_genes_transposons.201606.gff
	output filename (-O): filter.cgff
	gene-exon feature pairs (-GE): [[tRNA:snoRNA:snRNA:rRNA:miRNA_primary_transcript, exon:miRNA_primary_transcript]]
	ID attribute (-idAttr): ID
	parent attribute list (-parentAttr)): [Parent, Derives_from]
	intron preserving (-IP)): false

(generate sequences of filter references for read mapping)

	ubuntu@ubuntu20:~/DB$ SeqGen.pl filter.fasta TAIR10_chr_all.fas filter.cgff

	ubuntu@ubuntu20:~/DB$ bowtie2-build filter.fasta filterBase

	ubuntu@ubuntu20:~$ gzip -dc src/root-ctr-0h-r1.fastq.gz > root-ctr-0h-r1.fastq; Mapping.pl x root-ctr-0h-r1.fastq root-ctr-0h-r1.filter.bam MappingBowtie.pl -target DB/filterBase -p 7 -k 30 --gbar 151 --sensitive -ID 0.95 -SamTmp root-ctr-0h-r1.filter.tmp.sam; rm root-ctr-0h-r1.fastq
	Total query reads: 58082938
	([Bowtie]29946_Query1.fasta) SAM ID filter (0.95) reads: 58082938 -> 26290949
	[bam_sort_core] merging from 15 files and 1 in-memory blocks...
	Total SAM output reads: 26290949

(collect pass reads and retain only 25~50bp long reads)

	ubuntu@ubuntu20:~$ sam2fas.pl root-ctr-0h-r1.filter.tmp.sam root-ctr-0h-r1.pass0.fasta
	(SAM to FASTA) root-ctr-0h-r1.filter.tmp.sam -> root-ctr-0h-r1.pass0.fasta

	ubuntu@ubuntu20:~$ cat root-ctr-0h-r1.pass0.fasta | perl -ne 'chomp; if(/^>/){ $tmp=$_ }elsif(25<=length($_) && length($_)<=50){ print "$tmp\n$_\n" }' > root-ctr-0h-r1.pass1.fasta

(build Araport11 transcriptome database)

	ubuntu@ubuntu20:~/DB$ java -classpath /home/ubuntu/rackJ/rackj.jar misc.CanonicalGFF -I Araport11_GFF3_genes_transposons.201606.gff -O araport11.transcriptome.cgff -GE mRNA:lnc_RNA:antisense_lncRNA:transcript_region:tRNA:antisense_RNA:snoRNA:ncRNA:snRNA:rRNA five_prime_UTR:exon:CDS:three_prime_UTR -GE miRNA_primary_transcript miRNA_primary_transcript -GE pseudogenic_transcript:pseudogenic_tRNA pseudogenic_exon
	ID attribute (-idAttr) not assigned, using default: ID
	parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
	program: CanonicalGFF
	input GFF file (-I): Araport11_GFF3_genes_transposons.201606.gff
	output filename (-O): araport11.transcriptome.cgff
	gene-exon feature pairs (-GE): [[mRNA:lnc_RNA:antisense_lncRNA:transcript_region:tRNA:antisense_RNA:snoRNA:ncRNA:snRNA:rRNA, five_prime_UTR:exon:CDS:three_prime_UTR], [miRNA_primary_transcript, miRNA_primary_transcript], [pseudogenic_transcript:pseudogenic_tRNA, pseudogenic_exon]]
	ID attribute (-idAttr): ID
	parent attribute list (-parentAttr)): [Parent, Derives_from]
	intron preserving (-IP)): false

	ubuntu@ubuntu20:~/DB$ SeqGen.pl araport11.transcriptome.fasta TAIR10_chr_all.fas araport11.transcriptome.cgff

	ubuntu@ubuntu20:~/DB$ bowtie2-build araport11.transcriptome.fasta araport11.transcriptome

(map reads to Araport11 transcriptome, keep alignments with >=95% identity)

	ubuntu@ubuntu20:~$ Mapping.pl x root-ctr-0h-r1.pass1.fasta root-ctr-0h-r1.transcriptome.bam MappingBowtie.pl -target DB/araport11.transcriptome -p 7 -k 30 --gbar 151 --sensitive -ID 0.95 -SamTmp root-ctr-0h-r1.transcriptome.filtered.sam
	Total query reads: 31509683
	([Bowtie]30237_Query1.fasta) SAM ID filter (0.95) reads: 31509683 -> 26711476
	[bam_sort_core] merging from 13 files and 1 in-memory blocks...
	Total SAM output reads: 26711476

(translate to genome coordinate)

	ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/rackJ/rackj.jar:/home/ubuntu/sam-1.89.jar misc.AlignmentFilter2 -M SAMun root-ctr-0h-r1.transcriptome.bam -O /dev/stdout -quiet true -filter translation DB/araport11.transcriptome.cgff | psl2sam.pl -md DB/TAIR10_chr_all.fas /dev/stdin | samtools view -Sbo root-ctr-0h-r1.transcriptome.translated.bam -T DB/TAIR10_chr_all.fas /dev/stdin

(collected non-pass reads)

	ubuntu@ubuntu20:~$ sam2fas.pl root-ctr-0h-r1.transcriptome.filtered.sam root-ctr-0h-r1.transcriptome.filtered.fasta

(create RNAseq-support junction-spanning sequences)

	(... TBF)

	ubuntu@ubuntu20:~/DB$ SeqGen.pl RNAseqJunction.fasta TAIR10_chr_all.fas RNAseqJunction.cgff

	ubuntu@ubuntu20:~/DB$ bowtie2-build RNAseqJunction.fasta RNAseqJunction

(map reads to RNAseq-support junction-spanning sequences, keep alignments with >=95% identity)

	ubuntu@ubuntu20:~$ Mapping.pl x root-ctr-0h-r1.transcriptome.filtered.fasta root-ctr-0h-r1.rnaseqJunction.bam MappingBowtie.pl -target DB/RNAseqJunction -p 7 -k 30 --gbar 151 --sensitive -ID 0.95 -SamTmp root-ctr-0h-r1.rnaseqJunction.filtered.sam
	Total query reads: 4798207
	([Bowtie]30434_Query1.fasta) SAM ID filter (0.95) reads: 4798207 -> 3270
	Total SAM output reads: 3270

(translate to genome coordinate)

	ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/rackJ/rackj.jar:/home/ubuntu/sam-1.89.jar misc.AlignmentFilter2 -M SAMun root-ctr-0h-r1.rnaseqJunction.bam -O /dev/stdout -quiet true -filter translation DB/RNAseqJunction.cgff | psl2sam.pl -md DB/TAIR10_chr_all.fas /dev/stdin | samtools view -Sbo root-ctr-0h-r1.rnaseqJunction.translated.bam -T DB/TAIR10_chr_all.fas /dev/stdin

(collected non-pass reads)

	ubuntu@ubuntu20:~$ sam2fas.pl root-ctr-0h-r1.rnaseqJunction.filtered.sam root-ctr-0h-r1.rnaseqJunction.filtered.fasta

(mapping to genome)

	ubuntu@ubuntu20:~$ Mapping.pl -split 7 x root-ctr-0h-r1.rnaseqJunction.filtered.fasta root-ctr-0h-r1.genome.bam MappingBlat.pl -unmap -md -target DB/TAIR10_chr_all.fas -q=rna -t=dna
	Split processing...done
	Total query reads: 4794937
	Loaded 119667750 letters in 7 sequences
	Loaded 119667750 letters in 7 sequences
	Loaded 119667750 letters in 7 sequences
	Loaded 119667750 letters in 7 sequences
	Loaded 119667750 letters in 7 sequences
	Loaded 119667750 letters in 7 sequences
	Loaded 119667750 letters in 7 sequences
	Searched 21495081 bases in 684991 sequences
	Searched 21343664 bases in 684991 sequences
	Searched 21312703 bases in 684991 sequences
	Searched 21170358 bases in 684991 sequences
	Searched 21350288 bases in 684991 sequences
	Searched 21162572 bases in 684991 sequences
	Searched 21345029 bases in 684991 sequences
	[bam_sort_core] merging from 1 files and 1 in-memory blocks...
	Total SAM output reads: 4794937

(ID95 J2 minB8 filtering)

	ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/rackJ/rackj.jar:/home/ubuntu/sam-1.89.jar misc.AlignmentFilter2 -M SAMun root-ctr-0h-r1.genome.bam -O /dev/stdout -Un root-ctr-0h-r1.genome.filtered.sam -quiet true -filter ID 0.95 -filter J 2 -filter minB 8 -filter J reset -filter ExactEnds 4 -filter indel deletion -mode maximum -max 1000 | samtools view -Sbo root-ctr-0h-r1.genome.pass.bam -T DB/TAIR10_chr_all.fas /dev/stdin

(merge)

	ubuntu@ubuntu20:~$ samtools merge -fn root-ctr-0h-r1.merged.bam root-ctr-0h-r1.transcriptome.translated.bam root-ctr-0h-r1.rnaseqJunction.translated.bam root-ctr-0h-r1.genome.pass.bam
	[W::bam_merge_core2] No @HD tag found.

(mapped read counts)

	ubuntu@ubuntu20:~$ ls *.pass.bam *.translated.bam | perl -ne 'chomp; /(.+?)\.(.+?)\./; print "FILE: $1 $2\n"; system "samtools view $_"' | perl -ne 'chomp; if(/^FILE:\s(\S+)\s(\S+)/){ $file=$1; $tag=$2; $files{$file}=1; $tags{$tag}=1; }else{ @t=split; $cnt{$file}{$tag}++ if $t[0] ne $last; $last=$t[0] } if(eof){ for $t (sort keys %tags){ print "\t$t" } print "\n"; for $f (sort keys %files){ print "$f"; for $t (sort keys %tags){ if(exists $cnt{$f}{$t}){ print "\t$cnt{$f}{$t}" }else{ print "\t0" } } print "\n" } }'
			genome  rnaseqJunction  transcriptome
	root-ctr-0h-r1  293132  3270    26711476

(conduct counting targets: mRNA, ncRNA, lncRNA)

	ubuntu@ubuntu20:~/DB$ java -classpath /home/ubuntu/rackJ/rackj.jar misc.ModelCGFF -GFF3 Araport11_GFF3_genes_transposons.201606.gff -O target -GRE gene mRNA:lnc_RNA:ncRNA five_prime_UTR:exon:three_prime_UTR:CDS -IP true
	ID attribute (-idAttr) not assigned, using default: ID
	parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
	program: ModelCGFF
	GFF3 filename (-GFF3): Araport11_GFF3_genes_transposons.201606.gff
	ID attribute (-idAttr): ID
	parent attribute list (-parentAttr)): [Parent, Derives_from]
	gene-rna-exon feature triples (-GRE): [[gene, mRNA:lnc_RNA:ncRNA, five_prime_UTR:exon:three_prime_UTR:CDS]]
	intron preserving merged model (-IP)): true
	representative list (-rep): null
	output prefix (-O): target

(read counting & RPKM computation)

	ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/rackJ/rackj.jar:/home/ubuntu/sam-1.89.jar rnaseq.RPKMComputer -GFF DB/target.cgff -M SAM root-ctr-0h-r1.merged.bam -O root-ctr-0h-r1 -direction true -geneOnly true
	program: RPKMComputer
	canonical GFF filename (-GFF): DB/target.cgff
	mapping method/filename (-M):
	  SAM : root-ctr-0h-r1.merged.bam
	output prefix (-O): root-ctr-0h-r1
	block join factor (-J): 2
	identity cutoff (-ID): 0.95
	use exon region (-exon): true
	check by containing (-contain, FALSE for by intersecting): false
	minimum overlap (-min): 8
	check all alignment blocks (-ALL): true
	care mapping direction (-direction): true
	RPKM by gene-mapping reads only (-geneOnly): true
	model filename (-model): null

	#uniq reads: 3024310
	#multi reads: 158571
	#mapped reads: 3182881
