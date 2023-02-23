This document describes my process of handling Araport11 GFF3 file at date 20230223. Refer the [environment setting](General-setup) if needed.

	ubuntu@ubuntu20:~$ date
	Thu Feb 23 03:27:39 UTC 2023
	ubuntu@ubuntu20:~$ wget https://www.arabidopsis.org/download_files/Genes/Araport11_genome_release/Araport11_GFF3_genes_transposons.current.gff.gz
	ubuntu@ubuntu20:~$ gzip -d Araport11_GFF3_genes_transposons.current.gff.gz

Applied `misc.GffTree` to check and parse the GFF3 file.

	ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/Tools/rackJ/rackj.jar misc.GffTree -I Araport11_GFF3_genes_transposons.current.gff
	ID attribute (-idAttr) not assigned, using default: ID
	parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
	program: GffTree
	input GFF file (-I): Araport11_GFF3_genes_transposons.current.gff
	ID attribute (-idAttr): ID
	parent attribute list (-parentAttr): [Parent, Derives_from]

	error line: of Maize Ac (hAT-element) (Zea mays)(source:TAIR10);Note=transposable element gene;symbol=None;curator_summary=None
	java.util.NoSuchElementException
			at java.base/java.util.StringTokenizer.nextToken(StringTokenizer.java:349)
			at misc.GffTree.parseGFF(GffTree.java:55)
			at misc.GffTree.<init>(GffTree.java:23)
			at misc.GffTree.main(GffTree.java:321)

It says that `misc.GffTree` cannot correctly parse the line "of Maize Ac (hAT-element) (Zea mays)(source:TAIR10);Note=transposable element gene;symbol=None;curator_summary=None". Actually there are some more lines with similar mistakes if we extract lines without first token matching regular expression `/Chr./`.

	ubuntu@ubuntu20:~$ cat Araport11_GFF3_genes_transposons.current.gff | perl -ne 'next if /^#/; @t=split; print if $t[0]!~/Chr./' | less
	of Maize Ac (hAT-element) (Zea mays)(source:TAIR10);Note=transposable element gene;symbol=None;curator_summary=None
	of Maize Ac (hAT-element) (Zea mays)(source:TAIR10)
	of Maize Ac (hAT-element) (Zea mays)(source:TAIR10)
	of Maize Ac (hAT-element) (Zea mays)(source:TAIR10)

After some manual fix using a text editor. The GFF3 file seems OK and we got its feature tree.

	ubuntu@ubuntu20:~$ java -classpath /home/ubuntu/Tools/rackJ/rackj.jar misc.GffTree -I Araport11_GFF3_genes_transposons.current.gff
	ID attribute (-idAttr) not assigned, using default: ID
	parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
	program: GffTree
	input GFF file (-I): Araport11_GFF3_genes_transposons.current.gff
	ID attribute (-idAttr): ID
	parent attribute list (-parentAttr): [Parent, Derives_from]

	ubuntu@ubuntu20:~$ cat Araport11_GFF3_genes_transposons.current.gff.features
	GffRoot
	  gene*
		mRNA*
		  CDS*
		  exon*
		  five_prime_UTR*
		  protein*
		  three_prime_UTR*
		miRNA_primary_transcript*
		  miRNA*
		tRNA*
		  exon*
		antisense_lncRNA*
		  exon*
		snoRNA*
		  exon*
		lnc_RNA*
		  exon*
		antisense_RNA*
		  exon*
		transcript_region*
		  exon*
		snRNA*
		  exon*
		ncRNA*
		  exon*
		uORF*
		rRNA*
		  exon*
	  pseudogene*
		pseudogenic_transcript*
		  pseudogenic_exon*
		pseudogenic_tRNA*
		  pseudogenic_exon*
	  transposable_element_gene*
		mRNA*
		  exon*
	  transposable_element*
		transposon_fragment*

Next, composed a file named `Araport11.subFeatures` that lists parent-child relationships to be checked for interval consistency.

	ubuntu@ubuntu20:~$ cat Araport11.subFeatures
	mRNA    CDS:exon:five_prime_UTR:three_prime_UTR
	miRNA_primary_transcript        miRNA
	tRNA    exon
	antisense_lncRNA        exon
	snoRNA  exon
	lnc_RNA exon
	antisense_RNA   exon
	transcript_region       exon
	snRNA   exon
	ncRNA   exon
	uORF    uORF
	rRNA    exon
	pseudogenic_transcript  pseudogenic_exon
	pseudogenic_tRNA        pseudogenic_exon
	transposable_element    transposon_fragment

The following perl one-liner was used to iterate `Araport11.subFeatures` and to call `GFF3checker.pl` for checking interval consistency of every listed parent-child relationship.

	ubuntu@ubuntu20:~$ cat Araport11.subFeatures | perl -ne 'chomp; @t=split; next if $t[0] eq $t[1]; $cmd="cat Araport11_GFF3_genes_transposons.current.gff | GFF3checker.pl -feature $t[0] -expanding $t[1] | head -3"; $msg=`$cmd`; chomp $msg; print "\nCMD: $cmd\n$msg\n" if length($msg)>0';

	CMD: cat Araport11_GFF3_genes_transposons.current.gff | GFF3checker.pl -feature miRNA_primary_transcript -expanding miRNA | head -3
	non-expanding: AT1G01046.1 : (28500,28706) => (28635,28655)
	non-expanding: AT1G01183.1 : (78927,79037) => (78932,79030)
	non-expanding: AT1G04027.1 : (234006,234159) => (234017,234146)

	CMD: cat Araport11_GFF3_genes_transposons.current.gff | GFF3checker.pl -feature tRNA -expanding exon | head -3
	non-expanding: ATMG00030.1 : (149673,149743) => (,)
	non-expanding: ATMG00460.1_tRNA : (250307,250380) => (,)
