# Adapter removal and multiplexing reads

### Adapter removal

In early years, we used to receive Riboseq read datasets that were cleaned by adapter removal done by the sequencing facility. Recently, we applied [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) for adapter removal. We believe that it would be better to discuss with the sequencing facility for how to perform adapter removal for Riboseq datasets. Here we present one of our recent example of adapter removal.

```
wdlin@comp03:somewhere$ cat linker.txt
>linker
CTGTAGGCACCATCAAT

wdlin@comp03:somewhere$ mkdir trimmo log

wdlin@comp03:somewhere$ ls src/*_R1.fastq.gz | perl -ne '
	chomp; 
	/.+\/(.+?)\./; 
	$cmd="java -jar trimmomatic-0.39.jar SE -threads 20 -phred33 $_ trimmo/$1.fastq.gz ILLUMINACLIP:linker.txt:2:9:9 MINLEN:15 >> log/$1\_trimmolog 2>&1"; 
	print "\nCMD: $cmd\n"; 
	#system $cmd;
'
```

In this example, the linker sequence was suggested by the sequencing facility. Although the Riboseq dataset was made pair-ended, we picked only R1 files for trimming (`ls src/*_R1.fastq.gz`) because R1 reads were following the original orientation. This was also suggested by the sequencing facility. In above block, the last command is a perl oneliner. This perl oneliner was to generate one Trimmomatic command per one `_R1.fastq.gz` file in the `src` folder. In the generated commands, Trimmomatic output files would be saved in `trimmo` folder. The matching scoring part `2:9:9` was specifically set for the short linker sequence. We intended to put a sharp mark (`#`) in front of `system`. Remove it if you want those generated commands been executed.

```
wdlin@comp03:somewhere$ ls src/*_R1.fastq.gz | perl -ne 'chomp; /.+\/(.+?)\./; $cmd="java -jar trimmomatic-0.39.jar SE -threads 20 -phred33 $_ trimmo/$1.fastq.gz ILLUMINACLIP:linker.txt:2:9:9 MINLEN:15 >> log/$1\_trimmolog 2>&1"; print "\nCMD: $cmd\n"; #system $cmd;'

CMD: java -jar trimmomatic-0.39.jar SE -threads 20 -phred33 src/riboseq_root_ES_r4_R1.fastq.gz trimmo/riboseq_root_ES_r4_R1.fastq.gz ILLUMINACLIP:linker.txt:2:9:9 MINLEN:15 >> log/riboseq_root_ES_r4_R1_trimmolog 2>&1
(...)
```

### Riboseq read multiplexing

According to our experiences, Riboseq reads used to be duplicated. It is worth doing read multiplexing/demultiplexing when the total number of reads in a project is large, especially because our some of our mapping steps are time consuming. The read multiplexing technique is to save a frequency files recording which sequence is appearing how many times in which sample. The following perl oneliner is to read all `.fastq.gz` files in `trimmo` folder and save `merged.freq` as the frequency file.

```
wdlin@comp03:somewhere$ ls trimmo/*.fastq.gz
trimmo/root-ctr-0h-r1.fastq.gz  trimmo/root-ctr-0h-r4.fastq.gz   trimmo/shoot-ctr-0h-r3.fastq.gz
trimmo/root-ctr-0h-r2.fastq.gz  trimmo/shoot-ctr-0h-r1.fastq.gz  trimmo/shoot-ctr-0h-r4.fastq.gz
trimmo/root-ctr-0h-r3.fastq.gz  trimmo/shoot-ctr-0h-r2.fastq.gz

wdlin@comp03:somewhere$ ls trimmo/*.fastq.gz | perl -ne '
	chomp; /.+\/(.+?)\./; 
	print "FILE: $1\n"; $
	cmd="gzip -dc $_"; 
	system $cmd
' | perl -ne '
	if(/^FILE: (\S+)/){ 
		$file=$1; 
		$files{$file}=1; 
		$cnt=0 
	}else{ 
		$cnt++; 
		if(($cnt%4)==2){ 
			chomp; 
			$hash{$_}{$file}++ 
		} 
	} 
	
	if(eof){ 
		print "SEQ"; 
		for $file (sort keys %files){ 
			print "\t$file" 
		} 
		print "\n"; 
		for $seq (keys %hash){ 
			print "$seq"; 
			for $file (sort keys %files){ 
				if(exists $hash{$seq}{$file}){ 
					print "\t$hash{$seq}{$file}" 
				}else{ 
					print "\t0" 
				} 
			} 
			print "\n" 
		} 
	}
' > merged.freq
```

