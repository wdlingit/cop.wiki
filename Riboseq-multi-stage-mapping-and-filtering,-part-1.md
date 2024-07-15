# Adapter removal and multiplexing reads

### Adapter removal

In early years, we used to receive Riboseq read datasets that were cleaned by adapter removal done by the sequencing facility. Recently, we applied [Trimmomatic](http://www.usadellab.org/cms/?page=trimmomatic) for adapter removal. We believe that it would be better to discuss with the sequencing facility for how to perform adapter removal for Riboseq datasets. Here we present one of our recent example of adapter removal.

```
wdlin@comp03:somewhere$ cat linker.txt
>linker
CTGTAGGCACCATCAAT

wdlin@comp03:somewhere$ mkdir trimmo log

wdlin@comp03:somewhere$ ls src/*_R1.fastq.gz | perl -ne 'chomp; /.+\/(.+?)\./; $cmd="java -jar trimmomatic-0.39.jar SE -threads 20 -phred33 $_ trimmo/$1.fastq.gz ILLUMINACLIP:linker.txt:2:9:9 MINLEN:15 >> log/$1\_trimmolog 2>&1"; print "\nCMD: $cmd\n"; #system $cmd;'
```

In this example, the linker sequence was suggested by the sequencing facility. Although the Riboseq dataset was made pair-ended, we picked only R1 files for trimming (`ls src/*_R1.fastq.gz`) because R1 reads were following the original orientation. This was also suggested by the sequencing facility. In above block, the last command is a perl oneliner. This perl oneliner was to generate one Trimmomatic command per one `_R1.fastq.gz` file in the `src` folder. In the generated commands, Trimmomatic output files would be saved in `trimmo` folder. The matching scoring part `2:9:9` was specifically set for the short linker sequence. We intended to put a sharp mark (`#`) in front of `system`. Remove it if you want those generated commands been executed.

```
wdlin@comp03:somewhere$ ls src/*_R1.fastq.gz | perl -ne 'chomp; /.+\/(.+?)\./; $cmd="java -jar trimmomatic-0.39.jar SE -threads 20 -phred33 $_ trimmo/$1.fastq.gz ILLUMINACLIP:linker.txt:2:9:9 MINLEN:15 >> log/$1\_trimmolog 2>&1"; print "\nCMD: $cmd\n"; #system $cmd;'

CMD: java -jar trimmomatic-0.39.jar SE -threads 20 -phred33 src/riboseq_root_ES_r4_R1.fastq.gz trimmo/riboseq_root_ES_r4_R1.fastq.gz ILLUMINACLIP:linker.txt:2:9:9 MINLEN:15 >> log/riboseq_root_ES_r4_R1_trimmolog 2>&1
(...)
```