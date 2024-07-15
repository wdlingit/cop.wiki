# Adapter removal and multiplexing reads

### Adapter removal

In early years, we used to receive Riboseq read datasets that were cleaned by adapter removal from sequencing facility. Recently, we applied Trimmomatic for adapter removal. We believe that it would be better to discuss with the sequencing facility for how to perform adapter removal for Riboseq datasets. Here we present one of our recent example of adapter removal.

```
wdlin@comp03:somewhere$ cat linker.txt
>linker
CTGTAGGCACCATCAAT

wdlin@comp03:somewhere$ mkdir log

wdlin@comp03:somewhere$ find *_R1.fastq.gz | perl -ne 'chomp; /.+\/(.+?)\./; $cmd="java -jar \$EBROOTTRIMMOMATIC/trimmomatic-0.39.jar SE -threads 20 -phred33 $_ $1.fastq.gz ILLUMINACLIP:riboseq_r4/linker.txt:2:9:9 MINLEN:15 >> log/$1\_trimmolog 2>&1"; print "\nCMD: $cmd\n"; $sCMD="sbatch -c 20 -J trimmo --wrap \"$cmd\""; print "SLURM: $sCMD\n"; system $sCMD;'
```