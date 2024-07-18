# Expression level computation

Following steps in [Filtering and read demultiplexing](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-3), we have read alignment BAM files after filtering in `multiply1/*.name.bam`
```
wdlin@comp01:somewhere/DB$ java -classpath rackj.jar misc.ModelCGFF -GFF3 Araport11_GFF3_genes_transposons.Jun2016.gff \
                           -GRE gene mRNA:lnc_RNA:ncRNA five_prime_UTR:exon:three_prime_UTR:CDS \
                           -O base0 \
                           -IP true
ID attribute (-idAttr) not assigned, using default: ID
parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
program: ModelCGFF
GFF3 filename (-GFF3): /nas/Projects/DataSource/A.Thaliana/Araport11/Araport11_GFF3_genes_transposons.201606.gff
ID attribute (-idAttr): ID
parent attribute list (-parentAttr)): [Parent, Derives_from]
gene-rna-exon feature triples (-GRE): [[gene, mRNA:lnc_RNA:ncRNA, five_prime_UTR:exon:three_prime_UTR:CDS]]
intron preserving merged model (-IP)): true
representative list (-rep): null
output prefix (-O): riboBase/base0

wdlin@comp01:somewhere$ mkdir multiply1/log

wdlin@comp01:somewhere$ ls multiply1/*.name.bam | perl -ne '
    chomp; 
    /(.+?)\./; 
    push @{$hash{$1}},$_; 
    if(eof){ 
        for $key (sort keys %hash){ 
            $key=~/(.+)\/(.+)/; 
            $cmd="java -classpath rackj.jar:sam-1.89.jar rnaseq.RPKMComputer -GFF DB/base0.cgff -M SAM ".join(" -M SAM ",@{$hash{$key}})." -O $key.undir -ID 0.90 -direction false -min 2 -ALL true -geneOnly true >> $1/log/$2.undir.log"; 
            print "\nCMD: $cmd\n"; 
            #system $cmd 
        } 
    }
'

CMD: java -classpath rackj.jar:sam-1.89.jar rnaseq.RPKMComputer -GFF DB/base0.cgff -M SAM multiply1/root-ctr-0h-r1.name.bam -O multiply1/root-ctr-0h-r1.undir -ID 0.90 -direction false -min 2 -ALL true -geneOnly true >> multiply1/log/root-ctr-0h-r1.undir.log
(...)
```

```
wdlin@comp01:somewhere$ ls multiply1/log/*.undir.log | perl -ne 'chomp; /.+\/(.+?)\./; print "FILE: $1\n"; system "tail $_"' | perl -ne 'chomp; if(/^FILE: (\S+)/){ $file=$1 }elsif(/^#(\S+).+?(\d+)/){ $hash{$file}{$1}=$2 } if(eof){ for $f (sort keys %hash){ print "$f"; for $c ("uniq","multi","mapped"){ print "\t$hash{$f}{$c}" } print "\n" } }'
root-ctr-0h-r1  3205509 243267  3448776
root-ctr-0h-r2  2099518 212015  2311533
root-ctr-0h-r3  832936  78579   911515
root-ctr-0h-r4  3896959 259302  4156261
shoot-ctr-0h-r1 3749716 320559  4070275
shoot-ctr-0h-r2 2637257 268837  2906094
shoot-ctr-0h-r3 4979891 379868  5359759
shoot-ctr-0h-r4 1338573 130361  1468934
```

```
wdlin@comp01:somewhere/multiply1$ RPKMcorrelation.pl -log *.undir.geneRPKM > correlation.log.xls
```
