# Filtering and read demultiplexing

### Read demultiplexing

Following the [Riboseq multiplexing steps](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-1) and [the multi stage mapping procedure](https://github.com/wdlingit/cop/wiki/Riboseq-multi-stage-mapping-and-filtering,-part-2), there are the following three files:
1. `merged.fasta`: a FASTA file storing only nonredundant Riboseq reads,
2. `merged.freq`: a frequency file storing read frequencies in all samples, and
3. `merged.merged.bam`: the BAM file storing qualified alignments of `merged.fasta`

The following perl oneliner was applied to *demultiplex* alignments in `merged.merged.bam` and save SAM files int folder `multiply0`. In short, the perl oneliner read frequency information from `merged.freq`, duplicated alignments by different times according to the read frequencies in samples, and save duplicated alignments into SAM files.
```
wdlin@comp02:somewhere$ mkdir multiply0

wdlin@comp02:somewhere$ samtools view merged.merged.bam | perl -ne '
    if($.==1){ 
        open(FILE,"<merged.freq"); 
        $line=<FILE>; 
        @samples=split(/\s+/,$line); 
        shift @samples; 
        for $sample (@samples){ 
            open($fh{$sample},">multiply0/$sample.sam"); 
        } 
        while($line=<FILE>){ 
            @s=split(/\s+/,$line); 
            $seq=shift @s; 
            for($idx=0;$idx<@s;$idx++){ 
                $freq{$seq}{$samples[$idx]}=$s[$idx] 
            } 
        } 
        close FILE 
    } 
    chomp; 
    @t=split; 
    $seq=$t[9]; 
    if($t[1]&16){ 
        $seq=reverse $seq; 
        $seq=~tr/ACGT/TGCA/ 
    } 
    $id=$t[0]; 
    for $sample (@samples){ 
        for $x (1..$freq{$seq}{$sample}){ 
            $t[0]="$id\_$x"; 
            $rec=join("\t",@t); 
            print {$fh{$sample}} "$rec\n" 
        } 
    }
'
```

Since SAM files were space consuming, we applied the following perl oneliner to generate commands to sort SAM records by read names and saved them into BAM files. After that, SAM files were removed.
```
wdlin@comp02:somewhere$ ls multiply?/*.sam | perl -ne '
    chomp; 
    /(.+?)\./; 
    $cmd="samtools view -Sbo /dev/stdout -T DB/TAIR10_chr_all.fas $_ | samtools sort -n -m 7G -@ 7 -o $1.name.bam /dev/stdin"; 
    print "\nCMD: $cmd\n"; 
    #system $cmd;
'

wdlin@comp02:somewhere$ rm multiply?/*.sam
```

Here are some observations on the demultiplexing. The first read in `multiply0/root-ctr-0h-r1.name.bam` is `seq2`, which was multiplied by 10 times. Its sequence is `AAAACGGGGGGGGCAAGTGTTCTTCGG` by looking up `merged.fasta`. In the frequency file `merged.freq`, the frequency of sequence  `AAAACGGGGGGGGCAAGTGTTCTTCGG` in `root-ctr-0h-r1` is exactly 10.
```
wdlin@comp02:somewhere$ samtools view multiply0/root-ctr-0h-r1.name.bam | head -10
seq2_Freq=20_1  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_2  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_3  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_4  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_5  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_6  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_7  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_8  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_9  16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27
seq2_Freq=20_10 16      ChrM    362730  0       27M     *       0       0       CCGAAGAACACTTGCCCCCCCCGTTTT     *  NM:i:0   XM:i:0  MD:Z:27

wdlin@comp02:somewhere$ cat merged.fasta | grep -A 1 seq2_Freq
>seq2_Freq=20
AAAACGGGGGGGGCAAGTGTTCTTCGG

wdlin@comp02:somewhere$ cat merged.freq | perl -ne '@t=split; print $_ if $.==1 || $t[0] eq "AAAACGGGGGGGGCAAGTGTTCTTCGG"'
SEQ     root-ctr-0h-r1  root-ctr-0h-r2  root-ctr-0h-r3  root-ctr-0h-r4  shoot-ctr-0h-r1 shoot-ctr-0h-r2 shoot-ctr-0h-r3     shoot-ctr-0h-r4
AAAACGGGGGGGGCAAGTGTTCTTCGG     10      5       3       2       0       0       0       0
```

### Identify regions extensively covered by multi reads

```
(select reads with at least two TOP alignments)
wdlin@comp02:somewhere$ ls multiply0/*.name.bam | perl -ne 'chomp; /(.+?)\./; $cmd="java misc.AlignmentFilter2 -M SAM $_ -O /dev/stdout -quiet true -filter top true -filter multi -min 2 | samtools view -Sbo $1.multi.bam -T DB/TAIR10_chr_all.fas /dev/stdin"; print "\nCMD: $cmd\n"; $sCMD="sbatch -c 4 -J filter --wrap \"$cmd\""; print "SLURM: $sCMD\n"; system $sCMD;'

(MappingInfoRecover & TranscriptomeRecover)
wdlin@comp02:somewhere/multiply0$ ls *.multi.bam | perl -ne 'chomp; push @list,"-M SAM $_"; if(eof){ $cmd="java rnaseq.MappingInfoRecover ".join(" ",@list)." -O MULTI -multi true"; print "$cmd\n"; system $cmd }'
java rnaseq.MappingInfoRecover -M SAM riboseq_root_ES_r1_R1.multi.bam -M SAM riboseq_root_ES_r2_R1.multi.bam -M SAM riboseq_root_ES_r3_R1.multi.bam -M SAM riboseq_root_ES_r4_R1.multi.bam -M SAM riboseq_root_nFe_r1_R1.multi.bam -M SAM riboseq_root_nFe_r2_R1.multi.bam -M SAM riboseq_root_nFe_r3_R1.multi.bam -M SAM riboseq_root_nFe_r4_R1.multi.bam -M SAM riboseq_shoot_ES_r1_R1.multi.bam -M SAM riboseq_shoot_ES_r2_R1.multi.bam -M SAM riboseq_shoot_ES_r4_R1.multi.bam -M SAM riboseq_shoot_nFe_r1_R1.multi.bam -M SAM riboseq_shoot_nFe_r2_R1.multi.bam -M SAM riboseq_shoot_nFe_r4_R1.multi.bam -O MULTI -multi true
program: MappingInfoRecover
mapping method/filename (-M):
  SAM : riboseq_root_ES_r1_R1.multi.bam
  SAM : riboseq_root_ES_r2_R1.multi.bam
  SAM : riboseq_root_ES_r3_R1.multi.bam
  SAM : riboseq_root_ES_r4_R1.multi.bam
  SAM : riboseq_root_nFe_r1_R1.multi.bam
  SAM : riboseq_root_nFe_r2_R1.multi.bam
  SAM : riboseq_root_nFe_r3_R1.multi.bam
  SAM : riboseq_root_nFe_r4_R1.multi.bam
  SAM : riboseq_shoot_ES_r1_R1.multi.bam
  SAM : riboseq_shoot_ES_r2_R1.multi.bam
  SAM : riboseq_shoot_ES_r4_R1.multi.bam
  SAM : riboseq_shoot_nFe_r1_R1.multi.bam
  SAM : riboseq_shoot_nFe_r2_R1.multi.bam
  SAM : riboseq_shoot_nFe_r4_R1.multi.bam
output prefix (-O): MULTI
block join factor (-J): 2
identity cutoff (-ID): 0.95
minimum block (-min): 8
check mate-pair (-mate, 0 for no check): 0
include multi reads (-multi): true

wdlin@comp02:somewhere/multiply0$ java rnaseq.TranscriptomeRecover -GFF ../DB/Araport11.strand.cgff -model /dev/null -exon MULTI.exonInfo -intron MULTI.intronInfo -O MULTI
program: TranscriptomeRecover
canonical GFF filename (-GFF): ../DB/Araport11.strand.cgff
exon filename (-exon): MULTI.exonInfo
intron filename (-intron): MULTI.intronInfo
mated pair filename (-matePair): null
depth cutoff (-depth): 2
outprefix (-O): MULTI
model filename (-model): /dev/null
junction cutoff (-byReadSplice): 3 2 10

Decomposition process
Qualification process
Adjustment process
Intron boundry adjustment process
Reporting

(RPKMComputer)
wdlin@comp02:somewhere/multiply0$ ls *.multi.bam | perl -ne 'chomp; /(.+?)\./; $cmd="java rnaseq.RPKMComputer -GFF MULTI.extdCGFF -M SAM $_ -O $1.multi"; print "\nCMD: $cmd\n"; $sCMD="sbatch -c 4 -J rpkm --wrap \"$cmd\""; print "SLURM: $sCMD\n"; system $sCMD'

(get top multi-high regions)
wdlin@comp01:somewhere/multiply0$ cat *.multi.geneRPKM | perl -ne 'next if /^#/; chomp; @token=split; $hash{$token[0]}+=$token[2]; $sum+=$token[2]; if(eof){ for $key (sort {$hash{$b}<=>$hash{$a}} keys %hash){ $add+=$hash{$key}/$sum; print "$key\t$hash{$key}\t$add\n" } }' | head -20
AT2G01010       224357763.833333        0.248122134975787
AT3G41768       224357759.333333        0.496244264974925
AT3G06365       98350346.8333333        0.60501205448643
AT2G03875       88336866.6666667        0.702705718302258
ATCG00950       48437566.2773809        0.756273877266006
ATCG01180       48435064.0392857        0.809839268950174
AT3G06355       24600465        0.837045458711146
AT2G01020       20325083.8333333        0.859523411370876
AT3G41979       20325080.3333333        0.88200136015988
AT4G05185       14362390.3331588        0.897885040278328
AT4G05195       14360472.3349866        0.913766599240845
AT4G05175       14358581.1771754        0.929646066730771
ATCG01210       12830890.6666667        0.943836028029455
ATCG00920       12829376.6666667        0.958024314962581
AT2G01021       10541629.3333333        0.969682532318736
AT2G03865       3739773.66666667        0.973818429426308
ATCG01160       3304644.25      0.977473107439834
ATCG00970       3303386.75      0.981126394756735
ATCG01170       2180987 0.98353839575705
ATCG00960       2180987 0.985950396757365

(take first 15 regions for multi high filtering)
wdlin@comp01:somewhere/multiply0$ cat *.multi.geneRPKM | perl -ne 'next if /^#/; chomp; @token=split; $hash{$token[0]}+=$token[2]; $sum+=$token[2]; if(eof){ for $key (sort {$hash{$b}<=>$hash{$a}} keys %hash){ $add+=$hash{$key}/$sum; print "$key\t$hash{$key}\t$add\n" } }' | head -15 > multihigh.list

(CGFF for filtering)
wdlin@comp01:somewhere/multiply0$ cat MULTI.extdCGFF | perl -ne 'if($.==1){ open(FILE,"<multihigh.list"); while($line=<FILE>){ chomp $line; @s=split(/\s+/,$line); $hash{$s[0]}=1 } close FILE } if(/^>(\S+)/){ $flag=0; $flag=1 if exists $hash{$1} } print if $flag' > selected.cgff
```

### Read filtering

```
(build non-coding database: rRNA+tRNA)
wdlin@comp01:somewhere/DB$ cat Araport11_GFF3_genes_transposons.201606.gff.features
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

wdlin@comp01:somewhere/DB$ java misc.CanonicalGFF -I Araport11_GFF3_genes_transposons.201606.gff -O rRNAtRNA.cgff -GE tRNA:rRNA exon
ID attribute (-idAttr) not assigned, using default: ID
parent attribute list (-parentAttr) not assigned, using default: [Parent, Derives_from]
program: CanonicalGFF
input GFF file (-I): Araport11_GFF3_genes_transposons.201606.gff
output filename (-O): rRNAtRNA.cgff
gene-exon feature pairs (-GE): [[tRNA:rRNA, exon]]
ID attribute (-idAttr): ID
parent attribute list (-parentAttr)): [Parent, Derives_from]
intron preserving (-IP)): false

(pick alignments hitting rRNA+tRAN regions)
wdlin@comp01:somewhere$ sbatch -J pick -c 4 --wrap="java misc.AlignmentFilter2 -M SAM riboseq_merged.merged.bam -O /dev/stdout -quiet true -filter gene -GFF DB/rRNAtRNA.cgff | samtools view -Sbo riboseq_merged.rRNAtRNA.bam -T DB/TAIR10_chr_all.fas /dev/stdin"

(pick alignments hitting multi high regions)
wdlin@comp01:somewhere$ sbatch -J pick -c 4 --wrap="java misc.AlignmentFilter2 -M SAM riboseq_merged.merged.bam -O /dev/stdout -quiet true -filter gene -GFF multiply0/selected.cgff | samtools view -Sbo riboseq_merged.multihigh.bam -T DB/TAIR10_chr_all.fas /dev/stdin"

(necessary merge for filter bases)
wdlin@comp01:somewhere$ samtools merge -fn riboseq_merged.filterBase1.bam riboseq_merged.rRNAtRNA.bam riboseq_merged.multihigh.bam

(filtering)
wdlin@comp01:somewhere$ sbatch -J select -c 30 --wrap="SplitSelector.pl --split 10 --reverse 1 BAM riboseq_merged.filterBase1.bam BAM riboseq_merged.merged.bam riboseq_merged.filter1.bam"

wdlin@comp01:somewhere$ sbatch -J select -c 30 --wrap="SplitSelector.pl --split 10 --reverse 1 BAM riboseq_merged.rRNAtRNA.bam BAM riboseq_merged.merged.bam riboseq_merged.filter2.bam"
```

```
(extract alignments for each samples)
wdlin@comp01:somewhere$ samtools view riboseq_merged.filter1.bam | perl -ne 'if($.==1){ open(FILE,"<merged.freq"); $line=<FILE>; @samples=split(/\s+/,$line); shift @samples; while($line=<FILE>){ @s=split(/\s+/,$line); $seq=shift @s; for($idx=0;$idx<@s;$idx++){ $freq{$seq}{$samples[$idx]}=$s[$idx] } } close FILE } chomp; @t=split; $seq=$t[9]; if($t[1]&16){ $seq=reverse $seq; $seq=~tr/ACGT/TGCA/ } $len=length($seq); $strand="forward"; $strand="reverse" if $t[1]&16; for $sample (@samples){ $hash{$sample}{$_}+=$freq{$seq}{$sample} if $freq{$seq}{$sample}>0 } if(eof STDIN){ for $filename (keys %hash){ open(FILE,">multiply1/$filename.sam"); for $rec (keys %{$hash{$filename}}){ @t=split(/\s+/,$rec); $id=$t[0]; for $x (1..$hash{$filename}{$rec}){ $t[0]="$id\_$x"; $rec=join("\t",@t); print FILE "$rec\n" } } close FILE } }'

wdlin@comp01:somewhere$ ls multiply?/*.sam | perl -ne 'chomp; /(.+?)\./; $cmd="samtools view -Sbo /dev/stdout -T DB/TAIR10_chr_all.fas $_ | samtools sort -n -m 7G -@ 7 -o $1.name.bam /dev/stdin"; print "\nCMD: $cmd\n"; $sCMD="sbatch -c 20 -J sort --wrap \"$cmd\""; print "SLURM: $sCMD\n"; system $sCMD;'

wdlin@comp01:somewhere$ rm multiply?/*.sam
```
