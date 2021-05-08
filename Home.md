# Metagenome Pipeline
I personally prefer not to have it all just going in a single big loop as a "set it and forget it", but if you like, at the bottom there is the complete process within a single loop.
<br>


## 1. Read QC

#### Deduplication


```python
cp ~/SCRIPTS/DedupPairs.pl .
while read i; do echo "doing $i"; perl DedupPairs.pl /geomicro/data24/kevmey/2014_Erie_Metagenome_samples/${i}/${i}_fwd.fastq /geomicro/data24/kevmey/2014_Erie_Metagenome_samples/${i}/${i}_rev.fastq ${i}_dd_fwd.fastq.gz ${i}_dd_rev.fastq.gz; done < samp_list.txt
```

#### Adapter removal


```python
while read i; do echo "doing $i"; comics bbduk in1=${i}_dd_fwd.fastq.gz in2=${i}_dd_rev.fastq.gz out1=${i}_ddtdk_fwd.fastq.gz out2=${i}_ddtdk_rev.fastq.gz ref=./teal_adapters.fa qtrim=rl trimq=22 maq=22 minlen=50 ktrim=r k=23 mink=11 hdist=1 tpe tbo 1>>trim.log 2>&1; done < samp_list.txt
```

#### Low entropy removal


```python
cp ~/SCRIPTS/RemovePolyPairs.pl .
while read i; do echo "doing $i"; perl RemovePolyPairs.pl ${i}_ddtdk_fwd.fastq.gz ${i}_ddtdk_rev.fastq.gz 50 ${i}_ddtdknp_fwd.fastq.gz ${i}_ddtdknp_rev.fastq.gz; done < sample_list.txt
```

#### PhiX - human - spike-in removal


```python
while read i; do echo "doing $i"; comics bbmap in1=Sample_49613_ddtdknp_fwd.fastq.gz in2=Sample_49613_ddtdknp_rev.fastq.gz outu1=Sample_49613_ddtdknnhp_fwd.fastq.gz outu2=Sample_49613_ddtdknpnh_rev.fastq.gz t=20 ref=contaminants.fa.gz;
```

## 2. Double Read Assembly

#### Metaspades


```python
while read i; do echo "doing $i"; comics metaspades -t 40 -m 1500 -o MS_${i} -1 ${i}_ddduknpnh_fwd.fastq.gz -2 ${i}_ddduknpnh_rev.fastq.gz; done < samp_list.txt
```

#### Megahit


```python
while read i; do echo "doing $i"; comics megahit -t 20 --presets meta-sensitive -1 ${i}_ddduknpnh_fwd.fastq.gz -2 ${i}_ddduknpnh_rev.fastq.gz -o MH_${i}; done < samp_list.txt
```

#### Merge-Overlap Contigs


```python
while read i; do 
    echo "doing $i"; 
    #concatenate and clean up contig names:
    cat MH_${i}/final.contigs.fa MS_${i}/contigs.fasta > multi_assembly_contigs.fa

    #first remove containments and duplicates at a high stringency 99.9% ID
    comics dedupe in=multi_assembly_contigs.fa out=dedup1.fa tuc mid=99.9 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=t mo=200 numaffixmaps=3 dot=graph1.dot overwrite=t

    #now run with low stringency (allows <= 10nt indels) and let it correct overlap
    comics dedupe in=dedup1.fa out=dedup2.fa tuc e=10 rnc=t ngn=t fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=f mo=200 numaffixmaps=3 dot=graph2.dot overwrite=t

    #now run again rename clusters with corrected and ordered overlaps
    comics dedupe in=dedup2.fa out=dedup3.fa tuc e=10 rnc=t numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 dot=graph3.dot overwrite=t

    #now run again without rename and ordered so graph.dot file matches
    comics dedupe in=dedup3.fa out=dedup4.fa tuc e=10 renameclusters=f numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 dot=graph4.dot overwrite=t    

    #remove unneeded files
    rm dedup1.fa dedup2.fa dedup3.fa graph1.dot graph2.dot graph3.dot

    # overlap contigs
    perl Merge_Contigs.pl ${i};

    #dedupe the output
    comics dedupe in=${i}_MERGED_CONTIGS.fa out=${i}_MERGED_CONTIGS_DD.fa tuc mid=99.9 minscaf=200; 
done < samp_list.txt
```


```python

```


```python

```

## Assembly Analysis

#### Gene prediction


```python
while read i; do echo "doing $i"; comics prodigal -p meta -i 
```

#### Gene annotation


```python

```

#### Functional analysis


```python

```


```python

```
















