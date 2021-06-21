# Metagenome Pipeline
If you are looking for a publication for reassurance that I'm not leading you astray, this pipeline is very similar to ATLAS: https://link.springer.com/article/10.1186/s12859-020-03585-4. The difference include: 
1. I use both Metaspades and Megahit (not either/or) then merge-overlap the contigs, see [metagenome assembly](https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/wiki/1.-Assembly). 
2. I've also simplified-combined the community function & taxonomy analysis using my special Universal Database and in house perl/R scripts, and 
3. I have a different binning process - including novel binning software and using re-assembly/re-binning to get more complete/clean bins
#### * All of the perl scripts and ancillary files are found here:  https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline
#### ** I personally prefer not to have it all just going in a single big loop, but you can combine all the individual steps into a single while loop and "set it and forget it".
<br>


## 1. Read QC
#### Deduplication
```python
while read i; do echo "doing $i"; perl DedupPairs.pl ${i}_fwd.fastq ${i}_rev.fastq ${i}_dd_fwd.fastq.gz ${i}_dd_rev.fastq.gz; done < samp_list.txt;
```

#### Adapter removal
```python
while read i; do echo "doing $i"; TrimmomaticPE -threads 40 -summary ${i}_trim.log ${i}_dd_fwd.fastq.gz ${i}_dd_rev.fastq.gz ${i}_ddtr_fwd.fastq.gz ${i}_ddtr_unpaired_fwd.fastq.gz ${i}_ddtr_rev.fastq.gz ${i}_ddtr_unpaired_rev.fastq.gz ILLUMINACLIP:teal_adapters.fa:2:30:10:1:true SLIDINGWINDOW:4:15 MINLEN:50; done < samp_list.txt;
```

#### PhiX - human - spike-in removal
```python
while read i; do echo "doing $i"; bbmap.sh in1=${i}_ddtr_fwd.fastq.gz in2=${i}_ddtr_rev.fastq.gz outu1=${i}_ddtrnh_fwd.fastq.gz outu2=${i}_ddtrnh_rev.fastq.gz t=20 ref=contaminants.fa.gz path=CONTAM_REF 1>${i}_contrem.txt 2>&1; done < samp_list.txt;
```

#### Low entropy removal
```python
while read i; do echo "doing $i"; perl RemovePolyPairs.pl ${i}_ddtrnh_fwd.fastq.gz ${i}_ddtrnh_rev.fastq.gz 50 ${i}_ddtrnhnp_fwd.fastq.gz ${i}_ddtrnhnp_rev.fastq.gz; done < sample_list.txt
```

<br>

## 2. Double Read Assembly
#### Metaspades
```python
while read i; do echo "doing $i"; metaspades -t 40 -m 1500 -o MS_${i} -1 ${i}_ddtrnhnp_fwd.fastq.gz -2 ${i}_ddtrnhnp_rev.fastq.gz; done < samp_list.txt
```

#### Megahit
```python
while read i; do echo "doing $i"; megahit -t 20 --presets meta-sensitive -1 ${i}_ddtrnhnp_fwd.fastq.gz -2 ${i}_ddtrnhnp_rev.fastq.gz -o MH_${i}; done < samp_list.txt
```

#### Merge-Overlap Contigs
```python
while read i; do 
    echo "doing $i"; 

    #concatenate and clean up contig names:
    cat MH_${i}/final.contigs.fa MS_${i}/contigs.fasta > ${i}_multi_assembly_contigs.fa;

    #Using BBtools "dedupe" software
    #first remove containments and duplicates at a high stringency 99.9% ID
    dedupe.sh in=${i}_multi_assembly_contigs.fa out=${i}_dedup1.fa tuc mid=99.9 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=t mo=200 numaffixmaps=3 overwrite=t;

    #now run with low stringency (allows <= 10nt indels) and let it correct overlap
    dedupe.sh in=${i}_dedup1.fa out=${i}_dedup2.fa tuc e=10 rnc=t ngn=t fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t;

    #now run again rename clusters with corrected and ordered overlaps
    dedupe.sh in=${i}_dedup2.fa out=${i}_dedup3.fa tuc e=10 rnc=t numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t;

    #now run again without rename and ordered so graph.dot file matches
    dedupe.sh in=${i}_dedup3.fa out=${i}_dedup4.fa tuc e=10 renameclusters=f numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 dot=${i}_graph4.dot overwrite=t;

    #remove unneeded files
    rm ${i}_dedup1.fa ${i}_dedup2.fa ${i}_dedup3.fa;

    # overlap contigs
    perl Merge_Contigs.pl ${i};

    #dedupe the output
    dedupe.sh in=${i}_MERGED_CONTIGS.fa out=${i}_MERGED_CONTIGS_DD.fa tuc mid=99.9 minscaf=200;
done < samp_list.txt;
```

#### Contig Alignment and Correction
```python
git clone https://github.com/bioinfomaticsCSU/MEC.git
cd MEC/src
while read i; do 
    echo "doing $i"; 
    
    # ALIGN READS 1 #
    bbmap.sh ref=${i}_MERGED_CONTIGS_DD.fa path=${i} t=40 ambig=rand cigar=f maxindel=100 pairlen=600 idfilter=0.999 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1=${i}_ddtrnh_fwd.fastq in2=${i}_ddtrnh_rev.fastq out=${i}_MERGED_CONTIGS_DD.sam;
    samtools view -bShu ${i}_MERGED_CONTIGS_DD.sam | samtools sort -m 97G -@ 3 - ${i}_MERGED_CONTIGS_DD_sorted; 
    samtools index ${i}_MERGED_CONTIGS_DD_sorted.bam;
    rm ${i}_MERGED_CONTIGS_DD.sam;

    # RUN MEC #
    python mec.py -bam ${i}_MERGED_CONTIGS_DD_sorted.bam -i ${i}_MERGED_CONTIGS_DD.fa -o ${i}_MERGED_CONTIGS_COR.fasta;
    rm ${i}_MERGED_CONTIGS_DD_sorted.bam;
done < samp_list.txt;
```

<br>

## 3. Assembly Analysis
#### Gene prediction
```python
while read i; do echo "doing $i"; 
    prodigal -p meta -i ${i}_MERGED_CONTIGS_COR.fasta -a ${i}_PROTEINS.faa -d ${i}_GENES.fna; 
    comics bbmap t=20 ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t ref=${i}_GENES.fna path=${i} in1=../${i}_dd_fwd.fastq.gz in2=../${i}_dd_rev.fastq.gz rpkm=${i}_READSvsGENES.rpkm 1>>${i}_readmapping.log 2>&1;
    comics bbmap t=20 ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t 32bit=t ref=${i}_MERGED_CONTIGS_COR.fasta path=${i} in1=../${i}_dd_fwd.fastq.gz in2=../${i}_dd_rev.fastq.gz outm=${i}_READSvsCONTIGS.sam rpkm=${i}_READSvsCONTIGS.rpkm 1>>${i}_readmapping.log 2>&1;
#COMPRESS SAM FILE FOR LATER RE-ASSEMBLY
    gzip ${i}_READSvsCONTIGS.sam;
done < samp_list.txt;
```

#### Gene annotation
```python
while read i; do echo "doing $i"; 
    comics diamond blastx -d /geomicro/data2/tealfurn/URDB/UNIPROT/uniref100.dmnd -q ${i}_GENES.fna -o ${i}_GENES.m8 --query-cover 50 --top 0.5 --threads 20 --strand both -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp;
    grep -oP "^\S+" ${i}_GENES.m8 | sort -u >> ALL_GENES_LIST.txt; 
done < samp_list.txt;

#GET GENE INFO FROM URDB
#** I just create a single GENE_LIST for all my samples as a subset from my universal database, so I don't have dozens of HUGE gene info files.
#If you have different projects/sample types, you of course can just rename ALL_GENES_LIST.txt to whatever suits each type.
while read i; do echo "doing $i"; grep -oP "CLID.\d+" ${i}_GENES.m8 | sort -u >> ALL_GENES_LIST.txt; done < samp_list.txt;
sort -u ALL_GENES_LIST.txt > tmp.txt; 
mv tmp.txt ALL_GENES_LIST.txt;
zcat URDB_MAY_2019.txt.gz | awk 'NR==FNR {a[$1]++; next} $1 in a' ALL_GENES_LIST.txt - > ALL_GENES_INFO.txt;
awk -F'\t' '{print ">"$1"\n"$24}' ALL_GENES_INFO.txt > ALL_GENE_INFO.fasta;

# ALIGN READS TO GENES AND CONTIGS (quantitative - use unmodified reads)
while read i; do echo "doing $i"; 

    bbmap.sh t=20 ambig=all cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t ref=${i}_GENES.fna path=${i} in1=${i}_fwd.fastq in2=${i}_rev.fastq rpkm=${i}_READSvsGENES.rpkm;

    bbmap.sh t=20 ambig=all 32bit=t cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t ref=${i}_MERGED_CONTIGS_COR.fa path=${i} in1=${i}_fwd.fastq in2=${i}_rev.fastq outm=${i}_READSvsCONTIGS.sam rpkm=${i}_READSvsCONTIGS.rpkm;

done < samp_list.txt
```




