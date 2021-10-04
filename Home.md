# Metagenome Pipeline
If you are looking for a publication for reassurance that I'm not leading you astray, this pipeline is very similar to ATLAS: https://link.springer.com/article/10.1186/s12859-020-03585-4. The difference include: 
1. I use both Metaspades and Megahit (not either/or) then merge-overlap the contigs. 
2. I've also simplified-combined the community function & taxonomy analysis using my special Universal Database and in house perl/R scripts 
3. I have a different binning process - including novel binning software and using re-assembly/re-binning to get more complete/clean bins


# DOWNLOAD TOOLS
These are just **EXAMPLES** of how you download, the versions below will likely be out of date soon! Go to the actual project sites and get the latest versions of each of these.

#download bbtools
```python
cd ~
wget https://sourceforge.net/projects/bbmap/files/BBMap_38.91.tar.gz;
tar -zxvf BBMap_38.91.tar.gz;
```

#download spades
```python
wget https://github.com/ablab/spades/releases/download/v3.15.3/SPAdes-3.15.3-Linux.tar.gz;
tar -xzf SPAdes-3.15.3-Linux.tar.gz;
mv SPAdes-3.15.3-Linux/ SPADES/
```

#download megahit
```python
wget https://github.com/voutcn/megahit/releases/download/v1.2.9/MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz
tar zvxf MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz
mv MEGAHIT-1.2.9-Linux-x86_64-static/ MEGAHIT/
```

#download diamond
```python
wget http://github.com/bbuchfink/diamond/releases/download/v2.0.11/diamond-linux64.tar.gz
tar xzf diamond-linux64.tar.gz
```

## 1. Read QC
#### Deduplication
```python
while read i; 
    do echo "doing $i";
    echo "rename files to standard";
    cp ${i}_R1_*.gz ${i}_fwd.fq.gz;
    cp ${i}_R2_*.gz ${i}_rev.fq.gz;
    ~/bbmap/dedupe.sh in1=${i}_fwd.fq.gz in2=${i}_rev.fq.gz out=${i}_BBDD_IL.fq.gz 1>${i}_dedup.log 2>&1;
    rm ${i}_fwd.fq.gz;
    rm ${i}_rev.fq.gz;
done < samp_list.txt
```

#### Remove contaminant reads
These scripts remove reads that will cause a poor assembly.<br>
Download the spike-in sequences [here](https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/blob/master/spike-ins.fa).<br>
Download the perl script [here](https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/blob/master/RemovePolyPairs.pl).<br>

Remove human contamination -- *even if an environmental sample!!*
 - human contamination is widespread and causes lots of false-positives
 - if you have another host (eg mouse-gut) download its genome, make sure its gzipped, and concatenate to the contaminants fasta (see below)
    - ``` cat other_genome.gz >> contaminants.fa.gz```

If you want to assemble a human genome later, grab your human sequences by adding outu=${i}_human_reads.fa.gz to the contaminant removal step below, assemble using any of the many existing pipelines, [example](https://www.nature.com/articles/s41587-020-00747-w).

```python
mkdir READS;
wget -O contaminants.fa.gz http://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_38/GRCh38.p13.genome.fa.gz;
#cat other_host_genome.gz >> contaminants.fa.gz
while read i; 
    do echo "doing $i trim reads";
    ~/bbmap/bbduk.sh -Xmx1g in=${i}_BBDD_IL.fq.gz out1=${i}_ddtr_fwd.fq.gz out2=${i}_ddtr_rev.fq.gz t=20 minlen=50 qtrim=rl trimq=15 ref=~/bbmap/resources/adapters.fa path=./adapt/ ktrim=r k=23 mink=11 hdist=1 1>${i}_trim.log 2>&1;
    echo "doing $i spike-in removal";
    ~/bbmap/bbduk.sh -Xmx1g in1=${i}_ddtr_fwd.fq.gz in2=${i}_ddtr_rev.fq.gz outu1=${i}_dcon_fwd.fastq.gz outu2=${i}_dcon_rev.fastq.gz t=20 ref=spike-ins.fa path=./spike/ k=31 hdist=1 1>${i}_dcon.log 2>&1;
    echo "doing $i remove contaminants";
    ~/bbmap/bbmap.sh in1=${i}_dcon_fwd.fastq.gz in2=${i}_dcon_rev.fastq.gz outu1=${i}_nh_fwd.fastq.gz outu2=${i}_nh_rev.fastq.gz t=20 fast=t ref=contaminants.fa.gz path=./host/ 1>${i}_remhst.log 2>&1;
    perl RemovePolyPairs.pl ${i}_nh_fwd.fastq.gz ${i}_nh_rev.fastq.gz 50 ./READS/${i}_clean_fwd.fastq.gz ./READS/${i}_clean_rev.fastq.gz;
    rm ${i}_BBDD_IL.fq.gz;
    rm ${i}_ddtr_fwd.fq.gz;
    rm ${i}_ddtr_fwd.fq.gz;
    rm ${i}_dcon_fwd.fastq.gz;
    rm ${i}_dcon_rev.fastq.gz;
done < samp_list.txt
```

<br>

## 2. Double Read Assembly
#### Metaspades
```python
mkdir ASSEMBLIES;
cd ASSEMBLIES;
while read i; 
    do echo "doing $i"; 
    ~/SPADES/bin/metaspades.py -t 20 -1 ../READS/${i}_clean_fwd.fastq.gz -2 ../READS/${i}_clean_rev.fastq.gz -o MS_${i};
    do cp MS_${i}/contigs.fasta MS_${i}_contigs.fa; 
    rm -r MS_${i}/;
done < samp_list.txt;
```

#### Megahit
```python
while read i; 
    do echo "doing $i"; 
    ~/MEGAHIT/bin/megahit -t 20 --presets meta-sensitive -m 0.5 -1 ../READS/${i}_clean_fwd.fastq.gz -2 ../READS/${i}_clean_rev.fastq.gz -o MH_${i}; 
    cp MH_${i}/final.contigs.fa MH_${i}_contigs.fa;
    rm -r MH_${i}/;
done < samp_list.txt;
```

#### Merge-Overlap Contigs
Obtain the merge-overlap assemblies perl script [here](https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/blob/master/Merge_Contigs.pl)
```python
while read i; do  
    echo "doing $i";     
    cat MH_${i}_contigs.fa MS_${i}_contigs.fa > ${i}_ma_contigs.fa;    
    ~/bbmap/dedupe.sh in=${i}_ma_contigs.fa out=${i}_dedup1.fa tuc mid=99 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=t mo=200 numaffixmaps=3 overwrite=t;
    ~/bbmap/dedupe.sh in=${i}_dedup1.fa out=${i}_dedup2.fa tuc mid=99 minscaf=200 rnc=t ngn=t fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t;
    ~/bbmap/dedupe.sh in=${i}_dedup2.fa out=${i}_dedup3.fa tuc mid=99 minscaf=200 rnc=t ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t;
    ~/bbmap/dedupe.sh in=${i}_dedup3.fa out=${i}_dedup4.fa tuc mid=99 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 overwrite=t dot=${i}_graph4.dot;
    perl Merge_ContigsZ.pl ${i} 99;
    ~/bbmap/dedupe.sh in=${i}_MERGED_CONTIGS.fa out=${i}_MCDD.fa t=20 tuc mid=99 minscaf=200 overwrite=f;
done < samp_list.txt
```

#### Contig Alignment and Correction
```python
git clone https://github.com/bioinfomaticsCSU/MEC.git
cd MEC/src
while read i; do 
    echo "doing $i"; 
    
    # ALIGN READS 1 #
    bbmap.sh ref=${i}_MCDD.fa path=${i} t=20 ambig=rand cigar=f maxindel=100 pairlen=600 idfilter=0.999 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1=../../../READS/${i}_clean_fwd.fastq.gz in2=../../../READS/${i}_clean_rev.fastq.gz out=${i}_MCDDvREADS.sam;
    samtools view -bShu ${i}_MCDDvREADS.sam | samtools sort -m 97G -@ 3 - ${i}_MCDDvREADS_sorted; 
    samtools index ${i}_MCDDvREADS_sorted.bam;
    rm ${i}_MCDDvREADS.sam;

    # RUN MEC #
    python mec.py -bam ${i}_MCDDvREADS_sorted.bam -i ../../${i}_MCDD.fa -o ../../${i}_MCDD_COR.fa;
    rm ${i}_MCDDvREADS_sorted.bam;
    mv ../../${i}_MCDD_COR.fa ../../${i}_MCDD.fa;
done < samp_list.txt;
```

<br>

## 3. Assembly Analysis
#### Gene Prediction and Abundance
```python
cd ../../../;
mkdir GENES;
mkdir ../GENES/;
cd ../GENES/;
while read i; do echo "doing $i"; 
    comics prodigal -p meta -i ../ASSEMBLIES/${i}_MCDD.fa -a ${i}_PROTEINS.faa -d ${i}_GENES.fna;
    ~/bbmap/bbmap.sh t=10 ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1=../READS/${i}_clean_fwd.fastq.gz in2=../READS/${i}_clean_rev.fastq.gz path=${i} ref=${i}_GENES.fna rpkm=${i}_READSvsGENES.rpkm 1>>${i}_readmapping.log 2>&1;
    ~/bbmap/bbmap.sh t=10 ambig=random cigar=f maxindel=100 pairlen=600 minid=0.999 idtag=t printunmappedcount=t overwrite=t in1=../READS/${i}_clean_fwd.fastq.gz in2=../READS/${i}_clean_rev.fastq.gz path=${i} ref=../ASSEMBLIES/${i}_MCDD.fa rpkm=${i}_READSvsCONTIGS.rpkm 32bit=t outm=${i}_READSvsCONTIGS.sam 1>>${i}_readmapping.log 2>&1;
    gzip ${i}_READSvsCONTIGS.sam;
done < samp_list.txt;
```


# GENE ANNOTATION
You will need to create the Universal Reference Databases found here:
* https://github.com/TealFurnholm/Universal-Taxonomy-Database
* https://github.com/TealFurnholm/Universal_Biological_Functions_Database
* https://github.com/TealFurnholm/Universal_Microbiomics_Alignment_Database

```python
while read i; do echo "doing $i"; 
    ~/diamond blastp -d UNIREF100_[month]_[year].dmnd -q ${i}_PROTEINS.faa -o ${i}_PROTS.m8 --un ${i}_PROTS_NA.faa --query-cover 50 --top 0.5 --threads 10 --strand both -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp;
done < samp_list.txt;
```


