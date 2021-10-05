# Aligning Reads To The Universal Reference Database
Direct alignment allows you to quickly get the entire community phylogeny, their genes, their gene functions, and normalized gene-read counts (for differential analysis). The only downside is any really distant unknown/unsequenced/novel organisms - their genes - do not show up. 

TBF, the novel orgs/genes don't really contribute much to functional/community analysis, since the whole point is we don't know what it is. They don't show up in any of the hundreds of thousands of sequenced organisms, or 275M+ genes. The best you can do is try to bin the novel contigs and hope that either 1. they end up in a known organism bin, or 2. they are close enough to at least have common protein motifs - otherwise you won't know if the bins are complete, still just unknown. 

## 1. Create the Universal Reference Database
You'll need to create the alignment and other reference databases, starting [here](https://github.com/TealFurnholm/Universal-Taxonomy-Database)

## 2. QC the Reads
You'll need to trim and decontaminate the reads as described [here](https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/wiki/Step-1.-Assembly#2-read-qc)

## 3. Align the Reads
So far none of the alignment software that can handle a massive gene/protein database and does paired reads.<br>
So after doing read QC, just combine forward/reverse into a single .fastq file, deduplicate them, and align the reads.<br>
The perl script that does the analysis can be gotten [here](https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/blob/master/Get_Info_Matrix.pl)

```
     while read i; 
           do echo -n "doing $i ";
           cat ${i}_clean_fwd.fastq.gz ${i}_clean_rev.fastq.gz > ${i}_allreads.fastq.gz;
           comics dedupe in=${i}_allreads.fastq.gz out=${i}_allreads_dd.fastq;
           comics diamond blastx \
           -d UNIREF100_[month]_[year].dmnd \
           -q ${i}_allreads_dd.fastq \
           -o ${i}_allreads_vs_UR100.m8 \
           --top 0.5 --threads 20 --strand both \
           -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp;
           perl Get_Info_Matrix.pl -s sample_prefix -d /path/to/reference/databases/;
     done < samp_list.txt
```