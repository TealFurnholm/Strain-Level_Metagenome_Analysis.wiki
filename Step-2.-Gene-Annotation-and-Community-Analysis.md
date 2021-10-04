
#### *continue pipeline...*

## 6. Assembly Analysis
#### Gene Prediction and Abundance
Use prodigal to predict your coding genes/proteins. I tried several other software (GeneMark and Augustus) - because I really wanted the eukaryotes too. None of them did as well as Prodigal - all software produced thousands of distinct genes, even after clustering using Vsearch 95% identity. After spending months fixing the assembly problem - I gave up, Prodigal had the most complete protein predictions, and it predicts fungal genes (well at least Malassezia - which is what I was working with) so it won. You may feel free to figure out a better solution - Eukaryotes gene predictions are hard, until they figure out how to align proteins (AA) to contigs (DNA) like tblastn on a large (not-Blast) scale.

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


## 7. Gene-Contig Annotation
#### Create the Universal Reference Databases
You will need to create the Universal Reference Databases starting [here:](https://github.com/TealFurnholm/Universal-Taxonomy-Database/wiki)

#### Align predicted proteins to UniRef100:
 - NOTE: you can do your alignments while you are working on the database IF you download the UniRef100 first (see below) and IF you have enough cores/memory to spare.

```python
wget -N https://ftp.uniprot.org/pub/databases/uniprot/uniref/uniref100/uniref100.fasta.gz;
~/diamond makedb --in uniref100.fasta.gz -d UNIREF100_[month]_[year];  
#
#NOTE: Rename the -d UNIREF100_xxx to whatever YOUR month & year is !!
#
while read i; do echo "doing $i"; 
    ~/diamond blastp -d UNIREF100_[month]_[year].dmnd -q ${i}_PROTEINS.faa -o ${i}_PROTS.m8 --un ${i}_PROTS_NA.faa --query-cover 50 --top 0.5 --threads 10 --strand both -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp;
done < samp_list.txt;
```
#### Combine all the metagenome data - Annotate the Contigs
Download the script [here](https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/blob/master/AnnotateContigs.pl)
This script takes all those bbmap read alignments and diamond alignments and all the annotations from the Universal Reference databases and 

## 8. Primary Analysis Outputs:
1. **sample_CONTIG_GENE_INFO_[month]_[year].txt** - all the gene/contig functional and taxonomic assignments, RPKM, length, complete/not proteins...etc
2. **sample_COMMUNITY_PHYLOGENY_[month]_[year].cyto** - the community structure, designed to be graphed in Cytoscape
3. **sample_COMMUNITY_FUNCTIONS_[month]_[year].txt** - all the community function ids with their gene counts, sum gene RPKMs, organism LCA...etc
4. **sample_TRANSPORTER_[month]_[year].txt** - every compound that has a transporter, plus is a reactant and/or product (ex microbial feeding)
5. **sample_INTERACTION_MATRIX_[month]_[year].txt** - pairwise summary of all compounds for all strains that produce->export->import->utilize compounds



