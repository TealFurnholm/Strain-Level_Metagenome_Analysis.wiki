# Contig error correction and QC
### Get MEC for misassembly correction
>     git clone https://github.com/bioinfomaticsCSU/MEC.git

### Align reads to merged assembly
Running MEC with multimapped reads revealed the largest number of misassemblies - and I'd rather err on the side of caution.
>     while read i;
>         comics bbmap ref=${i}_MERGED_CONTIGS_DD.fa out=${i}_MERGED_CONTIGS_DD.sam t=40 ambig=all cigar=f idfilter=0.99 minid=0.99 idtag=t printunmappedcount=t in1=${i}_1_CNHNR.fastq.gz in2=${i}_2_CNHNR.fastq.gz;  
>         samtools view -bShu ${i}_MERGED_CONTIGS_DD.sam | samtools sort -m 97G -@ 3 - ${i}_MERGED_CONTIGS_DD_sorted; samtools index ${i}_MERGED_CONTIGS_DD_sorted.bam;
>         rm ${i}_MERGED_CONTIGS_DD.sam;
>     done < file_list.txt;
### Analyze the contigs 
Put this perl script in the folder with your contigs: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/blob/master/AnnotateContigsB.pl
>     cd MEC/src
>     while read i;
>         comics python mec.py -bam ../../${i}_MERGED_CONTIGS_DD_sorted.bam -i ../../${i}_MERGED_CONTIGS_DD.fa -o ../../${i}_MERGED_CONTIGS_COR.fasta;
>         cd ../../;
>         comics prodigal -p meta -i ${i}_MERGED_CONTIGS_COR.fasta -d ${i}_MERGED_CONTIGS_COR_GENES.fna;
>         comics diamond blastx --query-cover 50 --top 0.5 --threads 40 --strand both -d URDB_PROT_REF.dmnd -q ${i}_MERGED_CONTIGS_COR_GENES.fna -o ${i}_GENESvsURDB.m8 -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp;
>         perl AnnotateContigsB.pl;
>     done < file_list.txt;


# OUTPUTS
Now you have the maximum information possible from your metagenome sample. Binning software causes you to lose 80% of your data.<br>
There are 3 outputs from the perl script:
1. CONTIG_GENE_INFO.txt: Has every gene, contig, contig cluster (overlapping contigs: from merging process), gene info & functions, gene, contig, and cluster phylogeny/LCA
2. SAMPLE_X.cyto: Contains the summary of the detected gene phylogenies in the sample, input for Cytoscape software to see the community tree & do quantitative comparisons between samples
3. SAMPLE_X_funcs.txt: Contains the summary of every function detected from all the genes, input for: https://github.com/TealFurnholm/-Omic_Functional_Analysis

