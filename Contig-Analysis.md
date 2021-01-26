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
>     cd MEC/src
>     while read i;
>         comics python mec.py -bam ../../${i}_MERGED_CONTIGS_DD_sorted.bam -i ../../${i}_MERGED_CONTIGS_DD.fa -o ../../${i}_MERGED_CONTIGS_COR.fasta
>         comics prodigal -p meta -i ${i}_MERGED_CONTIGS_COR.fasta -d ${i}_MERGED_CONTIGS_COR_GENES.fna
>         comics diamond blastx --query-cover 50 --top 0.5 --threads 40 --strand both -d URDB_PROT_REF.dmnd -q ${i}_MERGED_CONTIGS_COR_GENES.fna -o ${i}_GENESvsURDB.m8 -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp


>     done < file_list.txt;


# in perl script
3. Identify the origin (lowest common ancestor - because orthology) of each contig
4. Construct a whole community quantitative phylogeny
5. Remove residual human contigs
