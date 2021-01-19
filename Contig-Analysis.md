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
### Run MEC 
>     cd MEC/src
>     while read i;
>         comics python mec.py -bam ../../${i}_MERGED_CONTIGS_DD_sorted.bam -i ../../${i}_MERGED_CONTIGS_DD.fa -o ../../${i}_MERGED_CONTIGS_COR.fasta
>     done < file_list.txt;


2. Get the genes
2. Align genes to Universal Database
3. Identify the origin (lowest common ancestor - because orthology) of each contig
4. Construct a whole community quantitative phylogeny
5. Remove residual human contigs
