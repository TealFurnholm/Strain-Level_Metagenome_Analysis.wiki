## Align Reads To The Universal Reference Gene Database
This has 2 purposes, from the output you can grab all potential gene matches from the universal database so you can use later (faster). And you can directly/quickly get the entire community phylogeny, their genes, their gene functions .. all with all the normalized read and alignment data.

## Combine and Deduplicate All Reads
None of the alignment software that can handle my massive gene database does paired reads. So after doing read QC, just combine them into a single fastq file, deduplicate them, and align the reads.

>     while read i; 
>           do echo -n "doing $i ";
>           cat ${i}_TNHNR_fwd.fastq.gz ${i}_TNHNR_rev.fastq.gz > ${i}_allreads.fastq.gz;
>           comics dedupe in=${i}_allreads.fastq.gz out=${i}_allreads_dd.fastq;
>           comics diamond blastx \
>           -d /geomicro/data2/tealfurn/MUSCATO/URDB_PROT_REF.dmnd \
>           -q ${i}_allreads_dd.fastq \
>           -o ${i}_allreads_vs_URDB.m8 \
>           --top 0.5 --threads 20 --strand both \
>           -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp;
>           perl Get_Info_Matrix.pl ${i}_allreads_vs_URDB.m8 ${i};
>     done < file_list.txt
