## Align Reads To The Universal Reference Database
Direct alignment allows you to quickly get the entire community phylogeny, their genes, their gene functions, and normalized gene-read counts (for differential analysis). The only downside is any really distant unknown/unsequenced/novel organisms - their genes - do not show up. 

TBF, the novel orgs/genes don't really contribute much to functional/community analysis, since the whole point is we don't know what it is. The best you can do is try to bin the novel contigs and hope that either 1. they end up in a known organism bin, or 2. they are close enough to at least have common protein motifs - otherwise you won't know if the bins are complete, still just unknown. 

## Create the Universal Reference Database
You'll need to create the alignment and other reference databases, starting [here](https://github.com/TealFurnholm/Universal-Taxonomy-Database)


## Align the Reads
So far none of the alignment software that can handle a massive gene/protein database and does paired reads.<br>
So after doing read QC, just combine forward/reverse into a single .fastq file, deduplicate them, and align the reads.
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
>     done < samp_list.txt
