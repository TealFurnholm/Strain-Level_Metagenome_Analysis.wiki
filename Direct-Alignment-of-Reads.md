## Deduplicate All Reads
comics dedupe in=ALL_CNHNR_READS.fastq out=ALL_TNHNR_READS_DD4MUSCATO.fastq

## Align Reads To The Universal Reference Gene Database
This has 2 purposes, from the output you can grab all potential gene matches from the universal database so you can use later (faster).
Also, if you run the perl script, you can get:
1. the gene-read counts for differential analysis
2. the community phylogenetic summary/tree for use with Cytoscape (.cyto) software
3. the function summary - with gene and read counts and phylogeny/LCA per function id
> comics diamond blastx \
> -d /geomicro/data2/tealfurn/MUSCATO/URDB_PROT_REF.dmnd \
> -q ALL_TNHNR_READS_DD4MUSCATO.fastq \
>  -o ALL_TNHNR_READSvsURDB.m8 \
> --top 0.5 --threads 20 --strand both \
> -f 6 qseqid qlen sseqid slen qstart qend sstart send evalue pident mismatch qcovhsp scovhsp