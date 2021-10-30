# Things to know:
I STRONGLY RECOMMEND that if you MUST do co-assembly, do it by sample type. Assemblies only get worse/more fragmented the more strains you mix together, so at least only mix together strains adapted to the same condition. 
* There is also an [alternative binning approach](https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/wiki/3.-Primary-Bins-and-Re-Assembly)
* While MegaHit is much faster, but it performs poorly with co-assemblies compared to metaspades. 
The literature backs this up: https://academic.oup.com/bib/article/21/3/777/5371422
* If you choose MegaHit use "--presets meta-sensitive" settings.
* You'll note for the co-assembly I do normalize read depth - you have to at this point because of sheer read redundancy and size.
# Process
* Put **_a single condition's_** sample names into samp_list.txt
### Combine sample reads
>     while read q; 
>         do echo $q; 
>         cat ${q}_ddtrnhnp_fwd.fastq.gz >> ${q}_allqcfwd.fastq.gz; 
>         cat ${q}_ddtrnhnp_rev.fastq.gz >> ${q}_allqcrev.fastq.gz; 
>     done < samp_list.txt;
### Normalize depth
>     bbnorm.sh in1=${q}_allqcfwd.fastq.gz in2=${q}_allqcrev.fastq.gz out1=${q}_allqcfwd_NORM.fastq.gz out2=${q}_allqcrev_NORM.fastq.gz target=20 min=3 prefilter &> ${q}_allqcnorm.log;
### Assemble
>     spades --meta --threads 40 --pe1-1 ${q}_allqcfwd_NORM.fastq.gz --pe1-2 ${q}_allqcrev_NORM.fastq.gz -o ${q}_COA_METASPADES;
>     cp ${q}_COA_METASPADES/contigs.fasta ${q}_COA_CONTIGS.fasta; 