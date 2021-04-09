# First you need to QC your reads: trim, remove human, remove low entropy

### FORMAT SAMPLE NAMES AND LIST
 * Format your sequencing files so the names have forward as 1 and reverse as 2, examples: 
   - Control_T0_fwd.fastq and Control_T0_rev.fastq
   - Toxin-Day5_fwd.fastq.gz and Toxin-Day5_rev.fastq.gz
 * LIST the sample names each on a new line in a simple text file, save as "file_list.txt"
   - Examples:
     <br>Control_T0
     <br>Control_T5
     <br>Toxin-10mM_T0
     <br>Toxin-10mM_T5

**NOTE: If you did deep sequencing, having >80M reads per sample, it will cause problems.
Split up the files to ~50M reads per file (eg. with the "split" command), and put those in your "file_list.txt". You'll be merging the contigs later, so it won't matter. Make sure you put an "_" between the sample name and the split number.
   - Examples:
     <br>Sample1_T0_sp1 
     <br>Sample1_T0_sp2
     <br>Zinc1_T0_a 
     <br>Zinc1_T0_b
     <br>Zinc1_T0_c

### DO READ QC
>     while read i;
>           do echo -n "doing $i ";
>            
>           #trim reads
>           ** adjust the trim parameters as needed
>           comics TrimmomaticPE -threads 40 -summary ${i}_trim.log \
>           ${i}_fwd.fastq.gz ${i}_rev.fastq.gz \
>           ${i}_T_fwd.fastq.gz ${i}_TUNP_fwd.fastq.gz \
>           ${i}_T_rev.fastq.gz ${i}_TUNP_rev.fastq.gz \
>           ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:1:true LEADING:3 TRAILING:3 MINLEN:50;
>            
>           #remove human
>           comics bbmap minid=0.90 ref=GRCh38.p13.genome.fa.gz statsfile=${i}_mapNH.log \
>           in1=${i}_T_fwd.fastq.gz in2=${i}_T_rev.fastq.gz \
>           outu1=${i}_TNH_fwd.fastq.gz outu2=${i}_TNH_rev.fastq.gz;
>           
>           #remove low entropy
>           perl RemovePolyPairs.pl ${i}_TNH_fwd.fastq.gz ${i}_TNH_rev.fastq.gz 100 ${i}_TNHNR_fwd.fastq.gz ${i}_TNHNR_rev.fastq.gz;
>           
>           #clean-up old files
>           rm ${i}_*_TNH_*.fastq*;
>           rm ${i}_*_TUNP_*.fastq*;
>     done < file_list.txt;

Now you have high quality reads for your assembly step.<br>
* NOTE1: _do not use these reads for read depth or expression/quantification_. Use your trimmed or raw reads.
* NOTE2: _do not normalized read depth_ - it worsens the assembly outcome. If you have lots of read depth, just split the files into 50 million read chunks. I have a script that will combine-merge the assemblies afterwards.
 
# Next Do Single-Sample Assembly:
Each software and even different settings outputs may contain thousands of different genes. I've tested a variety of settings and software and the two I've chosen seemed to give the top results for both environmental (lake) and human (skin) microbiomes. MetaSpades is slow, needs plenty of cores, and if your read number is very large (100's of millions) it may stall out. If that is so, see Note #2 (above).

### RUN THE ASSEMBLERS:
* METASPADES v3.13.0
>     while read i; 
>         do comics spades --meta --threads 40 \
>         --pe1-1 ./CLEAN_READS/${i}_1_CNHNR.fastq.gz \
>         --pe1-2 ./CLEAN_READS/${i}_2_CNHNR.fastq.gz \
>         -o ${i}_CNHNR_METASPADES; 
>         cp ${i}_CNHNR_METASPADES/contigs.fasta ${i}_MS_contigs.fasta;
>     done < file_list.txt

* MEGAHIT v1.1.3
>     while read i; 
>         do comics megahit -t 40 --no-local \
>             -1 ./CLEAN_READS/${i}_1_CNHNR.fastq.gz \
>             -2 ./CLEAN_READS/${i}_2_CNHNR.fastq.gz \
>             -o ${i}_CNHNR_MEGAHIT_NOLOCAL;
>             cp ${i}_CNHNR_MEGAHIT_NOLOCAL/final.contigs.fa ${i}_MH_contigs.fasta;
>     done < file_list.txt


### MERGE THE ASSEMBLIES:
BBtools "dedupe" has bugs, so you have to run as below to get the contigs to match name/order in the graph.dot files.<br>
Get the perl script: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/blob/master/Contig_Merge-Overlap.pl 
** If you split the files, switch back to the pre-split file names in the file_list.txt, that way all the sample's assemblies will be merged.
>     while read i; 
>         do cat ${i}_*MS_contigs.fasta ${i}_*MH_contigs.fasta > multi_assembly_contigs.fasta;
>         comics dedupe in=multi_assembly_contigs.fasta out=MHMSDD_CONTIGS.fasta tuc mid=99.9 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=t mo=200 numaffixmaps=3 dot=graph1.dot overwrite=t;
>         comics dedupe in=MHMSDD_CONTIGS.fasta out=dedup2.fasta tuc e=10 rnc=t ngn=t fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=f mo=200 numaffixmaps=3 dot=graph2.dot overwrite=t;
>         comics dedupe in=dedup2.fasta out=dedup3.fasta tuc e=10 rnc=t numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 dot=graph3.dot overwrite=t;
>         comics dedupe in=dedup3.fasta out=dedup4.fasta tuc e=10 renameclusters=f numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 dot=graph4.dot overwrite=t;
>         perl Contig_Merge-Overlap.pl ${i};
>         comics dedupe in=${i}_MERGED_CONTIGS.fa out=${i}_MERGED_CONTIGS_DD.fa tuc mid=99.9 minscaf=200;
>         mv ${i}_MERGED_CONTIGS_DD.fa ${i}_MERGED_CONTIGS.fa;
>     done < file_list.txt


# Last Do Co-Assembly:
If you are interested in capture more rare species do a co-assembly. I _highly recommend_ you do a co-assembly _per sample type_, ex. combine healthy gut samples and assemble, combine diabetes gut samples and assemble. Assemblies suffer from lots of fragmentation due to similar strains, and it is better to not mix healthy and sick strains, which will 1. end up in the same bin later anyway and 2. cause shorter contigs/fewer total genes.

* While MegaHit is much faster, but it performs poorly with co-assemblies compared to metaspades (get it right now before you put a ton of time into this!). The literature backs this up: https://academic.oup.com/bib/article/21/3/777/5371422
* You'll note for the co-assembly I do normalize read depth - you have to at this point because of sheer read redundancy and size.
* Put each condition's sample names into a file (eg. TYPE_A_SAMPS.txt) as before, change this file name (eg TYPE_A) in the code blocks below <br>
* Combine sample reads
>     while read q; 
>         do echo $q; 
>         cat ${q}_1_CNHNR.fastq.gz >> TYPE_A_1.fastq.gz; 
>         cat ${q}_2_CNHNR.fastq.gz >> TYPE_A_2.fastq.gz; 
>     done < TYPE_A_SAMPS.txt;
* Normalize depth
>     comics bbnorm in1=TYPE_A_1.fastq.gz in2=TYPE_A_2.fastq.gz \
>     out1=TYPE_A_1_NORM.fastq.gz out2=TYPE_A_2_NORM.fastq.gz \
>     target=20 min=3 prefilter &> TYPE_A_norm.log;
* Assemble
>     comics spades --meta --threads 40 --pe1-1 TYPE_A_1_NORM.fastq.gz --pe1-2 TYPE_A_2_NORM.fastq.gz -o TYPE_A_COA_METASPADES;
>     cp TYPE_A_COA_METASPADES/contigs.fasta TYPE_A_COA_CONTIGS.fasta; 