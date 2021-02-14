# First you need to QC your reads: trim, remove human, remove low entropy

### Prep and download
 ** You should be doing this in a unix/linux shell environment, not Windows, unless you want to install a VM
 * If you don't already have them on your system, install bbtools, perl, megahit, metaspades, and trimmomatic
 * Format your files so the names have forward as 1 and reverse as 2, examples: 
   - Control_T0_fwd.fastq and Control_T0_rev.fastq
   - Toxin_Day5_fwd.fastq.gz and Toxin_Day5_rev.fastq.gz
 * Get the human genome (even if you have environmental metagenome!!!)
>     wget ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/GRCh38.p13.genome.fa.gz
 * LIST the sample names only (Control_T0 and Toxin_Day5 from above) in a simple text file save as "file_list.txt"
>     #you are only getting the sample name so only need the forward read file names in the "ls" command
>     #add/remove the .gz from the "ls" command (below) if your samples are compressed or not
>      
>     #example1: if your sample names end in "_for.fastq.gz" and "_rev.fastq.gz"
>     ls *_for.fastq.gz > file_list.txt; 
>     perl -p -i -e 's/\_for\..*//g' file_list.txt;
>     #example2: if your sample names end in "_1.fastq" and "_2.fastq"
>     ls *_1.fastq > file_list.txt;
>     perl -p -i -e 's/\_.*//g' file_list.txt;

### Choose Read QC Protocol:
There are different sample sequencing strategies 
- many samples -> lots of multiplexing -> fewer reads per sample (<50M)
- fewer samples -> deep sequencing (100M+ reads)

If you did deep sequencing, or if your sample has low diversity, you'll end up with lots of duplicate reads that slow things down/cause problems. You could just split up the files with the "split" linux/unix shell command and put those in your "file_list.txt", you'll be merging the contigs later, so it won't matter. <br> OR <br> You could deduplicate the reads at the start.

### Option 1: Read QC WITH Read Deduplication
`
>     while read i;
>           do echo -n "doing $i ";
>           #trim reads
>           ** adjust the trim parameters as needed
>           comics TrimmomaticPE -threads 40 -summary ${i}_trim.log \
>           ${i}_fwd.fastq.gz ${i}_rev.fastq.gz \
>           ${i}_T_fwd.fastq.gz ${i}_TUNP_fwd.fastq.gz \
>           ${i}_T_rev.fastq.gz ${i}_TUNP_rev.fastq.gz \
>           ILLUMINACLIP:TruSeq3-PE.fa:2:30:10:1:true LEADING:3 TRAILING:3 MINLEN:50;
>           
>           #deduplicate reads
>           comics dedupe in=${i}_T_fwd.fastq.gz out=${i}_TDD_fwd.fastq.gz;
>           comics dedupe in=${i}_T_rev.fastq.gz out=${i}_TDD_rev.fastq.gz;
>            
>           #re-partner deduplicates and remove low-entropy/short repeat reads
>           # ** adjust the minimum_read_length as needed (default 100)
>           #Ex: perl RemoveDupAndLowEnt_pairs.pl X_fwd.fastq X_rev.fastq minimum_read_length out_fwd.fastq out_rev.fastq
>           perl RemoveDupAndLowEnt_pairs.pl ${i}_TDD_fwd.fastq.gz ${i}_TDD_rev.fastq.gz 100 ${i}_TDDNR_fwd.fastq.gz ${i}_TDDNR_rev.fastq.gz
>            
>           #remove human
>           comics bbmap minid=0.90 ref=GRCh38.p13.genome.fa.gz statsfile=${i}_mapNH.log \
>           in1=${i}_TDDNR_fwd.fastq.gz in2=${i}_TDDNR_rev.fastq.gz \
>           outu1=${i}_TDDNRNH_fwd.fastq.gz outu2=${i}_TDDNRNH_rev.fastq.gz;
> 
>           #clean-up old files
>           rm ${i}_*_TDDNR_*.fastq*;
>           rm ${i}_*_TDD_*.fastq*;
>           rm ${i}_*_TUNP_*.fastq*;
>     done < file_list.txt;




### Run the QC loop - goes sample by sample
** adjust the trim parameters as needed
`
>     while read i;
> 
>           do echo -n "doing $i ";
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

>           #remove human
>           comics bbmap minid=0.90 ref=GRCh38.p13.genome.fa.gz statsfile=${i}_mapNH.log \
>           in1=${i}_1_cleaned_paired.fastq.gz in2=${i}_2_cleaned_paired.fastq.gz \
>           outu1=${i}_1_CNH.fastq.gz outu2=${i}_2_CNH.fastq.gz;
>           
>           #remove low entropy
>           perl RemovePolyPairs.pl ${i}_1_CNH.fastq.gz ${i}_2_CNH.fastq.gz ${i}_1_CNHNR.fastq ${i}_2_CNHNR.fastq;
>           
> 
>           #clean-up old files
>           rm ${i}_*_TDDNR_*.fastq*;
>           rm ${i}_*_TDD_*.fastq*;
>           rm ${i}_*_TUNP_*.fastq*;
>     done < file_list.txt;


Now you have high quality reads for your assembly step.<br>
* NOTE1: _do not use these reads for read depth or expression/quantification_. Use your trimmed or raw reads.
* NOTE2: _do not normalized read depth_ - it worsens the assembly outcome. If you have lots of read depth, just split the files into 50 million read chunks. I have a script that will combine-merge the assemblies afterwards.
 
# Next Do Single-Sample Assembly:
Each software and even different settings outputs may contain thousands of different genes. I've tested a variety of settings and software and the two I've chosen seemed to give the top results for both environmental (lake) and human (skin) microbiomes. MetaSpades is slow, needs plenty of cores, and if your read number is very large (100's of millions) it may stall out. If that is so, see Note #2 (above).

### Run the assemblers:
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


### Merge The 2 Assemblies:
BBtools "dedupe" has bugs, so you have to run as below to get the contigs to match name/order in the graph.dot files.<br>
Get the perl script: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/blob/master/Contig_Merge-Overlap.pl 

>     while read i; 
>         do cat ${i}_MS_contigs.fasta ${i}_MH_contigs.fasta > multi_assembly_contigs.fasta;
>         comics dedupe in=multi_assembly_contigs.fasta out=MHMSDD_CONTIGS.fasta tuc mid=99.9 minscaf=200 rnc=f ngn=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=t mo=200 numaffixmaps=3 dot=graph1.dot overwrite=t;
>         comics dedupe in=MHMSDD_CONTIGS.fasta out=dedup2.fasta tuc e=10 rnc=t ngn=t fo c pc=t fmj=t rc=t cc=t fcc=t mst=f sort=length absorbcontainment=f mo=200 numaffixmaps=3 dot=graph2.dot overwrite=t;
>         comics dedupe in=dedup2.fasta out=dedup3.fasta tuc e=10 rnc=t numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 dot=graph3.dot overwrite=t;
>         comics dedupe in=dedup3.fasta out=dedup4.fasta tuc e=10 renameclusters=f numbergraphnodes=f fo c pc=t fmj=t rc=t cc=t fcc=t mst=f ordered=t absorbcontainment=f mo=200 numaffixmaps=3 dot=graph4.dot overwrite=t;
>         perl Contig_Merge-Overlap.pl ${i};
>         comics dedupe in=${i}_MERGED_CONTIGS.fa out=${i}_MERGED_CONTIGS_DD.fa tuc mid=99.9 minscaf=200;
>         mv ${i}_MERGED_CONTIGS_DD.fa ${i}_MERGED_CONTIGS.fa;
>     done < file_list.txt


# Last Do Co-Assembly:
If you are interested in capture more rare species do a co-assembly. I highly recommend you do a co-assembly per sample type, ex. combine healthy gut samples and assemble, combine diabetes gut samples and assemble. Assemblies suffer from lots of fragmentation due to similar strains, and it is better to not mix healthy and sick strains, which will 1. end up in the same bin later and 2. cause shorter contigs/fewer total genes.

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
>     target=100 min=3 prefilter &> TYPE_A_norm.log;
* Assemble
>     comics spades --meta --threads 40 --pe1-1 TYPE_A_1_NORM.fastq.gz --pe1-2 TYPE_A_2_NORM.fastq.gz -o TYPE_A_COA_METASPADES;
>     cp TYPE_A_COA_METASPADES/contigs.fasta TYPE_A_COA_CONTIGS.fasta; 