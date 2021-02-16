## ! Wiki is useable but under construction as of 2-15-21, this message will disappear once I have everything perfected!!

### Here is my mixed approach pipeline utilizing novel and published software in order to get the most accurate results and highest quality bins as possible.

The process is going to feel familiar if you've done metagenomic analysis before:
1. Assembly: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/wiki/Assembly
2. Contig-level gene analysis: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/wiki/Contig-Analysis
3. Creating MAGs: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/wiki/Create-Bins
4. Community and Functional analysis:

### SOFTWARE REQUIREMENTS
 ** You should be doing this in a unix/linux shell environment, not Windows, unless you want to install a VM
 * If you don't already have them on your system, install 
   - trimmomatic: http://www.usadellab.org/cms/?page=trimmomatic
   - bbtools: https://sourceforge.net/projects/bbmap/
   - diamond: https://github.com/bbuchfink/diamond
   - perl: https://www.perl.org/get.html
   - megahit: https://github.com/voutcn/megahit
   - spades: https://github.com/ablab/spades
   - quast: http://quast.sourceforge.net/quast
   - metabat: https://bitbucket.org/berkeleylab/metabat/src/master/
 * You'll also need to grab all the scripts and template files: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/archive/master.zip
 * Get the human genome (even if you have environmental metagenome!!!)
>     wget ftp://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_36/GRCh38.p13.genome.fa.gz
