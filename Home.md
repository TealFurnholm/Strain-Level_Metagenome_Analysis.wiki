# Welcome to my Metagenome analysis wiki!
Why strain level? I've done a lot of database building, software development, and testing other people's pipelines to improve the analysis outcomes for meta-NGS (transcriptomes and genomes). I've been working with both environmental and host (mouse & human) samples, and am working to make things as unified as possible, so people can compare across various studies.
 - Single-samples vs co-assembly: to avoid contig fragmentation due to strain heterogeneity
 - Multi-assembly: because different assemblers produce substantially different gene outcomes
 - Universal databases: to maximize the alignment-annotation of community functions and phylogeny
 - Community-driven streamlining of reference gene hits: using uniquely mapping reads, strain-specific genes, and minimum needed taxa to explain the data.
 - Using functional models created by the Universal Reference Databases to 

Here are the basic requirements, software and a list of samples (just the sample names, not the other xxx_stuff_fwd/rev.fastq.gz).

## 1. Set up your samp_list.txt
The pipeline is set up to run many samples listed in "samp_list.txt" through each step of the pipeline. 
The "samp_list.txt" is just the unique sample prefixes before the fwd/rev: **something_123_fwd.fastq** should be listed as **something_123**
#### Example of a samp_list.txt
control_1<br>
control_2<br>
control_3<br>
test_1<br>
test_2<br>
test_3<br>

## 2. Download Software
These are just **EXAMPLES** of how you download, the versions below will likely be out of date soon! Go to the actual project sites and get the latest versions of each of these.

#### download bbtools
```python
cd ~
wget https://sourceforge.net/projects/bbmap/files/BBMap_38.91.tar.gz;
tar -zxvf BBMap_38.91.tar.gz;
```

#### download spades
```python
wget https://github.com/ablab/spades/releases/download/v3.15.3/SPAdes-3.15.3-Linux.tar.gz;
tar -xzf SPAdes-3.15.3-Linux.tar.gz;
mv SPAdes-3.15.3-Linux/ SPADES/
```

#### download megahit
```python
wget https://github.com/voutcn/megahit/releases/download/v1.2.9/MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz
tar zvxf MEGAHIT-1.2.9-Linux-x86_64-static.tar.gz
mv MEGAHIT-1.2.9-Linux-x86_64-static/ MEGAHIT/
```

#### download diamond
```python
wget http://github.com/bbuchfink/diamond/releases/download/v2.0.11/diamond-linux64.tar.gz
tar xzf diamond-linux64.tar.gz
```

## Now proceed to [Read QC](https://github.com/TealFurnholm/Strain-Level_Metagenome_Analysis/wiki/Step-1.-Assembly#1-read-qc)