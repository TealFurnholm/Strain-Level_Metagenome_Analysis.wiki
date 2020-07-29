** PAGE IS UNDER CONSTRUCTION **

Here is my mixed approach pipeline utilizing novel and published software in order to get the most accurate results and highest quality bins as possible.

First: Problems with metagenomics, DON'T skip this!
https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/wiki/Metagenomics-is-Borked

Then I'll cover:
1. Assembly: https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/wiki/Assembly
2. Contig-level gene analysis
3. Creating MAGs
4. MAG gene analysis
* Analysis includes normalization, differential analysis of genes, gene functions, and the community, data story telling and visualization.


## A New Perspetive On Metagenomes
Having already spent 3 years fixing metatranscriptomics by:
1. curating the taxonomy and phylogeny of all 1.8 million named species so they all conform with taxonomic standards, have no synonyms (eg Bacillus is a stick-insect and a bacterial genus), and divide without any flying buttresses (google it) into a tree of life with 8 levels (kingdom, phylum, class, order, family, genus, species, strain).
   - https://github.com/TealFurnholm/Universal-Taxonomy-Database
2. creating a universal reference database (URDB) containing all genes, gene functions, gene phylogeny/common ancestor, and contamination annotations (~15% of public genomes are significantly contaminated or mis-annotated). In the process creating an additional 110K new strain-level entries in the taxonomy database. (backstory: NCBI stupidly decided it was too hard to give each sequenced strain its own number, because taking the last number and adding +1 is such a challenge ::hard eyeroll::).
   - https://github.com/TealFurnholm/Meta-NGS_Reference_Database
3. having created this universal database, I know that >75% of all sequenced genes have orthologs w/>95% nucleotide identity. If you are going to do any meta-omics correctly, <b>YOU HAVE TO MULTIMAP YOUR READS</b>! We had to create new alignment software that can multi-map hundreds of millions of reads to 191 million distinct (547M total) genes without indexing (the reference database is 220GB = too big to all fit into RAM) and not have it take forever. This one I had to get help on.
   - https://github.com/kshedden/muscato.<p></p>

So I had a really different perspective shifting into metagenomes, having seen and fixed features of all the genes and taxonomy and functions of life (animals, plants, bacteria, viruses...).

<em><b>Aside: I was doing this work for my postdoc. My boss was forced to quit just as we were getting this all together and shortly afterwards I was diagnosed with advanced metastatic cancer - so you probably won't see the above software in publication. Just email me if you want a copy of the database/software.</b></em>