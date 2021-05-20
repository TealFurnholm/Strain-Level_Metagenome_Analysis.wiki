## The Most Important Analysis
Contigs represent the maximum information you'll get from your sequencing data. All further/dowstream steps will end in data loss of one sort or another.  <br>
1. From your contigs you can get all the genes in your community
2. From the genes you get the closest relatives of the organisms in your sample
3. From the genes you also get the community functions
     * weighted by the number of genes/organisms with those functions
4. Taxonomy + functions + rpkm  >>>  secondary analysis:
     * Compressing function-taxonomy to **identify differences in core (shared) or unique functions** between conditions
     * Sum the gene rpkm per function > plot on **various metabolic/immunological pathways**, determine: 
          - organisms involved in each pathway 
          - any changes in pathways & their source function<>organisms between conditions
     * Use the unique genes -> taxonomy to **create "bins"** of contigs by their closest relative
     * Use the taxonomy & functions to **quantify completeness and contamination of bins** (includes bins from other software) 
          - based on the genome functions of their closest relative species or strain (specificity of bin)
          - all functions from all sequenced organisms have been summarized for each taxonomic rank [eg phylum, class, order, family, genus, species, and strain]
          - get the nearest model: the closest taxonomic rank [eg family, genus, species] with 10+ annotated sequenced strain genomes
          - compare bin functions to the model (completeness and contamination of bin)

## How?
#### First, input all the different data:
* Input gene predictions (prodigal): gene length, gene start on contig, gene %GC, is a partial (off the end of contig) or complete
* Input gene rpkm and read depth
* Input contig sequences: contig length (= sum total assembly length), contig %GC
* Input contig rpkm and read depth
* Input taxonomy database and function names

#### Second, removing false discovery
Once you align your genes to a universal reference database (URD) using Diamond, the matches must first be refined and analyzed using the AnalyzeContigs.pl script. 
<br>
**Any hits that are <40% protein identity or <70% length coverage are tossed**. Gene score are then calculated for the remaining gene-URD hits = %identity x %coverage [max score: 100% x 100% = 10000]. **All protein hits that have scores >= top score * 0.9 (ie scores within 90% of the top score) are kept**. Why not just keep the top score?! Well first because assemblers merge/remove snips and bubbles and trim shorter branches - so even if the hit isn't the obvious best match doesn't mean it isn't a true match (not false discovery). And second because the top hit for a single gene with multiple ortholog hits may not be the best/actual top organism (keep reading! ..). 
<p> 
The AnalyzeContigs.pl script then creates a pool of all assembly genes and identify which genes have only a single hit to the URD (unique hits). It takes all the unique URD hits, keeps the source organisms from the unique hits, and removes all the genes with hits to the unique organisms from the pool. Then only genes with organisms with no unique hits (only URD orthologs) remain in the pool. The script then sorts organisms descending order by the sum of their total gene scores (most closely related to the strain in the sample), and assigns/removes genes from the pool, organism after organism, until no genes are left in the pool. All the residual detected organisms are low scoring and have no unique genes = they and their URD hits are tossed from the assembly genes. **Now only the minimum number of top scoring and/or unique organisms to best explain the data are kept.**

#### Third, get gene and contig LCAs
The majority of genes (at least microbial genes) are orthologs. There are many strains in your sample, and even more yet to be sequenced, that will share high 95-100% gene homology. Most of your contigs will be short enough that they could equally belong to 2+ organisms/strains, even after reducing the gene URD hits. This isn't an error, the contig could genuinely belong to multiple organisms, esp. since assemblers merge small differences together. So you can get the lowest common ancestor for each gene and for each contig.

#### Last, output the intermediate analysis
Now you have all the knowable organisms in the sample and their genes counts and all their gene functions plus you have the contig and gene length, rpkm, %GC ... etc. So from this, the script outputs:
1. SAMPLE_X_CONTIG_GENE_INFO.txt: Has every gene, contig, gene info & functions, gene & contig strain(s), (NCBI TAXON ID/JGI OID) and phylogeny/LCA
2. SAMPLE_X.cyto: Contains the summary of the detected gene phylogenies, gene counts, coverage/rpkm in the sample, input for Cytoscape software to see the community tree & do quantitative comparisons between samples
3. SAMPLE_X_funcs.txt: Contains the summary of every function detected from all the genes, their sum of rpkms, strain and gene counts, and the common ancestor for the function (lower = common/core function, higher/strain-level = unique/organism specific). This is the input for: https://github.com/TealFurnholm/-Omic_Functional_Analysis

