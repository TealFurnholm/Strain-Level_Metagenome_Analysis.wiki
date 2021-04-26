# Process
> Make Bins:
1. Align reads to contigs -> .sam output + samtools -> read coverage
2. MetaBat1: for single-sample binning, settings modified to produce low-to-no strain heterogeneity
3. PhyloBin.pl: bins all strain-level contigs, the further fills bins with lower LCA contigs using gene hits to strain genomes & summary functions
> !- Use CheckM to test your MetaBat1 and PhyloBins. Exclude any with >5% contamination/strain-heterogeneity, they will bork the entire process!!! <br>
> !- If you have bins you want to add, but are a little too contaminated, use the BinCleaner.pl to split bin into strain components/bins
4. Long_Contig_Bins.pl: any yet un-binned contigs longer than 10K nt are put into their own files
> Reassembly:
5. GetReferenceGenomes.pl: Download reference genomes to help guide bin clustering
6. dRep: cluster bins & reference genomes (Mash: 50% gANI, dRep: 99% gANI)
### Variants: 
You can do this for a single sample OR you can also do by condition. If you decide to do combined samples, you can add the very low %contamination/strain heterogeneity bins from co-assemblies as well. <br>
> ** Again: Do NOT add any bins with known strain heterogeneity! It will negate the point of this whole process!!!
## Explanation:
- So most people assemble and bin and then just refine the bins they get. The problem is, most (up to 80%) of your contigs don't get binned. Natural GC skewed genes (contigs), short contigs, contigs with highly conserved genes/regions (= skewed read depth)... etc., all may cause contigs to not get binned. The PhyloBinner has no size constraints, but instead is constrained by the ability of genes to align to a reference genome. It uses the whole community to narrow down the closest relatives (that have a sequenced genome) to what are the actual strains/organisms in the sample. Each of these become "bins" and any genes/contigs found in multiple strains will end up in multiple bins - strains share >95% ANI so you'd expect most of their genes to be shared. <br>
- By using the best bins from current binners, plus PhyloBins, plus long unbinned contigs, you will (hopefully) increase the number of contigs that will end up binned, including known and novel organisms. The use of different assemblers will hopefully also cause you to have a lot of overlapping contigs. You will of course end up with tens of thousands of partial bins. DONT PANIC! Using reference genomes allows you to cluster partial bins from the same organism. Once you have you bin clusters, you use the readsVScontigs.sam file to split out your reads for each cluster, and re-run assembly using these now highly selective reads
