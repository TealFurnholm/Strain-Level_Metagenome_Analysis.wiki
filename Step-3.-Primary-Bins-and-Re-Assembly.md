# Process
1. Make initial bins - not used for MAGS! need only VERY low contamination bins - using metabat and maxbin
2. Get reference genomes
3. Split out long (50K+ nt) unbinned contigs into individual fasta files
4. Make phylobins - software coming soon!
5. Cluster LUBCs, phylo bins, MB/MX bins, and references using dREP - specify 99% ANI and checkm contamination threshold < 5%
6. Get cluster completeness using PhyloBinQC.pl
7. For near complete/good clusters - map reads to cluster, run metaspades assembly on reads
8. (optional) re-binning these new assemblies can often get rid of residual contamination
- The cluster re-assemblies represent as close as you can get to a strain-level assembly. 
- These many new assemblies can then be treated as bins to be cleaned and annotated as MAGS. I've tested this already, it greatly amplifies the number of high-quality MAGS.

## Initial Binning
Metabat seems to give mixed performance depending on sample composition - but the below settings seem to give the fewest contaminated and highest sum completeness. 
```
while read i; do echo "doing $i"; 
    #metabat
    awk -F'\t' '{print $1"\t"$2"\t"$6"\t"$6"\t"$6"\t"}' ${i}_READSvsCONTIGS.rpkm > ${i}_MB_abund.txt
    comics metabat2 --maxP=97 --minS=93 --maxEdges=300 -m 1500 -i ${i}_MERGED_CONTIGS_COR.fasta -a ${i}_MB_abund.txt -o ${i}_MB_bins
    comics metabat2 --maxP=99 --minS=97 --maxEdges=300 -m 1500 -i ${i}_MERGED_CONTIGS_COR.fasta -a ${i}_MB_abund.txt -o ${i}_MB_bins
    #maxbin
    awk -F'\t' '{print $1"\t"$6}' ${i}_READSvsCONTIGS.rpkm | grep "CLUSTER" > ${i}_MX_abund.txt
    perl run_MaxBin.pl -thread 20 -contig ${i}_MERGED_CONTIGS_COR.fasta -abund ${i}_MX_abund.txt -out ${i}_MX_bins
done < samp_list.txt;
```


### ! Under Development - ignore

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
