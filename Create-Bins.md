## Part 1. Do Initial Binning
1. Group contigs by their LCA into pseudo-bins
2. Create usual bins running multiple binning software - both single-sample (ss) and co-assembly
3. Using contig info, QC bins by taxonomic and functional completeness
4. Extract any un-binned long contigs (>100,000 nt) and save each separately as a pseudo-bin
## Part 2. Cluster Bins
5. Download fasta files of all major species genomes in the community (based on contig analysis) from NCBI or JGI
6. Combine the contig pseudo-bins, the reference genomes, and the very best (only miniscule contamination/strain heterogeneity according to CheckM) of the ss-/co-assembly bins
7. Use dRrep to cluster the bins at 1. 50% and 2. 99.9% gANI (this makes sense later)
## Part 3. Reassemble Strain-level Bins
- The different assemblies from different samples will fill in gaps and create longer contigs due to less total orthology (assemblers split at branches) <br>
8. Run a quick QC (metaquast) and select the decent looking bin clusters (warning: checkm will freak out from all the duplication - it's ok)
9. Align all the reads from all samples @ 99.9% to each bin and store only matches
10. Re-assemble each bin using only the matching reads 
11. Separately re-bin each strain-level assembly (clears out some remaining contamination)