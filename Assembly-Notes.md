# Why 2+ assemblies?
Each assembler gives VERY different gene outcomes. I mean even if you use cluster at 95% identity - you still get hundreds of thousands of different genes, distinct to each assembly. This is most likely because of the way assemblers handle bubbles/bulges and branches. Think how many strains you likely have, meaning 99% gANI, and related species 95% gANI. Even distantly related organisms can share perfectly conserved genes. Assembly software do not handle the conserved-unique sequence transitions correctly. They split/trim at the wrong places, they merge when they really shouldn't [at all!].

# A note on read QC and multimapping
1. You DO want to use QC reads - including removing low entropy and human contamination (yes, even if you have environmental samples) - for assembly because a lot of artifacts and naturally troublesome sequence characteristics (ie repeat regions) will fragment your assembly or cause chimeras.

2. You DO NOT want to use QC reads for your read depth/coverage for quantitative analysis. While much of the duplication MAY be from PCR, a significant proportion of your read duplication will be from low (few) diversity or uneven diversity (eg dominant species) and/or the presence of many related strains. I have implemented it so that bbtools - bbmap uses a random assignment of reads, to spread the multi-mapping/multi-contig reads out equally. Some day there may be a smart algorithm that can gauge how many reads should go to which contig based on the whole contig or on unique regions.

# Read Normalization
Do not normalized read depth! (unless you are doing co-assembly, see below). It worsens the assembly outcome. If you have lots of read depth, just split the sample reads into 50 million read chunks, assemble and then concatenate sample the assemblies -> There is a built in contig deduplication and merge-overlap step that will clean this up.

# Co-Assembly Not Necessary, but:
If you are interested in capture more rare species CAN do a co-assembly BUT! I _highly recommend_ you do a co-assembly _per sample type_, ex. combine healthy gut samples and assemble, combine diabetes gut samples and assemble. Assemblies suffer from lots of fragmentation due to similar strains, and it is better to not mix healthy and sick strains, which will 1. end up in the same bin later anyway and 2. cause shorter contigs/fewer total genes.

