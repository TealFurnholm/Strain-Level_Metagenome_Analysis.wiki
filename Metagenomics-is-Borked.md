<img src="https://github.com/TealFurnholm/Teals_Strain-Level_Metagenome_Pipeline/blob/master/The_Problem_With_Meta-omics.png" height="400" width="520">

## Problems in the pipelines.
After our lab dissolved, I started new contract work on human scalp samples, which had very reduced species/genus diversity but VERY high strain heterogenity. I'm not a glutton for punishment, I tried a variety of pipelines and software and at the end ... 6 bins. Yep. Billions of reads and only 6 bins. Having come from working on psoriasis, I KNEW the skin should have WAY more than 6 bins/species. 

### 1. ALL assemblers are wrong.

- Gene orthology means conserved means assemblers are likely to split at the most important thing in the metagenome... genes.
- It is coding laziness or mental laziness (I'm a programmer I know) which is why they chose to split at branches. This is NOT how you handle conserved<->novel transitions. You have to trace the reads so you get the longest unambiguous stretch. 
- Since no software like this exists, the best you can do is combine your best assemblers (MetaSpades and MegaHit) and merge/overlap the output. You get different genes which give you very different bin outcomes BTW, so you REALLY should <ins>use multiple assemblers!</ins>

### 2. Binning loses you 90% of your data
Yep. Right out of the gate, their contig length cut-off loses you millions of genes. Remember, the average bacterial gene length is 800nt. Average, as in middle of the bell curve, and the contig length cut-offs are between 1000-2000 for the different binners. I've already harped on 

### 3. Bin quality checkers are wrong.
I hope after all the discussion it is clear - there is no such thing as single-copy genes. There are vast spectra of strains in the world, whether we've sequenced them or not. A strain is a specific set/combination of genes. The gaps that make the white space of a tree are just the places where certain gene combinations are evolutionarily uncompetitive. Note: I don't consider SNPs or gene arrangement important in defining strains unless they change the gene function(s), and thus their role in the microbial ecosystem, otherwise they are just variants/alleles.
