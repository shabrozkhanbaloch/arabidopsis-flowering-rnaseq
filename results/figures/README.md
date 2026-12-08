# Figures explained

Every figure in this folder, explained for readers without a biology background. Numbers are filled in automatically from the results. Each figure comes as PDF and SVG (for editing) and 600 dpi PNG, with the plotted numbers in `*_source_data.tsv` (Figures S1 and S2 plot the DESeq2 tables in `results/rnaseq/deseq2/`).

## Figure 1. DNA composition and gene number across the genome

![Figure 1](figure1_gc_and_genes.png)

Files: [PDF](figure1_gc_and_genes.pdf) · [SVG](figure1_gc_and_genes.svg) · [PNG](figure1_gc_and_genes.png)

DNA is a long text written with four letters: A, C, G and T. A genome is the full text for one organism.
Plant cells keep DNA in three places: the nucleus (the main store, split into five chromosomes),
the mitochondria (which supply the cell with energy) and the chloroplasts (which capture sunlight).

**Panel a** asks: what share of the letters are G or C? This share, the "GC content", differs between
organisms and is a simple fingerprint of a genome. Each bar is one piece of DNA.

- The five blue nuclear chromosomes all sit at 35.9-36.3%. About 64 of every 100 letters are A or T.
- The chloroplast DNA (green, 36.3%) is almost the same as the nucleus.
- The mitochondrial DNA (orange, 44.8%) is 8.7 points higher than the nucleus.
- The bacterium *E. coli* (pink, 50.8%) is 6.0 points higher than the highest plant bar.

**Panel b** asks: how many genes, the instructions for making proteins, sit on each piece of DNA?
Each nuclear chromosome carries thousands (4,174 on Chr4 to
7,149 on Chr1). The mitochondrion (120) and the chloroplast
(88) carry only about a hundred each, so their bars are barely visible. Both descend from
bacteria that once lived inside the cell, and they keep only a small set of their own genes.

## The RNA-seq experiment in one paragraph

Leaves were collected from three groups of plants: ordinary Columbia plants (Col), Columbia plants carrying a working FRI gene (Col-FRI), and Col-FRI plants that had been through a simulated winter (vernalised). FRI switches on FLC, a gene that stops flowering; a long cold spell switches FLC off again, which is why many plants flower only after winter. RNA-seq measures how active every gene is. Data: ENA project PRJNA1010891, 24 samples.

## Figure 2. Quality of the sequencing data

![Figure 2](figure2_read_qc.png)

Files: [PDF](figure2_read_qc.pdf) · [SVG](figure2_read_qc.svg) · [PNG](figure2_read_qc.png)

**What it shows.** Each bar is one leaf sample. RNA-seq reads short pieces ("reads") of the messages that
genes send out. Panel **a** shows how many read pairs each sample produced after removing low-quality ends.
Panel **b** shows what share of those reads could be matched to a known Arabidopsis gene.

**How to read it.** Taller bars in **a** mean more data. In **b**, values close to 100% are good; the
dashed line marks the 80% minimum we accept.

**What it tells us.** Samples have 5.3 to 9.6
million read pairs, and 93.1% to 97.4% of reads match a gene.
No sample falls below the threshold.
Library type: IU: unstranded (reads do not record which DNA strand they came from). Because the reads are unstranded, reads from COOLAIR (a message made from the opposite DNA strand at the FLC gene) are counted together with FLC. No QC warnings.

## Figure 3. Which samples look alike

![Figure 3](figure3_sample_similarity.png)

Files: [PDF](figure3_sample_similarity.pdf) · [SVG](figure3_sample_similarity.svg) · [PNG](figure3_sample_similarity.png)

**What it shows.** Each leaf sample has an activity level for 17,036 genes (those with enough
reads to measure). Panel **a** (a PCA plot)
squeezes the 500 most variable genes into two axes so the samples can be drawn as dots. Panel **b** shows the
distance between every pair of samples, using the same genes.

**How to read it.** In **a**, dots close together come from leaves with similar gene activity. Colour and
shape show the group; filled and open dots show the two sampling days. The axis labels give how much of the
variation each axis captures. In **b**, dark squares mean two samples are similar; the coloured strips mark
the groups.

**What it tells us.** The first axis captures 33% of the variation and the second 21%.
The groups overlap: samples differ from each other about as much within a group as between groups. So most genes behave the same in all three groups, and the differences lie in a small number of genes (Figure 4). Col_NV_2, Col_NV_5, Col_NV_7, Col_NV_8, Col_NV_11 sit far from the rest; this kind of plant-to-plant variation is why each group needs several plants.

## Figure 4. Genes that change between groups

![Figure 4](figure4_volcano.png)

Files: [PDF](figure4_volcano.pdf) · [SVG](figure4_volcano.svg) · [PNG](figure4_volcano.png)

**What it shows.** One panel per comparison, titled "A vs B"; each dot is one gene. Left-right position is how
much the gene's activity changes: dots to the right are more active in A, dots to the left more active in B.
Height is how sure we are that the change is real.

**How to read it.** Grey dots did not pass the test. Coloured dots changed at least 2-fold with a
false discovery rate below 5% (at most about 1 in 20 coloured dots is expected to be a
false alarm). The dashed lines mark these limits. A few of the strongest genes, and FLC, are named.

**What it tells us.**

| Comparison | Genes up | Genes down | Of these, near FRI | FLC change |
| --- | --- | --- | --- | --- |
| Col-FRI vs Col (not vernalised) | 3 | 4 | 4 | 104.7 times higher; adj. P 1.2e-38 (>2-fold test), 6.7e-54 (any change) |
| Vernalised vs not vernalised Col-FRI | 4 | 4 | 0 | 65.6 times lower; adj. P 5.0e-25 (>2-fold test), 6.3e-37 (any change) |
| Vernalised Col-FRI vs Col | 2 | 6 | 4 | 1.6 times higher; adj. P 1.000 (>2-fold test), 0.608 (any change) |

"Near FRI" counts changed genes within 1 Mb of the FRI gene. Col-FRI carries a piece of chromosome 4 from
another Arabidopsis strain around FRI, so some of these may differ because of that piece, not because of FRI.

## Figure 5. Activity of four flowering genes in every sample

![Figure 5](figure5_marker_genes.png)

Files: [PDF](figure5_marker_genes.pdf) · [SVG](figure5_marker_genes.svg) · [PNG](figure5_marker_genes.png)

**What it shows.** Each dot is one leaf sample; the black line is the group median. The height is the gene's
activity on a doubling scale: one step up means twice as many messages.

**How to read it.** Compare the dot clouds between groups. Clouds that do not overlap mean a clear difference.
The number of samples per group (n) is under each group name.

**What it tells us.**

- *FLC* (a brake on flowering; while FLC is active the plant does not flower). Median normalised counts: Col, not vernalised 2, Col-FRI, not vernalised 294, Col-FRI, vernalised 5.
- *FT* (the 'flower now' signal made in leaves). Median normalised counts: Col, not vernalised 68, Col-FRI, not vernalised 14, Col-FRI, vernalised 109.
- *SOC1* (a gene that helps switch the growing tip to making flowers). Median normalised counts: Col, not vernalised 135, Col-FRI, not vernalised 75, Col-FRI, vernalised 282.
- *FRI* (the gene that switches FLC on. Col carries a broken copy that is still read, so the message level is similar in all groups; the difference is in the protein it makes). Median normalised counts: Col, not vernalised 26, Col-FRI, not vernalised 24, Col-FRI, vernalised 22.

FLC is the built-in check of the whole analysis: FRI should switch it on, and winter cold should switch it off.
This check passed. FT and SOC1 depend on time of day and plant age, so they are shown but not used as a check.

## Figure 6. The most changed genes, sample by sample

![Figure 6](figure6_top_genes_heatmap.png)

Files: [PDF](figure6_top_genes_heatmap.pdf) · [SVG](figure6_top_genes_heatmap.svg) · [PNG](figure6_top_genes_heatmap.png)

**What it shows.** Rows are genes (the 15 most significant of each comparison, 23 before removing repeats),
columns are samples, grouped by the coloured strip on top.

**How to read it.** Each row is scaled to its own average. Red means more active than that gene's average,
blue less active, white about average. The colour scale is symmetric, so equal shades of red and blue mean
equal distances from the average.

**What it tells us.** Blocks of one colour that line up with a group show genes that respond together.
Consistent colour across all samples of a group means the change is reproducible from plant to plant.

## Figure 7. The flowering switch, with the changes measured here

![Figure 7](figure7_flowering_pathway.png)

Files: [PDF](figure7_flowering_pathway.pdf) · [SVG](figure7_flowering_pathway.svg) · [PNG](figure7_flowering_pathway.png)

**What it shows.** A map of how a few key genes control flowering, drawn from earlier studies (sources below).
Arrows mean "switches on", bars mean "holds back". Each gene box has two coloured cells with what this data
set measured: the left cell is the effect of FRI, the right cell the effect of winter cold.

**How to read it.** Red means the gene became more active, blue less active; darker means a bigger change.
White with "n.s." means no clear change. Dashed lines are links seen only in this data, not yet in earlier work.

**What it tells us.**

| Gene | Effect of FRI | Effect of cold |
| --- | --- | --- |
| *FRI* | no clear change | no clear change |
| *FLC* | 104.7 times higher | 65.6 times lower |
| *FLM/MAF1* | no clear change | 15.0 times lower |
| *MAF3* | no clear change | 10.3 times lower |
| *FT* | 3.9 times lower | 8.2 times higher |
| *TSF* | 3.4 times lower | 13.1 times higher |
| *SOC1* | 2.5 times lower | 3.9 times higher |
| *AGL19* | no clear change | 6.7 times higher |

The chain holds together. FRI switches FLC on, and the genes FLC holds back (FT, TSF, SOC1) go down. Cold switches
FLC off again, and those genes come back. FRI itself shows no change: Col carries a broken copy that is still read, so
the difference between the two strains lies in the protein, not in the amount of FRI message. Cold also lowers two more brakes (FLM/MAF1, MAF3) and raises AGL19, a
flowering gene known to respond to cold without FLC. So cold does more than undo FRI.

## Figure 8. What winter cold undoes

<p align="center"><img src="figure8_fri_vs_cold.png" width="66%" alt="Figure 8"></p>

Files: [PDF](figure8_fri_vs_cold.pdf) · [SVG](figure8_fri_vs_cold.svg) · [PNG](figure8_fri_vs_cold.png)

**What it shows.** Each dot is a gene. Left to right: how much FRI changes it. Bottom to top: how much winter cold
changes it in plants with FRI.

**How to read it.** Genes that FRI raises and cold lowers sit at the bottom right; genes that FRI lowers and cold
raises sit at the top left. Genes near the dashed diagonal are changed back by cold by about as much as FRI changed
them. Coloured dots passed both tests (false discovery rate below 5%). Open circles show the same pattern
but lie in the piece of chromosome 4 that Col-FRI inherited from another strain, so they are set aside.

**What it tells us.** 6 genes are changed by FRI and changed back by cold:
1 moves with FLC and 5 move against it. For 4 of them, cold-treated
Col-FRI plants are no longer different from Col, a full reset. They are *FLC*, *FT*, AT5G10740, *SOC1*, *DIN10*, *TSF*. This is the pattern expected of genes
controlled by FLC. It does not prove that FLC controls them directly; that needs plants lacking FLC. AT5G01675 also shows the pattern, but it is a non-coding transcript that lies on the FLC gene itself; with unstranded reads it shares reads with FLC, so it is drawn separately (diamond) and not counted.

## Figure 9. More FLC, less FT and SOC1, plant by plant

![Figure 9](figure9_flc_vs_targets.png)

Files: [PDF](figure9_flc_vs_targets.pdf) · [SVG](figure9_flc_vs_targets.svg) · [PNG](figure9_flc_vs_targets.png)

**What it shows.** Each dot is one plant. Left to right: how active FLC is. Bottom to top: how active FT (panel
**a**) or SOC1 (panel **b**) is.

**How to read it.** A cloud running from top left to bottom right means plants with more FLC have less of the
other gene. The number ρ (Spearman correlation) runs from −1 (perfectly opposite) through 0 (no link) to +1.

**What it tells us.** ρ = -0.44 for FT and -0.57 for SOC1. Both are negative: the
plants follow the textbook rule that FLC holds back these two flowering genes. A correlation alone does not show
cause, but it agrees with the direct binding of FLC to both genes found in earlier work.

## Supplementary Figure S1. Change versus overall activity (MA plots)

![Figure S1](figureS1_ma_plots.png)

Files: [PDF](figureS1_ma_plots.pdf) · [SVG](figureS1_ma_plots.svg) · [PNG](figureS1_ma_plots.png)

Each dot is a gene. Left to right is how active the gene is on average; up and down is the change between
groups. Weakly active genes (left) carry little information, so their changes are pulled towards zero by the
statistical method. This plot checks that no unexpected trend is hidden in the data.

## Supplementary Figure S2. How noisy each gene is (dispersion)

<p align="center"><img src="figureS2_dispersion.png" width="49%" alt="Figure S2"></p>

Files: [PDF](figureS2_dispersion.pdf) · [SVG](figureS2_dispersion.svg) · [PNG](figureS2_dispersion.png)

Grey dots are the plant-to-plant noise measured for each gene; the orange line is the typical noise for
genes of that activity; blue dots are the final values used in the tests. Grey triangles along the bottom
are genes whose measured noise is close to zero; they are drawn at the axis floor so they do not stretch
the scale. A smooth line through the grey cloud means the statistical model fits the data.

## Supplementary Figure S3. Checking each plant's genotype from its own reads

![Figure S3](figureS3_genotype.png)

Files: [PDF](figureS3_genotype.pdf) · [SVG](figureS3_genotype.svg) · [PNG](figureS3_genotype.png)

**What it shows.** RNA-seq reads are copies of the genes' messages, so they also carry the DNA spelling of each
gene. Col's FRI gene differs in spelling from the working FRI in Col-FRI. Panel **a** shows, for each plant, the
share of FRI reads with the working-FRI spelling; the colour is the label the sample was given. Panel **b** looks at
every spelling difference found on chromosome 4 and shows how much more often Col-FRI plants carry it than Col plants.

**How to read it.** In **a**, dots near 1 are Col-FRI plants and dots near 0 are Col plants, whatever their label says.
In **b**, dots near 1 mark spellings found only in Col-FRI; dots near 0 are shared by both (or by neither). The grey band
is where the dots sit at 1: the stretch of DNA that Col-FRI inherited from the other strain.

**What it tells us.** MISMATCH: Col_NV_10: the FRI allele does not match the label. Introgressed segment on chromosome 4: 11,538-1,065,554 bp (1.05 Mb), traced from 735 marker sites; 2 marker sites lie elsewhere on the chromosome. The genotypes are called from the reads alone, without the
labels, so a mislabelled sample shows up as a dot of one colour among the other group.

## Supplementary Figure S4. What the largest differences between plants follow

![Figure S4](figureS4_main_variation.png)

Files: [PDF](figureS4_main_variation.pdf) · [SVG](figureS4_main_variation.svg) · [PNG](figureS4_main_variation.png)

**What it shows.** PC1 is the single direction along which the plants differ most (the horizontal axis of Figure 3a).
Each plant gets a score for small sets of genes with a known job: making anthocyanin (the red pigment leaves make
under strong light or stress), harvesting light for photosynthesis, protecting against too much light, the daily
clock, and ageing of the leaf. Panels **a** and **b** plot PC1 against the two scores that follow it most closely.
Panel **c** gives the correlation of every score with PC1, PC2 and the two hidden factors used in Figure S5.

**How to read it.** Points on a tight line mean PC1 tracks that gene set. In **c**, dark red and dark blue cells
(near +1 or -1) are strong links; pale cells mean no link.

**What it tells us.** PC1 (33% of variation): share explained by group, day, block: group 7%, date 1%, block 2%. Strongest gene sets: Anthocyanin (red pigment) r = -0.95; Light harvesting r = 0.84. PC2 (21% of variation): share explained by group, day, block: group 8%, date 51%, block 0%. Strongest gene sets: Senescence r = 0.85; Evening clock r = 0.38. Hidden factor W1 vs PC1: r = 0.93; strongest gene set: Anthocyanin (red pigment) (r = -0.93). PC1 is a light-stress axis: plants at one end make more red pigment and light-protection
proteins and less of the light-harvesting machinery. It barely follows the treatment groups, so it most likely
reflects where each plant stood under the lights or how it was handled at harvest, which the public records do
not say. PC2 follows the sampling day and leaf ageing.

## Supplementary Figure S5. Do the results hold when hidden variation is removed?

![Figure S5](figureS5_sensitivity.png)

Files: [PDF](figureS5_sensitivity.pdf) · [SVG](figureS5_sensitivity.svg) · [PNG](figureS5_sensitivity.png)

**What it shows.** Plants differ for reasons nobody recorded, like the light-stress axis in Figure S4. Such shared
differences can be estimated from the data itself ("hidden factors") and added to the statistical model. The
analysis was repeated with 1, 2 and 3 hidden factors. Panel **a** counts the genes called changed in each run;
the filled part was also called by the main analysis (0 factors). Panel **b** shows the measured change of each
flowering gene in every run; × marks a change that is not significant.

**How to read it.** If the conclusions are sound, the filled bars stay about as tall as the main-analysis bar and the
colours in **b** stay the same across each block of 4 columns.

**What it tells us.** For the cold effect, all 40 genes from the main analysis stay significant in every run. Across all comparisons at most 16 genes drop out, and the fold changes agree closely
with the main analysis (rank correlation at least 0.97). Flowering genes changed by cold in every model: FLC, FLM/MAF1, MAF3, FT, TSF, SOC1, AGL19. Adding factors also adds many new
genes (45 with one factor for the cold effect). Part of that gain is real, because noise is
removed, but factors estimated from the same plants also make the test less cautious. The main analysis
therefore stays without hidden factors; this run shows its conclusions do not depend on that choice.

## Supplementary Figure S6. Which biological processes shift as a whole?

![Figure S6](figureS6_pathways.png)

Files: [PDF](figureS6_pathways.pdf) · [SVG](figureS6_pathways.svg) · [PNG](figureS6_pathways.png)

**What it shows.** The gene-by-gene tests can miss a process in which many genes each change a little. Here every
gene is ranked from "most up" to "most down", and each biological process (a group of genes with a shared job,
from the Gene Ontology) is checked for its genes bunching at one end of the list. Panel **a** shows the main
processes that shift after cold; flowering-related ones are in bold. Panel **b** compares, for every process, the
shift between Col-FRI and Col before cold (left to right) with the shift after cold (bottom to top).

**How to read it.** In **a**, bars to the right are processes whose genes go up after cold, bars to the left go down;
longer bars mean stronger evidence that the process shifts (the score depends on how consistently its genes move,
not only on how far). In **b**, a dot on the diagonal has the same score before and after cold; a slope of 1
means cold changed nothing, a slope of 0 that it removed the difference.

**What it tells us.** Col-FRI vs Col (not vernalised): 539 of 1581 processes shift (105 up, 434 down; 151 after removing overlaps). Vernalised vs not vernalised Col-FRI: 50 of 1581 processes shift (26 up, 24 down; 22 after removing overlaps). Vernalised Col-FRI vs Col: 610 of 1581 processes shift (181 up, 429 down; 139 after removing overlaps). Without being told which genes matter, the test finds the flowering switch
among the processes changed by cold:
- negative regulation of reproductive process (NES -2.21, FDR 2.0e-04): MAF1, FLC, MAF3, HAI2, CGA1, MAF4, AGL31
- negative regulation of flower development (NES -2.25, FDR 2.4e-04): MAF1, FLC, MAF3, CGA1, MAF4, AGL31
- positive regulation of flower development (NES +2.18, FDR 2.0e-03): FT, TSF, AGL20, ENP
- positive regulation of reproductive process (NES +2.09, FDR 4.1e-03): FT, TSF, AGL20, ENP

The brakes (*FLC* and the *MAF* genes) go down and the accelerators (*FT*, *TSF*, *SOC1*) go up. Col-FRI vs Col before and after cold shift largely the same processes (r = 0.83, slope = 0.88 across all processes), so most of the broad difference from Col remains after cold. Of the 539 processes that differ before cold, 531 (99%) still shift the same way after cold.
Cold resets *FLC*, so a difference that cold leaves in place is most likely not caused by *FLC*. Possible causes,
which this data cannot tell apart: the Col and Col-FRI seed stocks differ in other ways, or the Col plants were
grown or sampled apart from the others (the paper does not describe them).

## Limits of this analysis

- The isolate prefix in the public records (1, 2, 3) is used as a "block". The paper does not say what it
  means; each block holds one plant per Col-FRI group per sampling day, so it is most likely a tray.
- The paper describes only the 12 Col-FRI plants (6 vernalised, 6 not). The 12 Col plants in the public
  records are not described, so their growing conditions are assumed to match the non-vernalised Col-FRI.
- Organelle genes (chromosomes Mt and Pt) are not tested. How much organelle RNA a library captures varies
  between preparations, and the mitochondrial gene atp9 otherwise appears as a huge false "change".
- There is no vernalised Col group, so the effect of cold is measured only in plants that carry FRI.
- Vernalised plants spent 22 or 26 days in the warm, the non-vernalised ones 31 or 35 (the paper staggered
  sowing to match plant size). Vernalised plants are older in calendar time and have been through a cold
  period, so their leaves may differ for reasons other than FLC.
- The largest variation between plants (PC1) follows light stress, not treatment (Figure S4). It is not in
  the main model; Figure S5 shows the conclusions hold when it is removed.
- Col and Col-FRI plants differ in hundreds of biological processes (protein synthesis up, stress signalling
  down in Col-FRI), and cold leaves most of this in place (Figure S6), so it is most likely not an *FLC* effect.
  It may come from the seed stocks or from the Col plants being grown apart; this data cannot tell. Comparisons with Col should be read with this in mind.
- A gene that changes is associated with the treatment; this analysis alone does not prove cause.

## Sources for the links drawn in Figure 7

- FRI switches FLC on; FLC is a flowering brake: Michaels & Amasino 1999, *Plant Cell* 11:949,
  doi:10.1105/tpc.11.5.949. Johanson et al. 2000, *Science* 290:344, doi:10.1126/science.290.5490.344
  (also: early-flowering strains such as Col carry deletions that break FRI).
- Winter cold lowers FLC: Sheldon et al. 2000, *PNAS* 97:3753, doi:10.1073/pnas.97.7.3753.
- FLC binds and represses FT and SOC1: Helliwell et al. 2006, *Plant J* 46:183,
  doi:10.1111/j.1365-313X.2006.02686.x. Searle et al. 2006, *Genes Dev* 20:898, doi:10.1101/gad.373506.
- TSF works like FT and is held back by FLC in the same way: Yamaguchi et al. 2005, *Plant Cell Physiol*
  46:1175, doi:10.1093/pcp/pci151.
- FLM (also called MAF1) delays flowering: Scortecci et al. 2001, *Plant J* 26:229,
  doi:10.1046/j.1365-313x.2001.01024.x. Posé et al. 2013, *Nature* 503:414, doi:10.1038/nature12633.
- Cold switches on AGL19 without going through FLC: Schönrock et al. 2006, *Genes Dev* 20:1667,
  doi:10.1101/gad.377206.
