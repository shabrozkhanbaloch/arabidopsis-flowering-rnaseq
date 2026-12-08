# Comparison with the published paper

Huang, Schmitt & Runcie (2024) *New Phytologist* 242:947-959, [doi:10.1111/nph.19680](https://doi.org/10.1111/nph.19680). Back to the [README](../README.md).

Huang, Schmitt & Runcie (2024) used this RNA-seq to find genes that keep a memory of winter in Col-FRI leaves.

**Design, as the paper describes it.** Col-FRI plants were sown, grown 8 days in short days, given 6 weeks at
4 °C, then grown 14 or 18 days in the warm. Non-vernalised plants were sown later so that they matched in size.
One leaf (about leaf 10) was taken per plant, three plants per treatment on each of two days. Our sample
sheet agrees: the two sampling days (8 and 12 November 2013) are 4 days apart, with 3 FRI_V and 3 FRI_NV
plants on each. Leaf 10 formed after the cold in these plants, so our cold effect is the response of a leaf
grown after winter.

**Methods.** The paper used TopHat, featureCounts and limma-voom on the 12 Col-FRI plants. We used salmon,
tximport and DESeq2 on all 24 plants (23 after removing Col_NV_10), with block and day in the model.

**Result.** The paper names seven top genes for the cold effect, all at FDR < 0.001: FLM, TSF, FLC, MAF3, SOC1,
AGL19 and FT. Our cold comparison (plain test) finds the same seven:

| Gene | Paper rank | Our rank | Our change with cold | Our FDR |
| --- | --- | --- | --- | --- |
| FLM/MAF1 | 1 | 1 | 15× down | 1e-37 |
| TSF | 2 | 6 | 13× up | 3e-17 |
| FLC | 3 | 2 | 66× down | 6e-37 |
| MAF3 | 4 | 4 | 10× down | 5e-18 |
| SOC1 | 5 | 8 | 3.9× up | 2e-10 |
| AGL19 | 6 | 5 | 6.7× up | 1e-17 |
| FT | 7 | 3 | 8.2× up | 6e-20 |

The only gene in our top eight that the paper does not name is AT5G10740 (rank 7), a protein phosphatase.
SOC1 rises 3.9-fold, but the data cannot rule out a rise below 2-fold, so it misses our stricter 2-fold test while passing the plain test.

**Where the records and the paper differ.**

- The paper says six libraries, 9 million 50 bp read pairs. The public records hold 24 libraries of 94 bp
  read pairs, 6-10 million each.
- The paper does not mention the 12 Col plants, or Col_NV_10, which our DNA check shows is a Col-FRI plant.
- The paper does not explain the isolate prefix (our block).

**What our analysis adds.** The Col comparison shows FRI raises FLC about 100-fold and that cold brings FLC,
FT, SOC1 and TSF back to the Col level, while FLM, MAF3 and AGL19 change with cold beyond anything FRI did.
That split matches the paper's later finding that FLC and the other MADS-box genes behave differently.
