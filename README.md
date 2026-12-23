# Differences between synonymous codon-specific Ramachandran plots

[![DOI](https://zenodo.org/badge/github/551381876.svg)](https://doi.org/10.5281/zenodo.25574439)

### Code description

This code reproduces the analyses presented in the article:

> González-Delgado, J., Mier, P., Bernadó, P., Neuvial, P. & Cortés, J. (2025). The dependence of the amino acid backbone conformation on the translated synonymous codon is not statistically significant. <i>Proc. Natl. Acad. Sci. U.S.A.</i>, 122(24): e2503264122. [https://doi.org/10.1073/pnas.2503264122](https://doi.org/10.1073/pnas.2503264122).

showing that differences between the codon-specific Ramachandran plots provided in [3] are not statistically significant. The two-sample goodness-of-fit tests that have been used for the analyses were introduced in [1], whose implementation is available in the R package [torustest](https://github.com/gonzalez-delgado/torustest). The analyses in [2] were performed with [torustest v1.0.0](https://github.com/gonzalez-delgado/torustest/releases/tag/v1.0.0), which can be installed with `devtools::install_github("gonzalez-delgado/torustest@v1.0.0")`.


* The file [codon_test.R](https://github.com/gonzalez-delgado/synco/blob/main/R/codon_test.R) performs the goodness-of-fit test assessing the null hypothesis "Amino-acid backbone distribution does not depend on the identity of the translated codon". Codon-specific Ramachandran plots are defined for a given amino-acid without taking into account nearest neighbors effects. The analysis is carried out on the [experimental dataset](https://doi.org/10.7910/DVN/5P81D4) provided in [3] and on the [same structures extracted from the AlphaFold database](https://zenodo.org/doi/10.5281/zenodo.11110092). Instructions to perform the analyses are provided in the file, that produces Figures 2A, 2B and the results described in Section D (Figure S3a) of the SI Appendix in [2].

* The same null hypothesis, but taking neighboring residues into account, is tested in [codon_test_tripeptides.R](https://github.com/gonzalez-delgado/synco/blob/main/R/codon_test_tripeptides.R). Here, the codon-specific Ramachandran plots contain conformations coming from a fixed tripeptide (fragment of three consecutive amino-acids). This analysis uses the function [get_tripeptides](https://github.com/gonzalez-delgado/synco/blob/main/R/get_tripeptides.R), which uses the sequence information of the [dataset](https://doi.org/10.7910/DVN/5P81D4) provided in [3] to extract neighbors' identities. The code reproduces the analysis presented in Section E (Figure S3b) of the SI Appendix in [2].

* The simulation study described in Section B of the SI Appendix in [2] is reproduced in [simulation_study.R](https://github.com/gonzalez-delgado/synco/blob/main/R/simulation_study.R). This file produces Figure 1 in [2] and Figure S1 of its SI Appendix.

The correspondence between the results in [2] and the scripts is the following:

| Item in the paper | Script |
|---|---|
| Figure 1 | `R/simulation_study.R` |
| Figure 2A (experimental dataset) | `R/codon_test.R` |
| Figure 2B (AlphaFold database) | `R/codon_test.R`, with `do_AF2 <- TRUE` |
| SI Appendix, Section B, Figure S1 | `R/simulation_study.R` |
| SI Appendix, Section D, Figure S3a | `R/codon_test.R`, with `do_angles <- TRUE` |
| SI Appendix, Section E, Figure S3b | `R/codon_test_tripeptides.R` (uses `R/get_tripeptides.R`) |

For any inquires, please file an [issue](https://github.com/gonzalez-delgado/synco/issues) or [contact us](mailto:javier.gonzalez-delgado@ensai.fr).

### Related work

Check [Akeju & Cope paper](https://doi.org/10.1093/gbe/evae080) for a complementary analysis of the codon and bond angles correlation described in [Rosenberg _et al._ 2022](https://doi.org/10.1038/s41467-022-30390-9).

### References

[1] González-Delgado, J., González-Sanz, A., Cortés, J., & Neuvial, P. (2023). Two-sample goodness-of-fit tests on the flat torus based on Wasserstein distance and their relevance to structural biology. <i>Electron. J. Statist</i>., 17(1): 1547–1586. [https://doi.org/10.1214/23-EJS2135](https://doi.org/10.1214/23-EJS2135).

[2] González-Delgado, J., Mier, P., Bernadó, P., Neuvial, P. & Cortés, J. (2025). The dependence of the amino acid backbone conformation on the translated synonymous codon is not statistically significant. <i>Proc. Natl. Acad. Sci. U.S.A.</i>, 122(24): e2503264122. [https://doi.org/10.1073/pnas.2503264122](https://doi.org/10.1073/pnas.2503264122).

[3] Rosenberg, A.A., Marx, A. & Bronstein, A.M. (2022). Codon-specific Ramachandran plots show amino acid backbone conformation depends on identity of the translated codon. <i>Nat Commun</i>, 13, 2815. [https://doi.org/10.1038/s41467-022-30390-9](https://doi.org/10.1038/s41467-022-30390-9).

[4] Akeju, O.J., Cope, A. L. (2024). Re-examining Correlations Between Synonymous Codon Usage and Protein Bond Angles in Escherichia coli. <i>Genome Biology and Evolution</i>, 16(5): evae080. [https://doi.org/10.1093/gbe/evae080](https://doi.org/10.1093/gbe/evae080).





