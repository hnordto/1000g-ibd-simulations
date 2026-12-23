# IBD-based genotype simulations from 1000 Genomes data

This repository contains scripts for carrying out genotype simulations and IBD segment detection for individuals of various pairwise pedigree relationships. 

Genotypes are based on identity-by-descent (IBD) simulations and founder genotypes from 2504 individuals from 1000 Genomes Phase 3. 

After processing of the genotype data, applying a MAF filter of 0.1%, 553790 biallelic SNPs across all autosomes (chromosomes 1-22) were retained.

[Ped-sim](https://github.com/williamslab/ped-sim) [(Caballero et al., 2019)](https://doi.org/10.1371/journal.pgen.1007979) simulates IBD segments for a specified set of pairwise relationships. Then, it uses individuals in the processed 1000 Genomes data as founders, and assigns genotypes to the relatives based on their simulated IBD sharing. 100 simulations were carried out in batches of 10 for each of the following relationships: parent-child, half-siblings, avuncular, grandparent-grandchild, first cousins, first cousins once removed, second cousins, second cousins once removed, third cousins, and third cousins once removed.

[IBIS](https://github.com/williamslab/ibis) [(Seidman et al., 2020)](https://doi.org/10.1016/j.ajhg.2020.02.012) takes the simulated genotype data as input and detects IBD segments between the individuals.

The resulting IBD segments can be used to test IBD segment-based software for relationship prediction on realistic segments. Examples of software include [IBDrel](https://github.com/hnordto/ibdrel), [IBDKinship](https://github.com/ChenHuaLab/IBDKinship) [(Chen et al., 2027)](https://doi.org/10.1016/j.fsigen.2026.103589) and the [Bayes classifier](https://github.com/jeshaitan/mutual-information-relatedness-inference) developed by [Smith et al., 2022](https://doi.org/10.1093/g3journal/jkac072).

The complete pipeline is based on variants and genetic maps aligned to GRCh37 (hg19) human reference genome.

## Details

### Download and process founder genotype data

- [01_download_vcf.sh](scripts/01_download_vcf.sh): Download VCF files from the [1000 Genomes Phase 3](https://www.internationalgenome.org/data-portal/data-collection/phase3) project, available [here](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/). The data is mapped to the [GRCh37](https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence/) human reference genome.
- [02_manifest.R](scripts/02_manifest.R): Process the GSA Array v4.0 manifest file, available [here](https://support.illumina.com/downloads/global-screening-array-v4-product-files.html), containing information on approximately XXX,XXX SNPs.
- [03_extract_matching_variants.sh](scripts/03_extract_matching_variants.sh): Extracts variants at positions overlapping the GSA panel. This retains all types of variants.
- [04_match.R](scripts/04_match.R): Match the 1000 Genomes variants with the GSA panel. Only retain compatible biallelic SNPs. Store the positions in separate files per chromosome.
- [05_founders.R](scripts/05_founders.R): Use the positions from the previous script and the list of known samples in the 1000 Genomes data set to get the final list of positions and samples to be subsetted from the VCFs.
- [06_founder_genotypes.sh](scripts/06_founder_genotypes.sh): Extract final genotypes per chromosome according to the finalized GSA marker positions and samples from previous steps.
- [07_final_vcf_qc.R](scripts/07_final_vcf_qc.R): Final quality control and validation of the founder genotype VCF file. 

### Simulate genotype data conditioned on IBD

- [08_mapfile.sh](scripts/08_mapfile.sh): Download and process the sex-specific genetic map described in [Bhérer et al., 2017](https://doi.org/10.1038/ncomms14994).
- [09_pedsim.sh](scripts/09_pedsim.sh): Run [Ped-sim](https://github.com/williamslab/ped-sim) v1.4.7 with default parameters, and the downloaded genetic map. Uses interference parameters from [Campbell et al., 2015](https://doi.org/10.1038/ncomms7260). Output are VCF files containing genoypes for the simulated relatives.

### Detect IBD segments

- [10_ibis.sh](scripts/10_ibis.sh): Run [IBIS](https://github.com/williamslab/ibis) v1.20.9 with default parameters. Data are first converted to PLINK binary format using [PLINK](https://www.cog-genomics.org/plink2/) v1.9. Output are files containing IBD segments in centiMorgans.
- [11_relationship_inference.R](scripts/11_relationship_inference.R): Post-process IBD segments to formats suitable for relatedness inference. Writes to formats expected by [IBDrel](https://doi.org/10.1016/j.fsigen.2026.103589), [IBDKinship](https://github.com/ChenHuaLab/IBDKinship) and the Bayes classifier by [Smith et al., 2022](https://doi.org/10.1093/g3journal/jkac072).

### References

Caballero M, Seidman DN, Qiao Y, Sannerud J, Dyer TD, et al. (2019) Crossover interference and sex-specific genetic maps shape identical by descent sharing in close relatives. *PLOS Genetics* 15(12): e1007979. https://doi.org/10.1371/journal.pgen.1007979

Campbell, C., Furlotte, N., Eriksson, N. et al. Escape from crossover interference increases with maternal age. *Nat Commun* 6, 6260 (2015). https://doi.org/10.1038/ncomms7260

Chen, J., Ji, X., Chi, L., Xiong, M., Wu, L., Fu, M., Yang, F., Zhang, S., Li, C., & Chen, H. (2027). IBDKinship: An LR-based kinship analysis method for distant relatives up to the seventh degree using IBD segments. *Forensic Science International: Genetics*, 86, 103589. https://doi.org/10.1016/j.fsigen.2026.103589

Bhérer, C., Campbell, C. & Auton, A. Refined genetic maps reveal sexual dimorphism in human meiotic recombination at multiple scales. *Nat Commun* 8, 14994 (2017). https://doi.org/10.1038/ncomms14994

Seidman, D. N., Shenoy, S. A., Kim, M., Babu, R., Woods, I. G., Dyer, T. D., Lehman, D. M., Curran, J. E., Duggirala, R., Blangero, J., & Williams, A. L. (2020). Rapid, phase-free detection of long identity-by-descent segments enables effective relationship classification. *The American Journal of Human Genetics*, 106(4), 453–466. https://doi.org/10.1016/j.ajhg.2020.02.012

Smith, J., Qiao, Y., & Williams, A. L. (2022). Evaluating the utility of identity-by-descent segment numbers for relatedness inference via information theory and classification. *G3 Genes|Genomes|Genetics*, 12(6), jkac072. https://doi.org/10.1093/g3journal/jkac072
