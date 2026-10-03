[![DOI](https://zenodo.org/badge/1116378984.svg)](https://doi.org/10.5281/zenodo.23124182)

# GTcomplex evaluation scripts and benchmark data

This repository provides evaluation scripts and benchmark datasets for assessing the performance of [GTcomplex](https://github.com/minmarg/gtcomplex) against other complex alignment tools across seven distinct datasets.

## Description

The repository is organized as follows:

* `cls_mmCIF_alg0_cov07/`: Results of clustering the entire Protein Data Bank (PDB).

* `cls_protnacpxs_alg0_cov07/`: Results of clustering PDB protein-nucleic acid assemblies.

* `commands-pdb`: Commented commands for running alignment tools and evaluating results on the Ref-2-100 and Full-PDB datasets.

* `commands-viruses`: Commands for running alignment tools and evaluating results on the Viral-C dataset.

* `commands-na`: Commented commands for running alignment tools and evaluating results on the NA-2-100 dataset.

* `commands-pdb-asm`: Commented commands for running alignment tools and evaluating results on the Ref-BA-2-100 dataset.

* `commands-prot-na-asm`: Commands for running alignment tools and evaluating results on the ProtNA-BA-100 dataset.

* `commands-na-asm`: Commands for running alignment tools and evaluating results on the NA-BA-2-100 dataset.

* `queries2100_protein.lst`: List of query protein complexes for the Ref-2-100 and Full-PDB datasets.

* `queries2100_na.lst`: List of query nucleic acid complexes for the NA-2-100 dataset.

* `queries2100_asm_protein.lst`: List of query protein assemblies for the Ref-BA-2-100 dataset.

* `query-protein-na-complexes.lst`: List of query protein-nucleic acid assemblies for the ProtNA-BA-100 dataset.

* `queries_asm2100_na.lst`: List of query nucleic acid assemblies for the NA-BA-2-100 dataset.

* `refn2100_protein.lst`: List of subject (reference) protein complexes for the Ref-2-100 dataset.

* `refn2100_na.lst`: List of subject nucleic acid complexes for the NA-2-100 dataset.

* `refn2100_asm_protein.lst`: List of subject (reference) protein assemblies for the Ref-BA-2-100 dataset.

* `protein-na-complexes.lst`: List of subject (reference) protein-nucleic acid assemblies for the ProtNA-BA-100 dataset.

* `refn_asm2100_na.lst`: List of subject nucleic acid assemblies for the NA-BA-2-100 dataset.

* `queries2100_protein_mod1/`: Directory containing query complexes for the Ref-2-100 and Full-PDB datasets.

* `virus-complexes/`: Directory containing virus complexes for the Viral-C dataset.

* `scripts_and_programs/`: Scripts and programs used by the command files in the `commands-*` files. All `.pl` and `.py` scripts print a short help message when invoked with the `-h` option.

  The main evaluation script is `get_complex_tmscores_gdtts.pl`, which computes TM-scores, RMSD, and GDT_TS values from provided alignments. Several path variables defined at the beginning of the script must be set appropriately:

  * `$TMalign`: Path to the TM-align executable. TM-align version 20220412 was used for benchmarking.
  * `$TMalignRNA`: Path to an adapted version of TM-align (Zhang & Skolnick, Nucleic Acids Research 33, 2005) that supports TM-score calculations for nucleic acid structures. The adapted source code is provided as `TMalign_RNA.cpp` (two relevant lines are commented in the script).
  * `$TMscore`: Path to an adapted TM-score program (Zhang & Skolnick, Proteins 57, 2004) used to compute normalized GDT_TS scores constrained by a given alignment. The adapted source code is provided as `TMscore_GDT_TS_from_alignment.cpp`.

* `plot_scripts/`: Scripts for generating plots of the benchmark results.

  * `plot_TMscores_refn2100.sh`, `plot_TMscores_pdb.sh`, `plot_TMscores_viral_03.sh`, `plot_TMscores_na_02.sh`, `plot_TMscores_refn2100_asm.sh`, `plot_TMscores_protna_asm.sh`, and `plot_TMscores_na_015_asm.sh` generate the main results plots for the Ref-2-100, Full-PDB, Viral-C, NA-2-100, Ref-BA-2-100, ProtNA-BA-100, and NA-BA-2-100 datasets, respectively.
  * The `_bestrev.sh` suffix indicates a reciprocal alignment analysis, which retains the higher-scoring of the two alignments.
  * `plot_scatter_refn2100.sh`, `plot_scatter_na.sh`, `plot_scatter_refn2100_asm.sh`, `plot_scatter_protna_asm.sh`, and `plot_scatter_na_asm.sh` generate scatter plots for the Ref-2-100, NA-2-100, Ref-BA-2-100, ProtNA-BA-100, and NA-BA-2-100 datasets, respectively.
  * `plot_sens_refn2100.sh`, `plot_sens_mmCIF.sh`, `plot_na_sens_refn2100.sh`, `plot_sens_refn2100_asm.sh`, `plot_sens_protna_asm.sh`, and `plot_sens_na_asm.sh` generate sensitivity plots for the Ref-2-100, Full-PDB, NA-2-100, Ref-BA-2-100, ProtNA-BA-100, and NA-BA-2-100 datasets, respectively.

* `benchmark_data_Ref-2-100/`: Benchmark data for the Ref-2-100 dataset. When using the plotting scripts in `plot_scripts/`, the files in this directory should be moved one level up.

* `benchmark_data_Full-PDB/`: Benchmark data for the Full-PDB dataset.

* `benchmark_data_Viral-C/`: Benchmark data for the Viral-C dataset.

* `benchmark_data_NA-2-100/`: Benchmark data for the NA-2-100 dataset.

* `benchmark_data_Ref-BA-2-100/`: Benchmark data for the Ref-BA-2-100 dataset.

* `benchmark_data_ProtNA-BA-100/`: Benchmark data for the ProtNA-BA-100 dataset.

* `benchmark_data_NA-BA-2-100/`: Benchmark data for the NA-BA-2-100 dataset.

## Citation

If you use, reference, or otherwise benefit from these scripts or data, please cite:

* [GTcomplex](https://github.com/minmarg/gtcomplex)


