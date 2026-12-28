# Evolutionary genomics

Collaborative, AI-assisted benchmark using entirely synthetic data. No original biological samples or private research results are distributed.

## Methods and observed results
- msprime and PSMC: three independent 60 Mb simulations recover the intermediate bottleneck; recent Ne estimates are unstable. Replicates are not bootstraps.
- Dsuite, Patterson D and D+: two explicit coalescent scenarios (ILS-only and a migration pulse). Dsuite also detected a significant result in the ILS-only realization; different block definitions and lack of replicated calibration preclude claims of superiority.
- CODEML: foreground omega 1.17027, background 0.14893; exploratory likelihood comparison p=0.289, no evidence of positive selection.
- DILS: 200 independent loci, 12 haplotypes per population, 14 model variants, 7,000 multilocus simulations per pilot. Both pilots recovered the AM family. The homogeneous generating model AM_1M_1N was not recovered at the subtype level; selected variants differed (AM_2M_2N, AM_1M_2N). Votes are not posterior probabilities.
- Conditional ABC-RF: 500 reference simulations per variant, 250 trees; broad 95% posterior quantile intervals. Estimates are conditional on AM_1M_1N and AM_2M_2N using pilot 1, not full native DILS estimation or validation. The full posterior refinement and goodness-of-fit were not executed.

## Figures
![PSMC](figures/P10_PSMC_replicates.svg)
![D and D+](figures/P10_D_Dplus.svg)
![DILS comparison (pilot 1)](figures/P10_DILS_model_comparison.svg)
![Parameter recovery](figures/parameter_recovery.svg)
![Joint spectrum](figures/joint_sfs.svg)

![ABBA–BABA counts](figures/abba_baba.svg)

## Reproduce
Use a Linux environment with Python, msprime, PSMC, Dsuite, PAML CODEML, DILS (including msnsam), R with abcrf and viridis, and Conda environments containing the corresponding programs. Run `python3 scripts/BASE_P10_evolution.py --help` and `python3 scripts/BASE_P10_ampliacion.py --help`; the latter creates four DILS input scenarios. Run the DILS pilot using `python3 scripts/BASE_P10_DILS_piloto.py --help` in a dedicated workspace following its required directory structure (`resultados/BASE/P10_extended_*`). Then run `python3 scripts/BASE_P10_DILS_parametros.py --help` on the first pilot with AM_2M_2N selected. These are archived benchmark drivers; local installation paths are parameters, and private logs must not be committed. The reduced DILS pilot is not the complete native DILS workflow. No original DILS source is redistributed.

## Evidence
[Initial controls](evidence/initial/) · [Coalescent scenarios](evidence/extended/) · [DILS pilot 1](evidence/dils_run1/) · [DILS pilot 2](evidence/dils_run2/) · [Conditional parameters](evidence/parameters/). Only allowlisted, path-free tables are included. Full reference simulations are regenerated, not distributed.

## References and upstream tools
- [msprime](https://tskit.dev/msprime/docs/stable/)
- [PSMC](https://github.com/lh3/psmc)
- [Dsuite](https://github.com/millanek/Dsuite)
- [DILS](https://github.com/dils-popgen/dils)
- [PAML](https://github.com/abacus-gene/paml)
- [Leveraging shared ancestral variation to detect local introgression (D+)](https://doi.org/10.1371/journal.pgen.1010155)
