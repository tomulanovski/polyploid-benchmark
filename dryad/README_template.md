# Data for: How Reliable Are Reconstructions of Complex Polyploid Histories? A Benchmark of Phylogenetic Inference Methods

Tom Ulanovski, Ronen Shtein, Jérôme Tubiana, Tal Pupko and Itay Mayrose. Simulated and empirical gene tree
datasets and the networks inferred from them by the polyploid network inference methods of the benchmark in
Ulanovski T., Shtein R., Tubiana J., Pupko T., Mayrose I. How Reliable Are Reconstructions of Complex Polyploid
Histories? A Benchmark of Phylogenetic Inference Methods. bioRxiv, doi:10.64898/2026.11.26.769415. The code that simulates the data, runs
the methods and scores the results is at https://github.com/tomulanovski/polyploid-benchmark.

## Contents

```
data/model_networks/<network>.tre      the 21 model networks of the simulations, as MUL-trees
data/empirical/<dataset>/              the 12 empirical datasets
results/<label>/empirical/<dataset>/   each method's result on each empirical dataset
data/simulated/<config>/<network>/rep<k>/   the simulated datasets
results/<label>/simulated/<config>/...      each method's result on each simulated dataset
distributions/                         substitution rates and GTR parameters the simulation samples from
code/                                  the scripts that built this package from the original analysis folders
```

Everything but this README comes in `.tar.gz` archives: `simulated_<config>` and `results_<config>` for each
configuration, and `empirical_and_model_networks` for the rest. Extract them all in one folder to get the tree
above: `for f in *.tar.gz; do tar -xzf "$f"; done`.

Configurations: `conf_ils_{low,medium,high}_10M` (ILS only, Ne 200,000, 1,000,000 and 2,000,000),
`conf_dup_loss_{low,medium,high}_10M[_ne1M|_ne2M]` (duplication and loss rates 1e-9, 1e-8 and 1e-7 per gene per
generation, at Ne 200,000, 1,000,000 or 2,000,000) and `conf_dup_loss_medium_10M_ne1M_fix{075,050,025}`
(homeolog retention 0.75, 0.50 and 0.25). 1000 gene trees and 5 replicates per network and configuration.
Morales-Briones_2021 is not in the retention configurations.

Result labels: `padre`, `grampa` (the first GRAMPAIter iteration), `grampa_iter`, `polyphest_p50`,
`polyphest_p70`, `polyphest_p90` (Polyphest at percentile 50, 70 and 90, simulated data), `polyphest`
(empirical data), `mpsugar` (MPAllopp, run with MP-SUGAR) and `alloppnet`.

## Formats

- Newick files hold one rooted tree per line. A leaf label is the taxon name, and the copies of a polyploid
  repeat the name (`(A,(B,(A,C)));`).
- `data/simulated/<config>/<network>/rep<k>/`: `gene_trees.nwk` (the gene trees in the order the methods
  received them), `simphy_gene_trees.nwk` and `simphy_species_tree.nwk` (the SimPhy output with SimPhy's labels),
  `simphy_params.txt` (simulation parameters and seeds) and, for the datasets AlloppNET was run on,
  `alignments/gene_<n>.fasta` with `alignments/taxon_map.tsv`.
- `data/empirical/<dataset>/`: `gene_trees.nwk`, `ploidy.tsv` (`taxon<TAB>copies`) and `species_tree.nwk`
  (the species tree GRAMPA and GRAMPAIter used).
- `results/<label>/<dataset_id>/`: `network.nwk` (the inferred MUL-tree or network) and `status.json`
  (`completed` or `failed`, with the method version and settings). A dataset without a folder for a label was not
  run with that method. A GRAMPAIter run that failed is scored with the GRAMPA result of the same dataset, as in
  the paper.

## Notes on the data

- In the retention configurations some gene trees hold a single leaf, where gene loss left one copy of a gene.
  The methods received them as they are.
- The SimPhy species tree of Morales-Briones_2021 repeats taxon names instead of numbering the copies.
- Empirical gene trees are the Notung-rooted trees given to GRAMPA, with taxon names as leaf labels. The copy
  numbers are those of the original studies, except Morales-Briones_2021, where they were inferred from the gene
  trees.
- Marcussen_2012 gene tree 2 of the original four has a trifurcating root and is left out. GRAMPA and GRAMPAIter
  had filtered it, together with tree 3, a tree with a polytomy that is kept here.
- The sources of the empirical datasets are listed in Supplementary Table S1 of the paper.

## Reproducing the results

Install the code (see its README), extract the archives, write a `config.yaml` with `data_root: data` and
`results_root: results`, and run `polybench evaluate` to score the results and `polybench paper` to make the
figures and tables.

## License

CC0 1.0. Please cite the paper and the original studies of the empirical datasets when you use them.
