# ncorf-kmer-classification
Machine learning on Ribo-seq ncORFs with k-mer frequencies: negative set construction, locus-level leakage control and codon usage analysis. PhD thesis code.
# ncORF classification from k-mer frequencies

Code for the PhD thesis of Nayane de Souza (Chapter 5). The work asks whether
k-mer frequencies can distinguish Ribo-seq-identified ncORFs from negative
sequences, and shows how the construction of the negative set and the
train/test split affect the performance that gets measured.

## Method summary

- **Positives:** 28,359 Ribo-seq ncORFs (GENCODE v45; Chothani et al., 2026),
  in seven types (uORF, uoORF, intORF, dORF, doORF, lncRNA-ORF, PT-ORF).
- **Negatives (1:1):** Altschul-Erickson shuffling (k = 2), which preserves
  dinucleotide counts, the start and stop codons, and introduces no in-frame
  internal stop. Mononucleotide shuffling (k = 1), common in the literature,
  was discarded because it creates a compositional shortcut (CpG and UpA).
- **Features:** k-mer frequencies for k = 1 to 6 (~5,400 columns).
- **Models:** Random Forest with three class-imbalance strategies (random
  undersampling, class weights and Balanced Random Forest), on a binary task
  (ncORF vs negative) and on six multiclass configurations.
- **Evaluation:** train/test split and locus-grouped cross-validation, so that
  ORFs from the same locus never fall on both sides of the split.

## Requirements

Python 3.11 or later.

```
pip install numpy pandas scipy scikit-learn imbalanced-learn matplotlib seaborn
```

## Scripts

### Negative-set generation

| Script | What it does |
|---|---|
| `shuffle_kmer_negatives.py` | Generates negatives by k-mer-preserving shuffling (default k = 2, Altschul-Erickson). Each negative is checked before it is written: same counts, same edges, no internal stop. |
| `bio_negatives.py`, `bio_negatives_fast.py` | Biological negatives, taken from regions with no evidence of translation. |

### Training and evaluation

| Script | What it does |
|---|---|
| `rf_kmer_binary_eval.py` | Trains and evaluates the binary model (ncORF vs negative). `--groups` switches to the locus-grouped split. |
| `rf_kmer_multiclass_eval.py` | The same for the multiclass configurations. |
| `ablation_columns.py` | Drops columns from the k-mer matrix for the control runs (without k = 1 and 2; without stop-codon k-mers). |
| `collapse_binary.py` | Collapses multiclass predictions into ncORF vs negative, for comparison with the binary model. Does not retrain. |
| `locus_split/comandos_servidor.sh` | The exact commands of the locus-split runs. |

### Locus-level leakage control

| Script | What it does |
|---|---|
| `locus_groups.py` | Groups ORFs into loci from the GENCODE Ribo-seq ORF BED12: same chromosome and strand, overlapping exons, closed transitively. |
| `leakage_check.py` | Labels each test sample as having no neighbour, a neighbour only in the test set, or a neighbour in the training set, and measures performance in each group. Does not retrain. |

### Composition and codon usage

| Script | What it does |
|---|---|
| `cg_ta_distribution.py` | Observed/expected ratios of CpG and UpA in positives and negatives. |
| `rscu_por_classe.py` | Relative synonymous codon usage (RSCU) per class. |
| `start_codons.py` | Start codons per ORF type, read from the sequence itself. |
| `stops_por_frame.py` | Stop codons per reading frame, in positives and negatives. |
| `fickett_baseline.py` | Baseline using the Fickett statistic. |
| `published_cpg/` | Measures CpG and UpA in published sORF datasets (MiPepid, DeepCPP) and reconstructs the PsORFs negative-set protocol. |

### Figures

| Script | Figure |
|---|---|
| `confusion_extra.py` | Confusion matrix in three readings: recall, precision and ncORFs only. |
| `figura_confusao.py` | The same, writing one CSV per panel and with no seaborn dependency. |
| `figura_destino_erros.py` | Where predictions go, per type: correct type, another type, or negative. |
| `figura_vazamento_por_tipo.py` | Effect of locus redundancy, per ncORF type, with bootstrap 95% CIs. |
| `diagrama_trabalho.py`, `metodologia_fluxograma.py` | Diagrams of the experimental design. |

## Reproducing the Chapter 5 figures

The prediction CSVs in `dados/` let the figures be rebuilt without repeating
the training, which is the slow part.

```bash
# Figure: effect of locus leakage, by ncORF type
python3 figura_vazamento_por_tipo.py dados/leakage_samples_5cl.csv \
    --out figuras/vazamento_por_tipo_5cl

# Figure: destination of the predictions, by type
python3 figura_destino_erros.py dados/leakage_samples_5cl.csv \
    --out figuras/destino_erros_5cl

# Figure: confusion matrices (locus-split model)
python3 confusion_extra.py dados/EXP-locus-noK12_5cl_BRF_Test_Predictions.csv \
    --out figuras/confusao_5cl_locus.png
```

To rebuild from the raw data, the order is: `shuffle_kmer_negatives.py` →
k-mer extraction → `ablation_columns.py` (for the controls) →
`locus_groups.py` → `rf_kmer_binary_eval.py` and
`rf_kmer_multiclass_eval.py` with `--groups` → `leakage_check.py` and the
figure scripts.

## Data

| File | What it is |
|---|---|
| `dados/locus_groups.csv` | Locus groups for all ORFs. |
| `dados/leakage_samples_5cl.csv` | Test predictions (5cl, random split) with the neighbour category of each sample. |
| `dados/EXP-locus-*_Test_Predictions.csv` | Test predictions of the locus-split models. |

The k-mer matrices are not in the repository because of their size. The
positive sequences come from GENCODE v45 and Chothani et al. (2026).

## License

MIT.
