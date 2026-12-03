# DNA Sequence Classification Using Random Forest

## Project Overview

This project uses DNA sequence analysis and machine learning to classify two gene markers, **COI-5P** and **28S**, from wasp DNA sequences belonging to the genus *Cotesia*.

The project uses R and the Bioconductor package **Biostrings** to extract sequence characteristics, including nucleotide proportions, dinucleotide frequencies, and trinucleotide frequencies.

These sequence characteristics are then used as input variables for a **Random Forest classification model**, which learns to distinguish between the two gene markers.

The model is evaluated using a separate validation dataset to examine how accurately it can classify sequences it has not previously encountered.

## Project Objectives

- Clean and filter DNA sequence data.
- Examine sequence lengths and nucleotide composition.
- Calculate nucleotide, dinucleotide, and trinucleotide frequencies.
- Prepare training and validation datasets.
- Train Random Forest models to distinguish between COI-5P and 28S.
- Evaluate classification performance using a confusion matrix.

## Tools and Packages

The project was developed using R and the following packages:

| Package | Purpose |
|---|---|
| `tidyverse` | Data manipulation and cleaning |
| `Biostrings` | DNA sequence analysis and nucleotide frequency calculations |
| `randomForest` | Random Forest classification |
| `viridis` | Colour palettes for data visualization |
| `conflicted` | Resolving conflicts between R package functions |

## Workflow

### 1. Data Import

The wasp DNA sequence dataset (`wasps.tsv`) is imported into R using `read_tsv()`.

The dataset contains DNA sequences and associated information, including genus names, gene markers, and process IDs.

### 2. Data Filtering and Cleaning

The dataset is filtered to retain sequences belonging to two gene markers:

- **COI-5P:** Cytochrome c oxidase subunit I, 5' region.
- **28S:** 28S ribosomal RNA.

The sequences are then cleaned by:

- Removing sequences without nucleotide information.
- Removing gaps from DNA sequences.
- Removing leading ambiguous nucleotides (N).
- Filtering out sequences containing more than 5% ambiguous nucleotides.
- Filtering COI-5P sequences based on their sequence length percentiles.

### 3. DNA Sequence Feature Extraction

DNA sequences are converted into `DNAStringSet` format using Biostrings.

Three types of sequence characteristics are calculated:

**Nucleotide proportions**

Measures the proportion of individual nucleotides within each sequence:

- Adenine (A)
- Thymine (T)
- Guanine (G)
- Cytosine (C)

**Dinucleotide frequencies**

Measures how frequently pairs of consecutive nucleotides occur.

Examples: AA, AT, CG, GC.

**Trinucleotide frequencies**

Measures how frequently combinations of three consecutive nucleotides occur.

Examples: AAA, ATG, CGT, GCA.

These measurements provide numerical representations of DNA sequences that can be used by machine learning algorithms.

### 4. Preparing Training and Validation Datasets

Only sequences belonging to the genus *Cotesia* are retained for classification.

The dataset is divided into two groups:

| Dataset | COI-5P | 28S | Total |
|---|---:|---:|---:|
| Training | 62 | 62 | 124 |
| Validation | 20 | 20 | 40 |

**Training dataset:** Used to teach the Random Forest model how to recognize patterns associated with each gene marker.

**Validation dataset:** Used to test the model's ability to classify sequences that were not included in the training process.

Random seeds are specified using `set.seed()` to make the random selection reproducible.

### 5. Random Forest Classification

Random Forest is a supervised machine learning algorithm that uses multiple decision trees to classify data.

In this project:

- **Input variables (predictors):** Numerical DNA sequence characteristics.
- **Target variable (response):** Gene marker (COI-5P or 28S).
- **Number of trees:** 50.

Each decision tree learns patterns from the training dataset and makes its own prediction.

The trees then vote on the final classification. The gene marker receiving the most votes becomes the model's prediction.

Two Random Forest models are created using different selections of sequence features.

### 6. Model Evaluation

The trained Random Forest model is used to predict gene markers in the validation dataset.

A confusion matrix is generated to compare:

- **Observed:** The actual gene marker associated with each sequence.
- **Predicted:** The gene marker assigned by the Random Forest model.

Correct classifications appear along the diagonal of the confusion matrix, while incorrect classifications appear outside the diagonal.

This provides an initial assessment of how well the model distinguishes between COI-5P and 28S.

## Key Machine Learning Concepts

| Concept | Description |
|---|---|
| Supervised learning | Learning from examples with known classifications |
| Classification | Assigning observations to predefined categories |
| Predictor variables | Input measurements used to make predictions |
| Decision tree | A series of questions used to classify observations |
| Random Forest | Multiple decision trees that vote on a final prediction |
| Training data | Data used to teach the model |
| Validation data | Separate data used to evaluate the model |
| Confusion matrix | Compares actual classifications with predicted classifications |

## Repository Structure

```text
project/
│
├── data/
│   └── wasps.tsv
│
├── scripts/
│   └── classification.R
│
└── README.md
```

*Note: Adjust the script filename and folder structure to match the actual repository.*

## Learning Outcomes

Through this project, the following was explored:

- DNA sequence processing and quality filtering.
- Nucleotide composition analysis.
- Dinucleotide and trinucleotide frequency calculations.
- Preparing datasets for supervised machine learning.
- Training Random Forest classification models in R.
- Evaluating predictions using confusion matrices.

## Future Directions

Potential extensions include:

- Comparing classification performance using different DNA sequence features.
- Investigating which sequence characteristics contribute most to classification.
- Testing different numbers of decision trees.
- Evaluating model performance using additional wasp sequences.
- Exploring other classification algorithms.

## Technologies

**R | Tidyverse | Biostrings | Random Forest | Bioinformatics | Machine Learning**