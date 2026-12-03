# Cotesia DNA Sequence Classification Using Random Forest

## Project Overview

This project uses DNA sequence analysis and machine learning to classify gene markers in *Cotesia* species.

The analysis focuses on distinguishing between two gene markers: cytochrome c oxidase subunit I (COI-5P) and 28S ribosomal RNA (28S).

A Random Forest classification model is trained using nucleotide proportions and dinucleotide and trinucleotide frequencies extracted from DNA sequences.

## Objectives

- Inspect and explore BOLD sequence data.
- Filter and clean COI-5P and 28S nucleotide sequences.
- Examine and calculate nucleotide frequencies and proportions.
- Calculate dinucleotide and trinucleotide frequencies.
- Prepare training and validation datasets.
- Train Random Forest classification models using DNA sequence features.
- Evaluate model performance using out-of-bag (OOB) error and confusion matrices.
- Test the models using a separate validation dataset.

## Tools and Packages

- R
- tidyverse
- Biostrings
- viridis
- randomForest

## Repository Structure

- `data/`: Input DNA sequence dataset.
- `scripts/`: R scripts used for data cleaning, feature extraction, and classification.

## Analysis Workflow

1. Import and inspect the BOLD dataset.
2. Filter sequences belonging to COI-5P and 28S markers.
3. Clean nucleotide sequences by removing gaps and filtering sequences with excessive unknown nucleotides.
4. Filter COI-5P sequences based on sequence length percentiles.
5. Convert DNA sequences into Biostrings objects.
6. Calculate individual nucleotide counts and proportions.
7. Calculate dinucleotide and trinucleotide frequencies.
8. Filter sequences belonging to the *Cotesia* genus.
9. Divide the data into separate training and validation datasets.
10. Train Random Forest classification models using selected DNA sequence features.
11. Evaluate model performance using OOB error rates and confusion matrices.
12. Predict gene classifications for the validation dataset and compare predicted classifications against actual gene markers.

## Machine Learning Approach

Random Forest is a supervised machine learning algorithm that uses multiple decision trees to classify observations.

Each decision tree learns patterns from the DNA sequence features by asking a series of questions and making splits based on the available features.

The model combines predictions from multiple decision trees through majority voting to determine the final gene classification.

Two Random Forest models were created using different sets of DNA sequence features.

## Model Evaluation

Model performance is evaluated using:

- **Out-of-Bag (OOB) Error:** Estimates classification error using training sequences left out of individual trees during model training.
- **Confusion Matrix:** Compares actual gene classifications against predicted classifications.
- **Validation Dataset:** Tests model performance using DNA sequences kept separate from the training dataset.

## How to Run

1. Clone or download this repository.
2. Open the project in RStudio.
3. Install the required R packages.
4. Ensure the input dataset is located in the `data/` directory.
5. Run the R script in `scripts/`.

## Data Source

Sequence data obtained from the Barcode of Life Data Systems (BOLD). See the original dataset and its associated terms of use for details.