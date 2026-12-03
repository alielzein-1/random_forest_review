# Removing past data in global env ----

rm(list = ls())

# Installing and loading packages ----

# Install packages (only needed once)
# install.packages("tidyverse")
# install.packages("viridis")
# install.packages("BiocManager")
# install.packages("randomForest")
# BiocManager::install("Biostrings")

# Load packages into R
library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(Biostrings)
library(viridis)
library(randomForest)
conflicted::conflicts_prefer(base::as.factor)

# Reading in data ----
df_cotesia_int <- read_tsv("../data/wasps.tsv", locale = locale(encoding = "Latin1"))

# Inspecting data ----

# Count the number of DNA sequences available for each gene marker
df_cotesia.bymarker <- df_cotesia_int |> 
  filter(!is.na(nucleotides)) |> 
  count(markercode) |> 
  arrange(desc(n)) |> 
  print()

# filter(!is.na(nucleotides)) removes rows without DNA sequence data
# count(markercode) counts the number of sequences belonging to each marker
# arrange(desc(n)) sorts the results from most to least sequences
# print() displays the resulting table

# Filtering out popular markers ----

# Keep only sequences belonging to COI-5P and 28S
dfCOI28S <- df_cotesia_int |> 
  filter(!is.na(nucleotides)) |> 
  filter(markercode == "COI-5P" | markercode == "28S")

# | means OR
# == checks whether a value matches a specified condition
# This means we keep sequences belonging to either COI-5P or 28S

# Removing unnecessary variable
rm("df_cotesia.bymarker")

# Checking if filtering worked
sum(is.na(dfCOI28S$nucleotides))

# Cleaning out Ns and gaps ----

dfSeq <- dfCOI28S |> 
  mutate(nucleotides2 = nucleotides) |> 
  mutate(nucleotides2 = str_remove(nucleotides2, "^[-N]+")) |> 
  mutate(nucleotides2 = str_remove(nucleotides2, "^[-N]+$")) |> 
  mutate(nucleotides2 = str_remove_all(nucleotides2, "-+")) |> 
  filter(str_count(nucleotides2, "N") <= (0.05 * str_count(nucleotides)))

# nucleotides2 is a new column containing a copy of the original DNA sequences
# str_remove() removes matching characters from a sequence
# "^[-N]+" removes Ns and gaps (-) at the beginning of a sequence
# "^[-N]+$" identifies sequences made entirely of Ns and gaps
# str_remove_all() removes all remaining gaps (-) throughout the sequence

# The final filter keeps sequences where the number of Ns
# is no more than 5% of the original sequence length.
# str_count(nucleotides2, "N") counts the number of Ns remaining
# in the cleaned DNA sequence.
# 0.05 * str_count(nucleotides) calculates 5% of the original
# sequence length.
# <= means less than or equal to.
# This removes sequences containing too many unknown nucleotides,
# helping retain sequences with more reliable DNA information.


# Creating percentiles to filter for sequence lengths ----

# Calculate the 25th percentile (Q1) of COI-5P sequence lengths
q1 <- quantile(
  nchar(dfSeq$nucleotides2[dfSeq$markercode == "COI-5P"]), 
  probs = 0.25, 
  na.rm = TRUE
)
q1

# Calculate the 75th percentile (Q3) of COI-5P sequence lengths
q3 <- quantile(
  nchar(dfSeq$nucleotides2[dfSeq$markercode == "COI-5P"]), 
  probs = 0.75, 
  na.rm = TRUE
)
q3

# quantile() calculates a specified percentile of a dataset
# nchar() counts the number of characters (nucleotides) in each DNA sequence.
# dfSeq$markercode == "COI-5P" selects only COI-5P sequences before calculating their lengths.
# probs = 0.25 calculates the 25th percentile (Q1)
# probs = 0.75 calculates the 75th percentile (Q3)
# na.rm = TRUE removes missing values before calculating the percentiles.
# Q1 and Q3 define the middle 50% of sequence lengths.
# These values will be used to remove unusually short and unusually long COI-5P sequences.


# Filtering based on sequence length ----
dfSeq <- dfSeq |> 
  filter(
    (
      (str_count(nucleotides2) >= q1 & 
         str_count(nucleotides2) <= q3 & 
         markercode == "COI-5P") | markercode == "28S"
    )
  )

# This condition keeps:
# 1. COI-5P sequences with lengths between Q1 and Q3.
# 2. All remaining 28S sequences.

# Checking to see if correct ----
# Check the number of rows and columns in the dataset
dim(dfSeq)

# Check which gene markers remain
unique(dfSeq$markercode)

# Count the number of sequences belonging to each marker
table(dfSeq$markercode)

# Count the number of missing DNA sequences
sum(is.na(dfSeq$nucleotides2))

# Summarize COI-5P sequence lengths
summary(str_count(dfSeq$nucleotides2[dfSeq$markercode == "COI-5P"]))

# Summarize 28S sequence lengths
summary(str_count(dfSeq$nucleotides2[dfSeq$markercode == "28S"]))

# summary() provides the minimum, maximum, median, mean and quartiles of the sequence lengths.

# Calculating sequence features ----

# Convert the dataset into a regular data frame
dfSeq <- as.data.frame(dfSeq)

# Convert DNA sequences into DNAStringSet format
# This allows us to use specialized Biostrings functions
dfSeq$nucleotides2 <- DNAStringSet(dfSeq$nucleotides2)

# Check the data type of the DNA sequence column
class(dfSeq$nucleotides2)

# Counting individual nucleotides ----

# Count the number of A, C, G and T nucleotides in each sequence
dfSeq <- cbind(dfSeq, as.data.frame(letterFrequency(dfSeq$nucleotides2, letters = c("A", "C","G", "T"))))

# letterFrequency() counts how often each specified nucleotide appears in each DNA sequence.
# cbind() combines the original dataset with the new columns.
# Four new columns are added:
# A = number of adenine nucleotides
# C = number of cytosine nucleotides
# G = number of guanine nucleotides
# T = number of thymine nucleotides


# Calculating nucleotide proportions ----

# Calculate the proportion of A nucleotides in each sequence
dfSeq$Aprop <- (dfSeq$A) / (dfSeq$A + dfSeq$T + dfSeq$C + dfSeq$G)

# Calculate the proportion of T nucleotides in each sequence
dfSeq$Tprop <- (dfSeq$T) / (dfSeq$A + dfSeq$T + dfSeq$C + dfSeq$G)

# Calculate the proportion of G nucleotides in each sequence
dfSeq$Gprop <- (dfSeq$G) / (dfSeq$A + dfSeq$T + dfSeq$C + dfSeq$G)

# dfSeq$Aprop creates a new column called Aprop, the same applies to Tprop and Gprop.
# Proportion = nucleotide count / total nucleotide count
# These calculations describe the nucleotide composition of each DNA sequence.
# Each sequence receives its own nucleotide proportions.


# Calculating dinucleotide frequencies ----

dfSeq <- cbind(dfSeq, as.data.frame(dinucleotideFrequency(dfSeq$nucleotides2, as.prob = TRUE)))

# dinucleotideFrequency() calculates the frequency of every possible pair of consecutive nucleotides.
# Examples of dinucleotides: AA, AT, AC, AG, TT, TC, TG, etc.
# as.prob = TRUE calculates proportions rather than reporting the raw number of occurrences.
# These frequencies describe how frequently different two-nucleotide combinations occur in each sequence.


# Calculating trinucleotide frequencies ----

dfSeq <- cbind(dfSeq, as.data.frame(trinucleotideFrequency(dfSeq$nucleotides2, as.prob = TRUE)))

# trinucleotideFrequency() calculates the frequency of every possible combination of three consecutive nucleotides.
# Examples of trinucleotides: AAA, AAT, ATG, CGT, GCA, etc.

# Training classification model ----

# Preparing the Cotesia dataset ----

# Keep only sequences belonging to the Cotesia genus
dfCotesia <- dfSeq[dfSeq$genus_name == "Cotesia", ]

# Check which genus names remain in the dataset
unique(dfCotesia$genus_name)

# Preparing DNA sequences for the training dataset ----

# Convert DNAStringSet values back into character format
dfCotesia$nucleotides2 <- as.character(dfCotesia$nucleotides2)

# This to make future datasets 

# Checking amount of sequences for each gene ----

table(dfCotesia$markercode)

# table() counts how many sequences belong to each gene marker.
# We check this to make sure there are enough sequences
# from both COI-5P and 28S to create training and validation datasets.


# Creating validation dataset ----

# Set a random seed so that the random selection and can be reproduced when the script is run again.
set.seed(217)

dfValidation <- dfCotesia |> 
  group_by(markercode) |> 
  sample_n(20)

# sample_n(20) randomly selects 20 sequences from each group.
# This creates a validation dataset containing: 20 COI-5P sequences & 20 28S sequences

# Validation data is kept separate from training data. It will be used later to test how well the model classifies sequences it has not previously seen.

# Check if selection is correct
table(dfValidation$markercode)


# Creating training dataset ----

# Set another random seed to make the selection reproducible
set.seed(13)

dfTraining <- dfCotesia |> 
  filter(!processid %in% dfValidation$processid) |> 
  group_by(markercode) |> 
  sample_n(62)

# The above removes sequences that have already been selected for the validation dataset therefore keeping sequences whose processid is NOT in the validation dataset.
# The training dataset is used to teach the Random Forest model how to recognize differences between the two markers.

# Keeping training and validation sequences separate prevents the model from being tested on sequences it was trained on.


# Checking to see if selection worked
table(dfTraining$markercode)


# Display column names ----

# Display all column names to help identify which features will be used as inputs when building the classification model.
names(dfTraining)


# Building machine learning model ----

# What is classification?

# Classification is a type of supervised machine learning.
# It involves using known examples to teach a model how to assign new observations into predefined categories.


# In this project, the categories are: COI-5P and 28S. The model learns from DNA sequence features and uses these patterns to predict which marker a sequence belongs to.

# What is Random Forest?

# Random Forest is a machine learning method that uses multiple decision trees to make a classification. A decision tree is like a flowchart that asks a series of questions about the input data.

# For example, a tree might ask:
# Is the frequency of a particular dinucleotide above 0.05? Depending on the answer, it follows a different branch and eventually predicts a gene marker.

# Each decision tree can ask different questions and learn different patterns from the training data.

# Random Forest creates multiple decision trees. Each tree makes its own prediction about the gene marker. The trees then vote on the final classification. The gene marker receiving the most votes becomes the final prediction.

# This means that the final classification is based on the combined predictions of multiple trees.


# Random forest model for dinucleotide proportion ----

gene_classifier <- randomForest::randomForest(x = dfTraining[, 86:88], y = as.factor(dfTraining$markercode), ntree = 50, importance = TRUE)

gene_classifier

# randomForest::randomForest() creates the Random Forest model.
# x = predictor variables (input information). These are the DNA sequence features the model uses to identify differences between gene markers.
# y = response variable (what we want to predict). Here, the model is learning to distinguish between COI-5P and 28S.
# as.factor() tells R that markercode represents categories rather than numerical measurements.
# ntree = 50 specifies the number of decision trees created by the Random Forest model.
# Each tree makes its own prediction, and the trees vote to determine the final classification.
# importance = TRUE calculates how useful each predictor variable is when distinguishing between the gene markers.


# Random forest model for trinucleotide proportion ----

gene_classifier2 <- randomForest(x = dfTraining[, 86:87], y = as.factor(dfTraining$markercode), ntree = 50, importance = TRUE)

gene_classifier2

# This model compares two features.

# The output for both random forest models ----

# Type of random forest: classification
# The model is predicting categories (gene types), rather than numerical values.

# Number of trees: 50
# The Random Forest contains 50 individual decision trees.
# Each tree makes its own prediction, and the predictions are combined through majority voting.

# No. of variables tried at each split: 1
# At each decision point, the tree randomly considers 1 available feature when deciding how to split the data into branches.

# OOB estimate of error rate: 0%
# OOB (Out-of-Bag) error estimates how often the model incorrectly classifies training sequences that were left out of a tree's training sample.
# An error rate of 0% means no incorrect OOB classifications were observed.

# Confusion Matrix ----
# Compares the actual gene classifications (rows) against the model's predictions (columns).

# Class.error
# Shows the proportion of incorrectly classified sequences for each gene category.

# Predicting validation set ----

predictValidation <- predict(gene_classifier, dfValidation[, c(70, 86:88)])
predictValidation

# predict() uses the trained Random Forest model to classify sequences in the validation dataset. gene_classifier is the trained model being used to make predictions. 

# dfValidation contains the sequences we want to classify.The selected columns provide the input information used by the model to make its predictions.

# The model examines the DNA sequence features and predicts whether each sequence belongs to COI-5P or 28S.
# The output displays one prediction for each sequence.


# Comparing actual and predicted classifications ----

table(observed = dfValidation$markercode, predicted = predictValidation)

# table() creates a confusion matrix.A confusion matrix compares the actual classifications with the classifications predicted by the model.
# observed = the actual gene marker recorded in the dataset.
# predicted = the gene marker assigned by the Random Forest model.
# The rows represent the actual gene markers.
# The columns represent the predicted gene markers.
# Values along the diagonal represent correct predictions.
# Values outside the diagonal represent incorrect predictions.



