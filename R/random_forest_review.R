# Removing past data in global env ---- 
rm(list = ls())

# Installing packages ----
#install.packages("tidyverse") 
#install.packages("viridis") 
#install.packages("BiocManager")
#install.packages("randomForest")
#BiocManager::install("Biostrings")

library(tidyverse)
conflicted::conflicts_prefer(dplyr::filter())
library(Biostrings)
library(viridis)
library(randomForest)
conflicted::conflicts_prefer(base::as.factor)


# Reading in data ----

df_cotesia <- read_tsv("../data/wasps.tsv", locale = locale(encoding = "Latin1"))


# Inspecting data ----

# Counting amount of markers  
df_cotesia.bymarker <- df_cotesia |> 
  filter(!is.na(nucleotides)) |> 
  count(markercode) |> 
  arrange(desc(n)) |> 
  print()


# Filtering out popular markers ----
dfCOI28S <- df_cotesia |> 
  filter(!is.na(nucleotides)) |> 
  filter(markercode == "COI-5P" | markercode == "28S")

# | means "Or" so we are filtering the main data set to keep COI-5P and 28S

# Removing unnecessary variable 
rm("df_cotesia.bymarker")

# Checking if filtering worked

sum(is.na(dfCOI28S$nucleotides))

# Cleaning out Ns and gaps 

dfSeq <- dfCOI28S |> 
  mutate(nucleotides2 = nucleotides) |> 
  mutate(nucleotides2 = str_remove(nucleotides2, "^[-N]+")) |> 
  mutate(nucleotides2 = str_remove(nucleotides2, "^[-N]+$")) |> 
  mutate(nucleotides2 = str_remove_all(nucleotides2, "-+")) |> 
  filter(str_count(nucleotides2, "N") <= (0.05 * str_count(nucleotides)))

# The final filter argument keeps sequences where the number of N nucleotides is less than 5%
# (str_count(nucleotides2, "N"), means count the amount of Ns in nucleotides2 column
# (0.05 * str_count(nucleotides), means count sequence length in nucleotides and take 5% of that count 
# <=,  less or equal to 
# Then think of it like an equation, total N count is less or equal to 5% of sequence length

# Creating percentiles to filter for sequence lengths 
q1 <- quantile(
  nchar(dfSeq$nucleotides2[dfSeq$markercode == "COI-5P"]), 
  probs = 0.25, 
  na.rm = TRUE
  )
q1

q3 <- quantile(
  nchar(dfSeq$nucleotides2[dfSeq$markercode == "COI-5P"]), 
  probs = 0.75, 
  na.rm = TRUE
)
q3

# quantile() computes percentiles
# nchar(dfSeq$nucleotides2[dfSeq$markercode == "xyz"]) counts the number of characters in each DNA sequence in the specific marker  
# probs = x, calculates the x percentile 
# na.rm = TRUE, removes NA 


# Filtering based on sequence length 

dfSeq <- dfSeq |> 
  filter(
    (
      (str_count(nucleotides2) >= q1 & 
         str_count(nucleotides2) <= q3 & 
         markercode == "COI-5P") | markercode == "28S"
      )
    )

# The above says to take dfSeq, count the amount of characters in nucleotides2 and filter out sequence lengths that are less than q1 and greater than q3, only selecting COI-5P and 28S 
# which were previously calculated, meaning sequences between 585-658 nucleotides

# Checking to see if correct

dim(dfSeq)
unique(dfSeq$markercode)
table(dfSeq$markercode)
sum(is.na(dfSeq$nucleotides2))
summary(str_count(dfSeq$nucleotides2[dfSeq$markercode == "COI-5P"]))
summary(str_count(dfSeq$nucleotides2[dfSeq$markercode == "28S"]))


# Calculating sequence featues ----

# Converting to DNAStringSet
dfSeq <- as.data.frame(dfSeq)
dfSeq$nucleotides2 <- DNAStringSet(dfSeq$nucleotides2)
class(dfSeq$nucleotides2)

# counting individual nucleotides 
dfSeq <- cbind(dfSeq, as.data.frame(letterFrequency(dfSeq$nucleotides2, letters = c("A", "C","G", "T"))))

# cbind(), combines columns 

# Calculating nucleotide proportions 
dfSeq$Aprop <- (dfSeq$A) / (dfSeq$A + dfSeq$T + dfSeq$C + dfSeq$G)

dfSeq$Tprop <- (dfSeq$T) / (dfSeq$A + dfSeq$T + dfSeq$C + dfSeq$G)

dfSeq$Gprop <- (dfSeq$G) / (dfSeq$A + dfSeq$T + dfSeq$C + dfSeq$G)

# the dfSeq$Xprop creates new columns called Xprop, if indexing and you put a new name after $, you create a new column 
# proportion calculation is nucleotide X count/total
# This is done for each sequence within dfSeq

# Calculating dinucleotide frequencies 
dfSeq <- cbind(dfSeq, as.data.frame(dinucleotideFrequency(dfSeq$nucleotides2, as.prob = TRUE)))
dfSeq <- cbind(dfSeq, as.data.frame(trinucleotideFrequency(dfSeq$nucleotides2, as.prob = TRUE)))

# dinucleotideFrequency(), calculates the dinucleotide pairs within the sequences 
# trinucleotideFrequency(), calculates the trinucleotide combinations within the sequences 

# Training classification model ----

# Prepping Cotesia set
dfCotesia <- dfSeq[dfSeq$genus_name == "Cotesia", ]
unique(dfCotesia$genus_name)

# The above only keeps values of the Cotesia genus

# Storing nuceltotides2 values as a character to be able to create training dataset 
dfCotesia$nucleotides2 <- as.character(dfCotesia$nucleotides2)

# Checking amount of sequences per gene 
table(dfCotesia$markercode)


# Creating validation dataset 

#setting seed, as we are using randomization in next step, and we want results to be reproducible.
set.seed(217)

dfValidation <- dfCotesia |> 
  group_by(markercode) |> 
  sample_n(20)
# sample_n(), randomly selects sequences from each marker group

# check if selection is correct
table(dfValidation$markercode)


# Creating training dataset
# Sets another random seed to make the sampling reproducible.
set.seed(13)

dfTraining <- dfCotesia |> 
  filter(!processid %in% dfValidation$processid) |> 
  group_by(markercode) |> 
  sample_n(62)

# Take dfCotesia, remove the sequences already selected for validation, group by marker and select 62 sequences. 

# checking to see if selection worked
table(dfTraining$markercode)

# display columns names helping with column selection when building model 

names(dfTraining)

# Building machine learning model ----

# Random forest model for dinucleotide proprotion
gene_classifier <- randomForest::randomForest(x = dfTraining[, 86:88], y = as.factor(dfTraining$markercode), ntree = 50, importance = TRUE)

gene_classifier

# randomForest::randomForest(), create random forest model
# x = ..., predictor variables (input data to make predictions)
# y = ..., what to predict (genes in this case)
# ntree = ..., number of decision trees (trees that distinguish between the two markers using the input data)
# importance = ..., calculates input variable importance (how useful it is for predictions)


# Random forest model for trinucleotide proprotion
gene_classifier2 <- randomForest(x = dfTraining[, 86:87], y = as.factor(dfTraining$markercode), ntree = 50, importance = TRUE)

gene_classifier2

# Predicting validation set 
predictValidation <- predict(gene_classifier, dfValidation[, c(70, 86:88)])
predictValidation

# This tests our created model 
# predict(), uses the random forest model gene_classifier to classify the dfValidation set 
# The output tells us what gene corresponds to sequence number

table(observed = dfValidation$markercode, predicted = predictValidation)

# the above creates a confusion matrix comparing actual results vs predicted values 
# observed means actual using dfValidation dataset 
# predicted is what random forest predicted 
# table(), compares the actuals vs predicted 


