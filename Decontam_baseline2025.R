############ SOCIOBIOME INFLUENCES ORAL MICROBIOME AMONG INDIGENOUS AUSTRALIANS  #######################
#title: "DCP_decontam"
#author: "Sonia Nath"
#date 17/11/24

# 3 steps; 
#1. EBC+ PCR; 
#2. CW
#3. Environmental controls

# Introduction

#This is a script to run decontam on the raw data of oral microbiome transplant study. The filtering would done in two steps. There were three types on control in the data. The curette wash, PCR controls and EBCs the extraction blanks. 
#In the first step we will filter out the contaminants detected in the real controls, EBC and PCR. 
#The table-filtered-controls-EBC-PCR.qza would be used, and the sample-metadata.tsv
#See:
#<https://benjjneb.github.io/decontam/vignettes/decontam_intro.html>
#Also see: 
#  <https://forum.qiime2.org/t/tutorial-integrating-qiime2-and-r-for-data-visualization-and-analysis-using-qiime2r/4121>
  
## 1. Step 1. Library all the packages and set the directory

library(decontam)
library(phyloseq)
library(ggplot2)
library(qiime2R)
library(dplyr)
library(readr)



getwd()
setwd("/Users/a1799090/DCP_analysis0425")

#Check that metadata has column to distinguish EBCs from biological samples

metadata <- read_tsv("sample_metadata.tsv", col_names = TRUE)
View(metadata)


## Step 2. Importing the data
#Import the metadata table and feature table into phyloseq.
ps <- qza_to_phyloseq(features = "table-filtered-controls-EBC-PCR.qza",
                      metadata = "sample_metadata.tsv")
## Inspect metadata columns
ps
head(sample_data(ps))
 # 298 samples


## Step 3. Inspecting the library sizes
df <- as.data.frame(sample_data(ps))

#Convert sample_data into a ggplot-friendly data.frame.
#Add column for sequence sums of each sample
df$LibrarySize <- sample_sums(ps)
df <- df[order(df$LibrarySize),]

#Add column to make row number “Index” number for plot
df$Index <- seq(nrow(df))

library_plotraw <- ggplot(data=df, aes(x=Index, y=LibrarySize, color=Control)) + geom_point()
library_plotraw
ggsave(library_plotraw, filename = "library_plotraw.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')

## Step 4. Running Decontam
#Identifying contaminants prevalence.Identifying contaminants can be done by either DNA concentration or prevalence. Since we don't have concentrations, we'll use prevalence method
sample_data(ps)$is.neg <- sample_data(ps)$Control == "Y"
contamdf.prev <- isContaminant(ps, method="prevalence", neg="is.neg")
table(contamdf.prev$contaminant) 

head(which(contamdf.prev$contaminant))

#Gives true and false. True is for contaminants present
#FALSE| TRUE
#------------
#2027  |  24   

#Plot histogram to determine what score to use as threshold to identify contaminants. This is an important to do, in case the threshold varies from the default.

plot_histogram <- ggplot(data = contamdf.prev, aes(x=p)) +
  geom_histogram(binwidth = 0.02) +
  labs(x = 'Decontam Score', y='Number of ASVs') +
  scale_x_continuous(breaks = seq(0, 1, 0.05))

plot_histogram

ggsave(plot_histogram, filename = "decontam_histogramraw.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')


#From this plot we can see that there is a large peak starting after a score of 0.55.So, will use 0.65 as cutoff score to identify contaminants.

contamdf.prev.055 <- isContaminant(ps, method="prevalence", neg="is.neg", threshold=0.55)
table(contamdf.prev.055$contaminant)

#This shows 90 contaminants vs the previous 43
FALSE | TRUE
--------------
 2009 |  42
#Filter to contaminants only. 1031 false, 30 true and create save file table. 

contamdf.prev.055.true <- dplyr::filter(contamdf.prev.055, contaminant == "TRUE")

write.table(contamdf.prev.055.true, file = "contaminants_list_cutoff_060.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)

#Format table so that it's consistent with QIIME 2's formatting.
#Only select first column for new table.

library(tibble)
contamdf.prev.055.true <- rownames_to_column(contamdf.prev.055.true, var="featureid")
contams_to_remove <- select(contamdf.prev.055.true, featureid)

#Add a new blank column called "Frequency
contams_to_remove$Frequency <- NA

#*Finally the steps and the list of contaminants that we will filter from our qza. file in QIIME 2*

write.table(contams_to_remove, file= "contams_to_remove_raw.tsv",
            sep = "\t", quote= FALSE, col.names= TRUE, row.names= FALSE)

#Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$Control == "Y", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$Control == "N", ps.pa)

#Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev.055$contaminant)
plot_prevalence <- ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() + xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

plot_prevalence

ggsave(plot_prevalence, filename = "decontam_prevalence_plot.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')


total_taxonomy <- qiime2R::read_qza("taxonomy.qza")
head(total_taxonomy$data)
total_taxonomy <- parse_taxonomy(total_taxonomy$data)

#Convert row names to column in dataframes
library(data.table)

total_taxonomy <- tibble::rownames_to_column(parsed_tax, "featureid")
contamdf.prev.055.true <- tibble::rownames_to_column(contamdf.prev.055.true, "featureid")

#Join tables to find taxonomy of contaminants
contaminants_taxonomy_silva <- dplyr::semi_join(total_taxonomy, contamdf.prev.055.true, by = "featureid")

## Save table
write.table(contaminants_taxonomy_silva, file = "contaminants_list.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)

#Contaminants by phylum level
contams <- read_tsv("contaminants_list.tsv")

contams_phy <- contams %>%
  group_by(Phylum) %>%
  summarise(Count = n())

contams_phy <- arrange(contams_phy, desc(contams_phy$Count))
contams_phy %>%
  print(n = 85)
write.table(contams_phy, file = "contaminants_by_phylum.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)

#Contaminants by GENUS level
contams <- read_tsv("contaminants_list.tsv")
contams_genus <- contams %>%
  group_by(Genus) %>%
  summarise(Count = n())
contams_genus <- arrange(contams_genus, desc(contams_genus$Count))

contams_genus %>%
  print(n = 85)

##SAVE TABLE
write.table(contams_genus, file = "contaminants_by_genus.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)
#####################################################################################
#########################Step 2 CW####################################################

## 1. Step 1. Library all the packages and set the directory

library(decontam)
library(phyloseq)
library(ggplot2)
library(qiime2R)
library(dplyr)
library(readr)

getwd()
setwd("/Users/a1799090/DCP_analysis")

#Check that metadata has column to distinguish EBCs from biological samples

metadata <- read_tsv("sample_metadata.tsv", col_names = TRUE)
View(metadata)


## Step 2. Importing the data
#Import the metadata table and feature table into phyloseq.
ps <- qza_to_phyloseq(features = "table-filtered-controls-CW-ENV.qza",
                      metadata = "sample_metadata.tsv")
## Inspect metadata columns
ps

## Step 3. Inspecting the library sizes
df <- as.data.frame(sample_data(ps))

#Convert sample_data into a ggplot-friendly data.frame.
#Add column for sequence sums of each sample
df$LibrarySize <- sample_sums(ps)
df <- df[order(df$LibrarySize),]

#Add column to make row number “Index” number for plot
df$Index <- seq(nrow(df))

library_plotraw <- ggplot(data=df, aes(x=Index, y=LibrarySize, color=Control)) + geom_point()
library_plotraw
ggsave(library_plotraw, filename = "library_plotraw.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')

## Step 4. Running Decontam
#Identifying contaminants prevalence.Identifying contaminants can be done by either DNA concentration or prevalence. Since we don't have concentrations, we'll use prevalence method
sample_data(ps)$is.neg <- sample_data(ps)$Control == "Y"
contamdf.prev <- isContaminant(ps, method="prevalence", neg="is.neg")
table(contamdf.prev$contaminant) 

head(which(contamdf.prev$contaminant))
#Gives true and false. True is for contaminants present
#FALSE| TRUE
#------------
#  1991  |  5   

#Plot histogram to determine what score to use as threshold to identify contaminants. This is an important to do, in case the threshold varies from the default.

plot_histogram <- ggplot(data = contamdf.prev, aes(x=p)) +
  geom_histogram(binwidth = 0.02) +
  labs(x = 'Decontam Score', y='Number of ASVs') +
  scale_x_continuous(breaks = seq(0, 1, 0.05))

plot_histogram

ggsave(plot_histogram, filename = "decontam_histogramraw.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')

#From this plot we can see that there is a large peak starting after a score of 0.57.So, will use 0.47 as cutoff score to identify contaminants.

contamdf.prev.055 <- isContaminant(ps, method="prevalence", neg="is.neg", threshold=0.47)
table(contamdf.prev.055$contaminant)

#This shows 18 contaminants vs the previous 43
#FALSE | TRUE
--------------
  2004 |  38
#Filter to contaminants only. 1031 false, 30 true and create save file table. 

contamdf.prev.055.true <- dplyr::filter(contamdf.prev.055, contaminant == "TRUE")

write.table(contamdf.prev.055.true, file = "contaminants_list_cutoff_055.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)

#Format table so that it's consistent with QIIME 2's formatting.
#Only select first column for new table.

library(tibble)
contamdf.prev.055.true <- rownames_to_column(contamdf.prev.055.true, var="featureid")
contams_to_remove <- select(contamdf.prev.055.true, featureid)

#Add a new blank column called "Frequency
contams_to_remove$Frequency <- NA

#*Finally the steps and the list of contaminants that we will filter from our qza. file in QIIME 2*

write.table(contams_to_remove, file= "contams_to_remove_raw.tsv",
            sep = "\t", quote= FALSE, col.names= TRUE, row.names= FALSE)

#Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$Control == "Y", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$Control == "N", ps.pa)

#Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev.055$contaminant)
plot_prevalence <- ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() + xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

plot_prevalence

ggsave(plot_prevalence, filename = "decontam_prevalence_plot.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')


total_taxonomy <- read_qza("taxonomy.qza")
head(total_taxonomy$data)
total_taxonomy <- parse_taxonomy(total_taxonomy$data)

#Convert row names to column in dataframes
library(data.table)

total_taxonomy <- tibble::rownames_to_column(total_taxonomy, "featureid")
contamdf.prev.055.true <- tibble::rownames_to_column(contamdf.prev.055.true, "featureid")

#Join tables to find taxonomy of contaminants
contaminants_taxonomy_silva <- dplyr::semi_join(total_taxonomy, contamdf.prev.055.true, by = "featureid")

## Save table
write.table(contaminants_taxonomy_silva, file = "contaminants_list.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)

#Contaminants by phylum level

contams <- read_tsv("contaminants_list.tsv")

contams_phy <- contams %>%
  group_by(Phylum) %>%
  summarise(Count = n())

contams_phy <- arrange(contams_phy, desc(contams_phy$Count))
contams_phy %>%
  print(n = 40)
write.table(contams_phy, file = "contaminants_by_phylum.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)

#Contaminants by GENUS level
contams <- read_tsv("contaminants_list.tsv")
contams_genus <- contams %>%
  group_by(Genus) %>%
  summarise(Count = n())
contams_genus <- arrange(contams_genus, desc(contams_genus$Count))

contams_genus %>%
  print(n = 40)

##SAVE TABLE
write.table(contams_genus, file = "contaminants_by_genus.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)


#####################################################################################
#########################Step 3 Environmental controls ENV ####################################################

## 1. Step 1. Library all the packages and set the directory

library(decontam)
library(phyloseq)
library(ggplot2)
library(qiime2R)
library(dplyr)
library(readr)

getwd()
setwd("/Users/a1799090/DCP_analysis")

#Check that metadata has column to distinguish EBCs from biological samples

metadata <- read_tsv("sample_metadata.tsv", col_names = TRUE)
View(metadata)


## Step 2. Importing the data
#Import the metadata table and feature table into phyloseq.
ps <- qza_to_phyloseq(features = "table-filtered-controls-ENV.qza",
                      metadata = "sample_metadata.tsv")
## Inspect metadata columns
ps

## Step 3. Inspecting the library sizes
df <- as.data.frame(sample_data(ps))

#Convert sample_data into a ggplot-friendly data.frame.
#Add column for sequence sums of each sample
df$LibrarySize <- sample_sums(ps)
df <- df[order(df$LibrarySize),]

#Add column to make row number “Index” number for plot
df$Index <- seq(nrow(df))

library_plotraw <- ggplot(data=df, aes(x=Index, y=LibrarySize, color=Control)) + geom_point()
library_plotraw
ggsave(library_plotraw, filename = "library_plotraw.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')

## Step 4. Running Decontam
#Identifying contaminants prevalence.Identifying contaminants can be done by either DNA concentration or prevalence. Since we don't have concentrations, we'll use prevalence method
sample_data(ps)$is.neg <- sample_data(ps)$Control == "Y"
contamdf.prev <- isContaminant(ps, method="prevalence", neg="is.neg")
table(contamdf.prev$contaminant) 

head(which(contamdf.prev$contaminant))
Gives true and false. True is for contaminants present
FALSE| TRUE
------------
 2049 |  65   

#Plot histogram to determine what score to use as threshold to identify contaminants. This is an important to do, in case the threshold varies from the default.

plot_histogram <- ggplot(data = contamdf.prev, aes(x=p)) +
  geom_histogram(binwidth = 0.02) +
  labs(x = 'Decontam Score', y='Number of ASVs') +
  scale_x_continuous(breaks = seq(0, 1, 0.05))

plot_histogram

ggsave(plot_histogram, filename = "decontam_histogramraw.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')

#From this plot we can see that there is a large peak starting after a score of 0.57.So, will use 0.57 as cutoff score to identify contaminants.

contamdf.prev.057 <- isContaminant(ps, method="prevalence", neg="is.neg", threshold=0.57)
table(contamdf.prev.057$contaminant)
```
This shows 18 contaminants vs the previous 43
FALSE | TRUE
--------------
  2022 |  92
#Filter to contaminants only. 1031 false, 30 true and create save file table. 

contamdf.prev.057.true <- dplyr::filter(contamdf.prev.057, contaminant == "TRUE")

write.table(contamdf.prev.057.true, file = "contaminants_list_cutoff_057.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)

#Format table so that it's consistent with QIIME 2's formatting.
#Only select first column for new table.

library(tibble)
contamdf.prev.057.true <- rownames_to_column(contamdf.prev.057.true, var="featureid")
contams_to_remove <- select(contamdf.prev.057.true, featureid)

#Add a new blank column called "Frequency
contams_to_remove$Frequency <- NA

#*Finally the steps and the list of contaminants that we will filter from our qza. file in QIIME 2*

write.table(contams_to_remove, file= "contams_to_remove_raw.tsv",
            sep = "\t", quote= FALSE, col.names= TRUE, row.names= FALSE)

#Make phyloseq object of presence-absence in negative controls and true samples
ps.pa <- transform_sample_counts(ps, function(abund) 1*(abund>0))
ps.pa.neg <- prune_samples(sample_data(ps.pa)$Control == "Y", ps.pa)
ps.pa.pos <- prune_samples(sample_data(ps.pa)$Control == "N", ps.pa)

#Make data.frame of prevalence in positive and negative samples
df.pa <- data.frame(pa.pos=taxa_sums(ps.pa.pos), pa.neg=taxa_sums(ps.pa.neg),
                    contaminant=contamdf.prev.057$contaminant)
plot_prevalence <- ggplot(data=df.pa, aes(x=pa.neg, y=pa.pos, color=contaminant)) + geom_point() + xlab("Prevalence (Negative Controls)") + ylab("Prevalence (True Samples)")

plot_prevalence

ggsave(plot_prevalence, filename = "decontam_prevalence_plot.tiff",
       height = 5, width = 7, dpi = 300, units = "in", device='tiff')


total_taxonomy <- read_qza("taxonomy.qza")
head(total_taxonomy$data)
total_taxonomy <- parse_taxonomy(total_taxonomy$data)

#Convert row names to column in dataframes
library(data.table)

total_taxonomy <- tibble::rownames_to_column(total_taxonomy, "featureid")
contamdf.prev.057.true <- tibble::rownames_to_column(contamdf.prev.057.true, "featureid")

#Join tables to find taxonomy of contaminants
contaminants_taxonomy_silva <- dplyr::semi_join(total_taxonomy, contamdf.prev.057.true, by = "featureid")

## Save table
write.table(contaminants_taxonomy_silva, file = "contaminants_list.tsv", 
            sep="\t", quote = FALSE, col.names=TRUE, row.names=FALSE)
