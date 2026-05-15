args <- commandArgs(trailingOnly = TRUE)

## args 1 - cassSumm file ##
##args 2 - Barcode legned summary file ###
##args 3 - cluster information 
##args 4 - annotation file 
##args 5 - output file name (along with folder you want to save the file)
### create the pancel c plot from supplemental figure S2###
### function if the packages is missing ####
install_if_missing <- function(packages) {
  for (pkg in packages) {
    if (!requireNamespace(pkg, quietly = TRUE)) {
      install.packages(pkg, dependencies = TRUE, repos = "https://cloud.r-project.org")
    }
    suppressPackageStartupMessages(library(pkg, character.only = TRUE))
  }
}

## load the package to pass the arguments 
preq <- c("optparse")
install_if_missing(preq)
#suppressPackageStartupMessages(library(optparse))

### make the list of input ###
option_list <- list(make_option(c("-c", "--cassSumm"), type = "character", help = "cassSumm file from the STmut", metavar = "FILE"),
                    make_option(c("-b", "--barleg"), type = "character", help = "barcode legend file from STmut", metavar = "FILE"),
                    make_option(c("-g", "--graph_based"), type = "character", help = "graph based cluster informaion from cloupe", metavar = "FILE"),
                    make_option(c("-a", "--annotation"), type = "character", help = "annotation file", metavar = "FILE"),
                    make_option(c("-o", "--output"), type = "character", help = "output file prefix", metavar = "DIR"))

## parse the arguments
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

## mandatory arguments
if (is.null(opt$cassSumm) | is.null(opt$barleg) | is.null(opt$graph_based) | is.null(opt$annotation)) {
  print_help(opt_parser)
  stop("All inputs must be supplied", call. = FALSE)
}

## assgin the arguments ##
args <- c(opt$cassSumm, opt$barleg, opt$graph_based, opt$annotation, opt$output)

### load the libraries ###
packages <- c("data.table", "plyr", "dplyr", "pROC", "ggplot2", "arrow")
install_if_missing(packages)
# suppressPackageStartupMessages(library(data.table))
# suppressPackageStartupMessages(library(plyr))
# suppressPackageStartupMessages(library(dplyr))
# suppressPackageStartupMessages(library(pROC))

### get the data ###
#cassSumm <- fread(args[1])
cassSumm <- read_parquet(args[1])
setnames(cassSumm, old = "barcode",  new = "main_barcode")
print(dim(cassSumm))
message("CNV score imported")
## get barcode legend ###
barcode <- fread(args[2])
print(dim(barcode))
barcode_long <- barcode[, .(barcode = unlist(strsplit(merged_barcodes, ","))), by = main_barcode] ### convert the data into long format ### so we can combine the FDR, CNV score 
barcode_long[, barcode := trimws(barcode)]
print(head(barcode_long))
### sanity check 
print(length(unique(barcode_long$barcode))) ### should be same as the number of bins in the sample ####

## subset it and keep on the barcode, where the spots are included in the analysis ####
barcode_long_sub <- subset(barcode_long, main_barcode %in% cassSumm$main_barcode)
dim(barcode_long_sub)

### combine the CNV score and FDR ####
barcode_long_sub <- as.data.frame(barcode_long_sub)
barcode_long_sub$CNVscore <- left_join(barcode_long_sub, cassSumm, by = "main_barcode")$CNVScore
barcode_long_sub$FDR <- left_join(barcode_long_sub, cassSumm, by = "main_barcode")$FDR

#### get the annotation and cluster info ###
cluster_info <- fread(args[3])
str(cluster_info)
cluster_info$`Graph-based` <- gsub(" ", "", cluster_info$`Graph-based`)
print(head(cluster_info))
### import annotation file ###
annotation <- fread(args[4])
annotation$cluster <- gsub(" ", "", gsub("cluster", "Cluster", annotation$cluster))
str(annotation)

### add the annotation to cluster info ###
colnames(cluster_info) <- c("barcode", "cluster") ### change the column to match with previous data ##
cluster_info$annotate <- left_join(cluster_info, annotation, by = "cluster")$annotate
print(table(cluster_info$cluster, useNA = "always"))
print(table(cluster_info$annotate, useNA = "always"))
head(cluster_info)

print(setdiff(barcode_long_sub$barcode, cluster_info$barcode))

### combine with barcode_long_sub and create a one single data frame #####
barcode_long_sub$barcode <- as.character(barcode_long_sub$barcode)
cluster_info$barcode <- as.character(cluster_info$barcode)
barcode_long_sub <- left_join(barcode_long_sub, cluster_info, by = "barcode")
#barcode_long_sub %>% group_by(annotate) %>% summarise(mean = mean(FDR), median = median(FDR), max = max(FDR),min = min(FDR))
summ_cnvscore <- barcode_long_sub %>% group_by(annotate) %>% summarise(mean = mean(CNVscore), median = median(CNVscore), max = max(CNVscore),min = min(CNVscore))
print(summ_cnvscore)
print(str(barcode_long_sub))
#barcode_long_sub$classification <- left_join(barcode_long_sub, cassSumm, by = "spot")$tumor_call
#table(barcode_long_sub$annotate, barcode_long_sub$classification)
print("created the completed with all the bins and annnotation")
### run AUC-ROC analysis on this data ###
print("start running ROC analysis")
roc_obj <- roc(barcode_long_sub$annotate, barcode_long_sub$CNVscore)
cutoff <- coords(roc_obj, "best", ret=c("threshold", "specificity", "sensitivity"), best.method="youden")
print(cutoff)
print(auc(roc_obj))
#### cutoff less than zero and make it zero 
cutoff[[1]] <- ifelse(cutoff[[1]] < 0, 0, cutoff[[1]])
print(cutoff)
print("ROC analysis finished")
## based on the cutoff assign the label ###
barcode_long_sub <- barcode_long_sub %>%
  mutate(ROC_cat = case_when(
    CNVscore >= cutoff[[1]] & FDR <= 0.05  ~ "likely tumor",
    CNVscore >= cutoff[[1]] & FDR < 0.1 ~ "possible tumor",
    CNVscore > 0.1  & FDR >= 0.1 ~ "unclear",
    TRUE ~ "no tumor"
  ))
print(table(barcode_long_sub$ROC_cat))
print(table(barcode_long_sub$ROC_cat, barcode_long_sub$annotate))

ROC_cat <- ggplot(barcode_long_sub, aes(x = CNVscore, y = FDR)) + 
  geom_point(aes(color = ROC_cat), alpha = 0.3) + 
  theme_minimal() + 
  theme(legend.position = "bottom")
print("Plot to see the categories, CNV score and FDR value")
png(paste0(args[5], "_CNVscore_FDR_cateogory.png"), w = 4000, h = 4000, units = "px", res = 250)
ROC_cat
dev.off()

### extract data for cloupe ####
data_for_cloupe <- barcode_long_sub[,c("barcode", "ROC_cat")]
colnames(data_for_cloupe) <- c("barcode", "catAnnotation")
print(head(data_for_cloupe))
write.csv(data_for_cloupe, paste0(args[5], "_predicted_tumor_call_cloupe_projection.csv"), row.names = F, quote = F)
print("saved the data for cloupe")

write.csv(barcode_long_sub, row.names = F, quote = F, paste0(args[5], "_predicted_tumor_call_wholeFile.csv"))

barcode_long_sub2 <- barcode_long_sub[,c("main_barcode", "ROC_cat")]
x <- duplicated(barcode_long_sub2)
data_sub <- barcode_long_sub2[x == FALSE,]
prop <- as.data.frame(prop.table(table(data_sub$ROC_cat)))
print(prop)
colnames(prop) <- c("cat", "proportion")
write.csv(prop, row.names = F, quote = F, paste0(args[5], "_projection_proportions.csv"))
print("Saved the proportion")



print("saved the whole data for the future")
