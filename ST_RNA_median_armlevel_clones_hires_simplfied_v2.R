args <- commandArgs(trailingOnly = TRUE)
print(args)

###args1 - cdt file 
###args2 - barcode legend
###args3 - cluster info file
###args4 - ordering cluster file
###args5 - sample name
###args6 - output_folder
###args7 - microdisection info file ####

out_file <- paste0(args[6], "/", args[5], "_tumor_clones_average.tsv")

### create a folder ###

print("created the output folder if it did not exist")

### create average for different clones from ST-RNA data ###
#### load packages ###
library(data.table)
library(dplyr)

#### import the cdt file ###
cdt <- fread(args[1])
print(dim(cdt))
message("Imported cdt file")

### read the barcode legend file ###
legend <- fread(args[2])
#print(colnames(legend))
setnames(legend, old = "main_barcode", new = "barcode")
message("Imported barcode legend file")

## import the annotation file ###
#annotate <- fread(args[4])
#print(colnames(annotate))
#annotate$cluster <- gsub(" ", "", gsub("cluster", "Cluster", annotate$cluster))
#print("imported annotation file")

### import the cluster info ###
cluster_info <- fread(args[3])
colnames(cluster_info) <- c("barcode", "cluster")
cluster_info$cluster <- gsub(" ", "", cluster_info$cluster)

#### merged cluster and annotation file ####
#cluster_info[annotate, annotate := i.annotate, on = .(cluster)]
#print(head(cluster_info))

### merge cluster annotation and legend file ###
legend <- left_join(legend, cluster_info, by = "barcode")
#print(head(legend))
message("cluster information and annotation are added to legend file")
#legend[annotate, annotate := i.annotate, on = .(cluster)] ### combine the annotation and barlegend file ###
#stopifnot(!is.na(legend$annotate))
#### import the ordering file ####
order <- fread(args[4], header = F)
colnames(order) <- c("cluster", "clones")
order$cluster <- gsub(" ", "", gsub("cluster", "Cluster", order$cluster))
#print(head(order))
#### combine to the barcode long sub ####
legend[order, clones := i.clones, on = .(cluster)]
legend <- na.omit(legend)
print(table(legend$clones, useNA = "always"))

### get the unique clones ###
clones_uni <- unique(legend$clones)

### get the column names for spot
annot_col  <- c(1L,2L)
annot_name <- names(cdt)[annot_col]
spot_cols  <- setdiff(names(cdt), annot_name)

### run through each clones and calculate the average ###
for(z in clones_uni) {
    print(z)
    target_spots <- legend[clones == z, barcode]
    valid_spots <- intersect(target_spots, spot_cols)
    if(length(valid_spots) > 0){
        cdt[, (valid_spots) := lapply(.SD, as.numeric), .SDcols = valid_spots]
        cdt[, paste0(args[5], "_", z, "_avg") := rowMeans(.SD, na.rm = TRUE), .SDcols = valid_spots]
    }
}

avg_colnames <- paste0(args[5], "_", clones_uni, "_avg")
final_merged_averages <- cdt[, .SD, .SDcols = c("CLID", "NAME", avg_colnames)]
tumor <- grepl("tumor", colnames(final_merged_averages))
cols <- colnames(final_merged_averages)[tumor]
cols
## new step added ####
normal <- grepl("immune|epithelia|other|endothelial|fibroblast|nevus", colnames(final_merged_averages), ignore.case = TRUE)
cols_n <- colnames(final_merged_averages)[normal]
cols_n

## calculate the proportion of normal bins in the whole tissue ### new step - adding proportion of normal bins ##
normal_clones <- legend[!grepl("tumor", clones), unique(clones)]
### convert legend into long format to calculate the proportion of normal clones in the whole tissue ###
#legend_long <- legend[, .(barcode2 = unlist(strsplit(barcodes, ","))), by = .(spot, clones)] ### convert the data into long format ### so we can combine the FDR, CNV score
legend_long <- legend[, .(barcode2 = unlist(strsplit(merged_barcodes, ","))), by = .(barcode, clones)] ### convert the data into long format ### so we can combine the FDR, CNV score
colnames(legend_long) <- c("spot", "clones", "barcode")
normal_clone_proportions <- legend_long[clones %in% normal_clones, .N, by = clones]
normal_clone_proportions[, proportion := N/sum(N)]
fwrite(normal_clone_proportions, paste0(args[6], "/", args[5], "_normal_clone_proportions.tsv"), quote = F, row.names = F)
print(paste0("normal clone proportions saved as ", args[6], "/", args[5], "_normal_clone_proportions.tsv"))
legend_long$clones <- gsub("tumor*.", "tumor", legend_long$clones)
whole_proportions <- legend_long[, .N, by = clones]
whole_proportions[, proportions := N/sum(N)]
fwrite(whole_proportions, paste0(args[6], "/", args[5], "_all_clone_proportions.tsv"), quote = F, row.names = F)
###### calculate the proportion of normal clones in the whole tissue and save that file ### new addition ended ####
new_name <- paste0(args[5], "_tumor_ST_RNA")
if(length(cols) > 1){
        final_merged_averages[, (new_name) := rowMeans(.SD, na.rm = TRUE), .SDcols = cols]
    } else if (length(cols) == 1) {
     old_name <- cols[1]   
     setnames(final_merged_averages, old_name, new_name)
    } else {
    message("No tumor clones found")
}

#### normal average ####
new_name_n <- paste0(args[5], "_normal_ST_RNA")
if (length(cols_n) > 1) {
  normal_clone_names <- sub(paste0("^", args[5], "_"), "", cols_n)
  normal_clone_names <- sub("_avg$", "", normal_clone_names)

  weights_n <- normal_clone_proportions[match(normal_clone_names, clones), proportion]

  keep <- !is.na(weights_n)
  cols_n_use <- cols_n[keep]
  weights_n <- weights_n[keep]

  weights_n <- weights_n / sum(weights_n)

  # weighted mean per row
  final_merged_averages[, (new_name_n) := matrixStats::rowWeightedMeans(as.matrix(.SD), w = weights_n, na.rm = TRUE), .SDcols = cols_n_use]

} else if (length(cols_n) == 1) {
  old_name <- cols_n[1]
  setnames(final_merged_averages, old_name, new_name_n)
} else {
  message("no changes")
}
### calculate the average for the tumor clones and normal clones  ### new step added ####

DT <- final_merged_averages
#print(head(DT))
setDT(DT)

### calculate based on the arm levels #####
## split the NAME column into different columns ###
DT[,c("chromosome", "range", "gene") := tstrsplit(NAME, ":", fixed = TRUE, keep = 1:3)]
DT[,c("start", "end") := tstrsplit(range, "-", fixed = TRUE)]
DT$start <- as.integer(DT$start)
DT$end <- as.integer(DT$end)


### import the arm level files ##
cent <- fread("/c4/home/varunachalam/00_reference/chr_centromere_start_end.tsv")
cent[, chromosome := as.character(chromosome)]

### add centromere information to the DT  ####
DT <- cent[DT, on = "chromosome"]

# assign arm label ##3
DT[, arm := fcase(end < cent_start, "p", start > cent_end,  "q", default = "cen")]
print(table(DT$arm))


### calculate the median for arm level ####
##### calculate the arm level median ###
condition_cols <- grep("_avg|ST_RNA", names(DT), value = TRUE)

DT_long <- melt(DT, 
                id.vars = c("chromosome", "arm"), 
                measure.vars = condition_cols,
                variable.name = "condition", 
                value.name = "log2_val")

#Create the chr_arm column and filter out 'cen'
DT_long[, chr_arm := paste0(chromosome,arm)]
#DT_long <- DT_long[arm != "cen"]

### calculate the median value ####
median_table <- DT_long[, .(median_log2 = mean(log2_val, na.rm = TRUE)), 
                        by = .(chr_arm, condition)]

#want the conditions back as columns (Wide format)
median_wide <- dcast(median_table, chr_arm ~ condition, value.var = "median_log2")

#median_wide <- median_wide %>% mutate(chr = gsub("p", "", gsub("q", "", chr_arm)))
#median_wide$chr <- as.numeric(median_wide$chr)
#setorder(median_wide, chr)

#### add a zero if the chromosome is not present ####
template <- CJ(chr = 1:23, arm = c("p", "q"))
template[, chr_arm := paste0(chr, arm)]
template <- template[,"chr_arm"]
final_dt <- merge(template, median_wide, by = "chr_arm", all.x = TRUE)
num_cols <- names(final_dt)[sapply(final_dt, is.numeric)]
for (j in num_cols) set(final_dt, which(is.na(final_dt[[j]])), j, 0)

final_dt <- final_dt %>% mutate(chr = gsub("p", "", gsub("q", "", chr_arm)))
final_dt$chr <- as.numeric(final_dt$chr)
setorder(final_dt, chr)

### save the final_dt by the sample name #####
fwrite(final_dt, out_file, quote = F, row.names = F)
print(paste0("arm level median file saved as ", out_file))

## calculate the median for microdisection region #### import the microdissection region info ###
out_file2 <- paste0(args[6], "/", args[5], "_microdissected_tumor_clones_average.tsv")
microdis <- fread(args[7])
print(colnames(microdis))
colnames(microdis) <- c("barcode", "region")
microdis[cluster_info, cluster := i.cluster, on = .(barcode)]
print("imported microdisected data")

### add this column to the legend file ###
legend_long <- legend[, .(barcode2 = unlist(strsplit(merged_barcodes, ","))), by = .(barcode, clones)] ### convert the data into long format ### so we can combine the FDR, CNV score 
colnames(legend_long) <- c("group_barcode", "clones", "barcode")
legend_long[microdis, region := i.region, on = .(barcode)]
legend_long$region <- gsub("DNA", "tumor", legend_long$region)
### subset the legend file to only tumor region ###
legend_tumor <- legend_long[grepl("Nevus|nevus|MIS|Invasive|Metastasis2|tumor|invasive|metastasis|DNA|meta", region, ignore.case = TRUE)]
print(table(legend_tumor$region))
#legend_tumor <- legend_tumor[grepl("^tumor", clones)] ## subset based on the clone information to keep the tumor bins ####
### calculate the proportion of each clone in the tumor region ## and save that file ###
clone_proportion <- legend_tumor[, .N, by = c("clones", "region")]
clone_proportion[, proportion := (N/sum(N)), by = "region"]
#clone_proportion <- clone_proportion[order(-proportion), by = "region"]
print(clone_proportion)
fwrite(clone_proportion, paste0(args[6], "/", args[5], "_tumor_clone_proportions.tsv"), quote = F, row.names = F)
print(paste0("tumor clone proportions saved as ", args[6], "/", args[5], "_tumor_clone_proportions.tsv"))
#clone_names <- clone_proportion[order(-proportion), clones]
#weights <- clone_proportion[,proportion]
#message("The order of the clones based on their proportion in the tumor region is: ", paste(clone_names, collapse = ", "))

### calculate the average for each clone in the microdissection region ###
tumor_clones <- unique(legend_tumor$clones)
disec <- unique(legend_tumor$region)
for(y in disec){
    print(y)
    legend_sub <- legend_tumor[region == y]
    for(z in tumor_clones) {
    print(z)
    target_spots <- legend_sub[clones == z, group_barcode]
    valid_spots <- intersect(target_spots, spot_cols)
    if(length(valid_spots) > 0){
        cdt[, (valid_spots) := lapply(.SD, as.numeric), .SDcols = valid_spots]
        cdt[, paste0(args[5], "_", z, "_", y, "_avg_MD") := rowMeans(.SD, na.rm = TRUE), .SDcols = valid_spots]
        #cdt[, paste0("Case0062_aggr", "_", z, "_", y, "_avg_MD") := rowMeans(.SD, na.rm = TRUE), .SDcols = valid_spots]
    }
    }
}

#avg_colnames <- paste0(args[4], "_", clone_names, "_avg_MD")
avg_colnames <- grep("_avg_MD", colnames(cdt), value = T)
#names(weights) <- avg_colnames
final_merged_averages <- cdt[, .SD, .SDcols = c("CLID", "NAME", avg_colnames)]
for (y in disec) {
    wsub <- clone_proportion[region == y, .(clones, proportion)]
    #cols <- paste0("Case0062_aggr", "_", wsub$clones, "_", y, "_avg_MD")
    cols <- paste0(args[5], "_", wsub$clones, "_", y, "_avg_MD")
    cols <- cols[cols %in% names(final_merged_averages)]

  if (length(cols) == 0) next
  #clone_names <- sub(paste0("^", "Case0062_aggr", "_"), "", cols)
  clone_names <- sub(paste0("^", args[5], "_"), "", cols)
  clone_names <- sub(paste0("_", y, "_avg_MD$"), "", clone_names)
  w <- wsub[match(clone_names, clones), proportion]
  w <- w / sum(w, na.rm = TRUE)   # normalize to sum 1
  print(w)
  #new_col <- paste0("Case0062_aggr", "_", y, "_weighted_avg_MD")
  new_col <- paste0(args[5], "_", y, "_weighted_avg_MD")
  final_merged_averages[, (new_col) := matrixStats::rowWeightedMeans(as.matrix(.SD), w = w, na.rm = TRUE), .SDcols = cols]
}

w_avg_colnames <- grep("weighted_avg_MD", colnames(final_merged_averages), value = T)
final_merged_w_averages <- final_merged_averages[, .SD, .SDcols = c("CLID", "NAME", w_avg_colnames)]
DT <- final_merged_w_averages
setDT(DT)

### calculate based on the arm levels #####
## split the NAME column into different columns ###
DT[,c("chromosome", "range", "gene") := tstrsplit(NAME, ":", fixed = TRUE, keep = 1:3)]
DT[,c("start", "end") := tstrsplit(range, "-", fixed = TRUE)]
DT$start <- as.integer(DT$start)
DT$end <- as.integer(DT$end)

### add centromere information to the DT  ####
DT <- cent[DT, on = "chromosome"]

# assign arm label ##3
DT[, arm := fcase(end < cent_start, "p", start > cent_end,  "q", default = "cen")]
print(table(DT$arm))


### calculate the median for arm level ####
##### calculate the arm level median ###
condition_cols <- grep("_avg_MD", names(DT), value = TRUE)
print(condition_cols)
DT_long <- melt(DT, 
                id.vars = c("chromosome", "arm"), 
                measure.vars = condition_cols,
                variable.name = "condition", 
                value.name = "log2_val")

#Create the chr_arm column and filter out 'cen'
DT_long[, chr_arm := paste0(chromosome,arm)]
#DT_long <- DT_long[arm != "cen"]

### calculate the median value ####
median_table <- DT_long[, .(median_log2 = mean(log2_val, na.rm = TRUE)), 
                        by = .(chr_arm, condition)]

#want the conditions back as columns (Wide format)
median_wide <- dcast(median_table, chr_arm ~ condition, value.var = "median_log2")

#median_wide <- median_wide %>% mutate(chr = gsub("p", "", gsub("q", "", chr_arm)))
#median_wide$chr <- as.numeric(median_wide$chr)
#setorder(median_wide, chr)

#### add a zero if the chromosome is not present ####
template <- CJ(chr = 1:23, arm = c("p", "q"))
template[, chr_arm := paste0(chr, arm)]
template <- template[,"chr_arm"]
final_dt <- merge(template, median_wide, by = "chr_arm", all.x = TRUE)
num_cols <- names(final_dt)[sapply(final_dt, is.numeric)]
for (j in num_cols) set(final_dt, which(is.na(final_dt[[j]])), j, 0)

final_dt <- final_dt %>% mutate(chr = gsub("p", "", gsub("q", "", chr_arm)))
final_dt$chr <- as.numeric(final_dt$chr)
setorder(final_dt, chr)

### save the final_dt by the sample name #####
fwrite(final_dt, out_file2, quote = F, row.names = F)
print(paste0("arm level microdisected region median file saved as ", out_file))
