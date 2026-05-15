args <- commandArgs(trailingOnly = TRUE)
## args 1 - DNA cnr or DNA cdt
## args 2- RNA cdt
## args 3 - outfile with prefix ###
library(optparse)

option_list <- list(make_option(c("-d", "--dna_cdt"), type = "character", help = "dna cdt file created using the Rscript", metavar = "FILE"),
                    make_option(c("-r", "--rna_cdt"), type = "character", help = "rna cdt file from STmut output", metavar = "FILE"),
                    make_option(c("-o", "--output"), type = "character", help = "output file prefix", metavar = "DIR"))

## parse the arguments
opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

## mandatory arguments
if (is.null(opt$dna_cdt) | is.null(opt$rna_cdt)) {
  print_help(opt_parser)
  stop("All inputs must be supplied", call. = FALSE)
}
## assgin the arguments ##
args <- c(opt$dna_cdt, opt$rna_cdt, opt$output)

### load the packages ###
library(ggplot2)
library(data.table)
library(dplyr)
library(tools)
library(arrow)

#####
exten <- file_ext(args[1])
out_cdt <- paste0(dirname(args[1]), "/", gsub("cnr", "cdt", basename(args[1])))
print(out_cdt)
if(exten == "cnr") {
  # cnv cnr file is required
  cnr <- read.csv(args[1], sep  = '\t', header = T) #read the cnr file and convert into cdt ###
  cnr$CLID <- paste0("IMAGE:", 1:nrow(cnr))
  cnr$NAME <- paste0(cnr$chromosome,":",cnr$start,"-",cnr$end, ":",cnr$gene)
  
  ### get only the required columes ###
  cnr <- cnr[,c("CLID", "NAME", "log2")]
  print(str(cnr))
  fwrite(cnr, out_cdt, row.names = F, quote = F, sep = "\t")
} else if(exten == "cdt") {
  print("continue with the analysis")
} else {
  invisible(NULL)
}
print("converted DNA cnr file to cdt file")
## import both cdt files ###
#dna <- fread("../../DNA/KA03/KA03_DNA_CNV_tumor.cdt")
dna <- fread(out_cdt)
dna <- as.data.frame(dna)
print("imported DNA CNV file")
#rna <- fread("~/NAS_mount/shainlab/Spatial_Transcriptomics/KA/visium_hd/KA03/02_STmut_analysis/prefiltered_16bins_1Per_3000Genes_100p/analysis/grouped_spots/cdt/CNVs_RankedBySimilarityToDNA.cdt")
#rna <- fread(args[2])
rna <- read_parquet(args[2])
rna <- as.data.frame(rna)
out_rna <- sub("\\.parquet$", "", args[2])
print(out_rna)
fwrite(rna, out_rna, row.names = F, quote = F, sep = "\t")
print("imported RNA CNV cdt file")
#print(rna[1:5,1:5])

#removing any chromosome other than 1:22 and X
l_chrX_index <- dplyr::last(grep('chrX', dna$NAME)) #finding the index of last chrX in cnv data
print(l_chrX_index)
dna <- dna[1:l_chrX_index,]

#removing annotation other than chromosome number in cnv data
dna$NAME <- unlist(lapply(1:nrow(dna), function(x) strsplit(dna[x,"NAME"], split = ':', fixed = T)[[1]][1]))
#dna$NAME <- gsub('chr', '', dna$NAME)

### repeat the samething for RNA cdt also ##
l_chrX_index_rna <- dplyr::last(grep('23:', rna[,"NAME"]))
print(l_chrX_index_rna)
rna <- rna[1:l_chrX_index_rna,]
rna <- rna[,c(1:3)] ### reduce the data to make it more reliable ###
rna[,"NAME"] <- unlist(lapply(1:nrow(rna), function(x) strsplit(rna[x,"NAME"], split = ':', fixed = T)[[1]][1])) ## remove the annotation other than chromosome number ##
rna[,"NAME"] <- paste0("chr", rna[,"NAME"]) ### add chr before it, so make sure it same

# counting number of data points for each chromosome
cnv <- dplyr::count(dna, NAME)
cnv <- na.omit(cnv)
rna <- dplyr::count(rna, NAME)
colnames(cnv) <- colnames(rna) <- c('group', 'value')
print(cnv)
print(rna)
rna$group <- gsub("chr23", "chrX", rna$group)
#cnv$group <- gsub("chr23", "chrX", cnv$group)
# compiling data for the plot
data <- cbind(c(rep(1, 23), rep(2, 23)), rbind(rna, cnv))
colnames(data)[1] <- 'xaxis'
print(dim(data))
# converting values to percentages
value_to_percentage <- function(vec){ 
  as.numeric(vec[3]) / sum(data$value[data$xaxis==vec[1]]) *100 
}
data$percentage <- apply(data , 1 , value_to_percentage)

# reordering from lexicographic order to chromosomal order
row_order <- c(seq(from =1, to=22, by =1), 'X')
data$group <- gsub("chr", "", data$group)
data$group <- factor(data$group , levels=row_order)

print("data modification completed - generating template for panel C")

pdf(paste0(args[3], "_panelC_rna_dna_combined_template.pdf"), onefile=F, width = 2, height = 10)
ggplot(data, aes(x=xaxis, y=percentage, fill=group)) + 
  theme_bw()+
  geom_area(alpha=1, linewidth=0, colour=NA)+
  scale_fill_manual(values=c("#000000",rep(c("#CBCBCB", "#000000"), 11)))+
  theme(
    legend.position = "none",
    panel.border = element_blank(),
    panel.grid.major = element_blank(),
    panel.grid.minor = element_blank(),
    axis.line = element_blank(),
    plot.title = element_blank(),
    axis.title.x = element_blank(),    
    axis.title.y = element_blank(),    
    axis.text.x = element_blank(), 
    axis.text.y = element_blank(),
    strip.text.x = element_blank(),
    strip.text.y = element_blank(),
    axis.line.x = element_blank(),
    axis.line.y = element_blank(),
    axis.ticks.y=element_blank(),
    axis.ticks.x=element_blank(),
    plot.margin = margin(-1.3, -1, -1.4, -1, "cm")
    #plot.margin = unit(c(-1.75, -1, -1.75, -0.5), "lines")
  )
dev.off()
print("template saved in the respective folder with the output prefix")
