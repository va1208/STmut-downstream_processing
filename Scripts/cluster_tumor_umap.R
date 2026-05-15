args <- commandArgs(trailingOnly = TRUE)
print(args)

### argument summary ###
##args1 - umap
##args2 - clustering information
##args 3 - annotation file
##args 4 - output file with prefix

## create a umap with clustering ####
suppressPackageStartupMessages(library(data.table))
suppressPackageStartupMessages(library(ggplot2))
suppressPackageStartupMessages(library(ggrepel))
suppressPackageStartupMessages(library(circlize))
suppressPackageStartupMessages(library(RColorBrewer))
suppressPackageStartupMessages(library(dplyr))
print("library imported")

### import the UMAP ###
umap <- fread(args[1])
colnames(umap) <- gsub("-", "_", colnames(umap))
#umap <- fread("~/NAS_mount/shainlab/Spatial_Transcriptomics/KA/visium_hd/KA03/01_spaceranger_out/KA03_multiBinsOut/outs/binned_outputs/square_016um/analysis/umap/gene_expression_2_components/projection.csv")
print(str(umap))

### clustering info ###
cluster <- fread(args[2])
#cluster <- fread("~/NAS_mount/shainlab/Spatial_Transcriptomics/KA/visium_hd/KA03/01_spaceranger_out/KA03_multiBinsOut/outs/binned_outputs/square_016um/analysis/clustering/gene_expression_graphclust/clusters.csv")
print(str(cluster))
## annotation file ###
annotate <- fread(args[3])
print(str(annotate))
annotate$cluster <- gsub(" ", "", gsub("cluster", "Cluster", annotate$cluster))
#annotate <- fread("~/NAS_mount/shainlab/Spatial_Transcriptomics/KA/visium_hd/KA03/02_STmut_analysis/Graph_based_annotate.csv")

## combine the annotation and clustering ####
umap[cluster, Cluster := i.Cluster, on = "Barcode"] ## left join the clusters information
umap$cluster <- paste0("Cluster ", umap$Cluster) ##remove the space and cluster###
umap$cluster <- gsub(" ", "", umap$cluster)
umap[annotate, annotate := i.annotate, on= "cluster"] ## left join the annotation (tumor/normal)
print(head(umap))

#### calculate the clusters median for annotation ###
centroids <- umap %>%
  group_by(Cluster) %>%
  summarise(UMAP_1 = median(UMAP_1),
            UMAP_2 = median(UMAP_2))

### give the colors ###
lab <- unique(umap$annotate)
lab <- sort(lab)
message(paste0("The length of annotation is ", length(lab)))
if(length(lab) > 2){
  tn_cols <- c("#C4A484", "grey75", "brown1")
} else {
   tn_cols <- c("grey75", "brown1")
}
names(tn_cols) <- lab

### plot the data ###
t_n_anno <- ggplot(data = umap, aes(x = UMAP_1, y = UMAP_2, color = annotate)) + 
                   geom_point(size = 0.5, alpha = 0.4) + 
                   scale_color_manual(values = tn_cols) + 
                   theme_void() + 
                   theme(legend.position = "none")
                  
png(paste0(args[4], "_tumor_anno.png"), w = 2000, h = 2000, units = "px", res = 300)
t_n_anno
dev.off()
print("saved the tumor annotation umap plot")
### get colors for the clustering #####
cl <- length(unique(umap$cluster))
cluster_colors <- colorRampPalette(brewer.pal(12, "Set3"))(cl)

cluster_anno <- ggplot(data = umap, aes(x = UMAP_1, y = UMAP_2, color = cluster)) +
                      geom_point(size = 0.1, alpha = 1) + 
                      scale_color_manual(values = cluster_colors) +
                      geom_text_repel(data = centroids, aes(label = Cluster), fontface = "bold", color = "gray0", size = 8, max.overlaps = Inf) +
                     theme_void() + theme(legend.position = "none")

png(paste0(args[4], "_cluster_anno.png"), w = 2000, h = 2000, units = "px", res = 300)
cluster_anno
dev.off()
print("saved the cluster annotation umap plot")
fwrite(umap, paste0(args[4], "_umapData_annotation.tsv"), row.names = F, quote = F)
print("Saved the plotted in the respective folder")
