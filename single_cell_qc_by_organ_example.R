#Single Cell Quality Control Processing 
#Author: Emily Paterson-Rees
#Date Modified: 12-10-2025

#Load Necessary Packages
library(dplyr)
library(Seurat)
library(intrinsicDimension)
library(ggplot2)
library(harmony)
library(future)
library(future.apply)
library(clustree)

# Future initialization
future_plan <- "multisession" # Can use multicore if not on Rstudio or Windows
n_workers <- 4
plan(future_plan, workers=n_workers)  
options(future.globals.maxSize = 8000 * 1024^2)
set.seed(42)

# Create output dir
outdir <- "/data_modified/lineage_filtering/"
dir.create(outdir, showWarnings = FALSE)

# Create pre-processing function - default.res can be altered to desired settings
preprocess <- function(x, 
                       cluster.res = seq(0.1,1.5,0.1), 
                       default.res = "RNA_snn_res.0.5", 
                       batch.var = "Sample"){
  x <- x %>%
    NormalizeData() %>%
    FindVariableFeatures() %>%
    ScaleData() %>%
    RunPCA() %>%
    RunHarmony(group.by.vars = batch.var)
  
  numPCs <- maxLikGlobalDimEst(x@reductions$harmony@cell.embeddings, 
                               k = 10)$dim.est %>%
    round()
  x <- x %>%
    RunUMAP(dims = 1:numPCs,
            reduction = "harmony",
            metric = "euclidean",
            min.dist = 0.1) %>%
    FindNeighbors(reduction = "harmony",
                  dims = 1:numPCs) %>%
    FindClusters(resolution = cluster.res) %>%
    SetIdent(value = default.res)
  return(x)
}

# Load data 

#Processing of each tissue individually
#create new out directory for each tissue and lineage
outdir <- "/data_modified/lineage_filtering/bladder/"
dir.create(outdir, showWarnings = FALSE)


#Normalize all bladder data (object is bld)
plan(sequential) #using multisession will fail due to the size of the object
bld<-readRDS("/data_modified/preprocess/objects/Bladder.rds")
bld<-preprocess(bld)


plan(multisession, workers=nworkers)
#elbow and dim
p.list <- list()
p.list$elbow <- ElbowPlot(bld, ndims=50, reduction='harmony') + 
  geom_vline(xintercept=numPCs)
#PCA and harmony
p.list$pca <- DimPlot(bld, reduction="pca", group.by="Sample")
p.list$harmony <- DimPlot(bld, reduction="harmony", group.by="Sample")

#make idents in order
for (i in res) {
  id <- paste0("RNA_snn_res.", i)
  top.level <- length(levels(bld@meta.data[[id]])) - 1
  bld@meta.data[[id]] <- factor(bld@meta.data[[id]], levels = seq(0, top.level, 1))
}
#create and save UMAP
groups <- c(paste0("RNA_snn_res.", res), "Sample", "Donor", "Tissue", "Sex", "Chemistry", "Cellranger_version")
umap_dir <- paste0(outdir, "/umaps/")
dir.create(umap_dir, recursive=TRUE)
for (grp in groups) {
  p <- DimPlot(bld, group.by=grp)
  ggsave(paste0(umap_dir, grp, ".png"), plot = p)
}

#clustree plot
p <- clustree(bld, prefix = "RNA_snn_res.")
ggsave(paste0(outdir, "clustree.png"),
       height=12,
       width=12*0.618,
       plot = p)
#stress and doublet score plots
p.list$doublet_score <- FeaturePlot(bld, "scDblFinder.score")
p.list$stress_score <- FeaturePlot(bld, "Stress.score")
#save files
for (p in names(p.list)) {
  ggsave(paste0(outdir, p, ".png"),
         plot = p.list[[p]])
}

#save data
datadir <- paste0(outdir, "/data/")
dir.create(datadir, recursive = TRUE)
saveRDS(bld,paste0(datadir, "bld.rds"))

#Now we can split and clean up the data by lineage 
#Epithelia genes: EPCAM KRT5 KRT14 MSMB SEMG1
#Endothelia genes: SELE PECAM1
#Leukocyte genes: PTPRC SRGN C1QA
#Stroma genes: DCN LUM DES ACTA2 ACTA2 CRYAB CDH19 


#The list above was sufficient for original QC analysis on single cell analysis; however, we have updated our marker lists for other datasets. 

# Schwann: "CDH19"
# Endothelia: "CCL2", "PROX1", "ACKR1", "SELP", "PECAM1", "CDH5", "GJA5", "HEY1", "ANGPT2"
# Epithelia: "EPCAM", "KRT5", "KRT19", "UPK1A", "KRT13", "KLK3", "GABRP", "CP", "LY6D", "LYPD3", "DUOXA2", "NKX3-1", 
## "TPH1", "TPH2" "SCG2", "FOXI1", "KRT6A", "CRNN", "KRT14", "S100A2"
# Muscle: "ACTA2", "BCAM", "MCAM", "CD36", "RGS5", "SMTN", "TNNI1", "TNNI2", "MYF5", "MYLK", "STEAP4"
# Fibroblasts: "PDGFRA", "NGFR", "MYOC", "PCOLCE2", "DPT", "FBLN2", "PI16", "SFRP4", "CXCL14", "HHIP", "SLPI"
## "PRLR", "FAP", "HAS1", "HAS2", "GAS1"
# Leukocytes: "PTPRC", "CD3E", "CD4", "CD8A", "MS4A1", "MS4A2", "MZB1", "C1QB", "SIGLEC1", "GZMK", "CD163", "CLEC9A", "CLEC10A", "FCGR3B"
# Proliferating: "MKi67", "TOP2A", "PCNA"


# Updated marker list
marker_list <- c("CDH19", "CCL2", "PROX1", "ACKR1", "SELP", "PECAM1", "CDH5", "GJA5", "HEY1", "ANGPT2", "EPCAM", "KRT5", "KRT19", "UPK1A", "KRT13", "KLK3", "GABRP", "CP", "LY6D", "LYPD3", "DUOXA2", 
                 "NKX3-1", "TPH1", "TPH2", "SCG2", "FOXI1", "KRT6A", "CRNN", "KRT14", "S100A2", "ACTA2", "BCAM", "MCAM", "CD36", "RGS5", "SMTN", "TNNI1", "TNNI2", "MYF5", "MYLK", "STEAP4", "PDGFRA", "NGFR", "MYOC", 
                 "PCOLCE2", "DPT", "FBLN2", "PI16", "SFRP4", "CXCL14", "HHIP", "SLPI", "PRLR", "FAP", "HAS1", "HAS2", "GAS1", "PTPRC", "CD3E", "CD4", "CD8A", "MS4A1", "MS4A2", "MZB1", "C1QB", "SIGLEC1", "GZMK", 
                 "CD163", "CLEC9A", "CLEC10A", "FCGR3B", "MKi67", "TOP2A", "PCNA")

genes <- strsplit("EPCAM KRT5 KRT14 MSMB SEMG1 SELE PECAM1 PTPRC SRGN C1QA DCN LUM DES ACTA2 ACTG2 CRYAB CDH19",                  split = " ")[[1]]
DotPlot(bld, features = genes) +   theme(axis.text.x = element_text(angle = 45, hjust = 1))

#assign clusters to lineage EXAMPLE
Idents(bld)<-"RNA_snn_res.0.1"
new.cluster.ids<-c("0" = "Stroma", "1" = "Endothelia", "2" = "Stroma","3" = "Stroma", "4" = "Epithelia","5"= "Stroma","6"="Leukocyte","7"="Leukocyte","8"="Stroma","9"="Leukocyte", "10" = "Endothelia")
names(new.cluster.ids)<-levels(bld)
bld<-RenameIdents(bld, new.cluster.ids)
bld<-StashIdent(bld,"Lineage")
Idents(bld)<-"Lineage"
DimPlot(bld, reduction = "umap", label = T, pt.size = 0.5, raster = F)

#Divide into lineages and normalize them with the preprocess function
bld_lineage<-SplitObject(bld,"Lineage")
bld_lineage <- lapply(bld_lineage, preprocess)

#Cleaning up doublets, low nCount, and high stress scores. 
## Identify and remove clusters enriched for likely doublets
dbltdir <- paste0(outdir, "/doublets/")
dir.create(dbltdir, showWarnings=FALSE)

default.res <- "RNA_snn_res.0.8"
#### Save doublet plots of each lineage #clarify with john this is formatted correctly
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- bld_lineage@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltsdir, "dblts_fraction-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(bld_lineage, "scDblFinder.score")
  ggsave(
    paste0(dbltsdir, "dblts_feature-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot DimPlot
  p <- DimPlot(bld_lineage)
  ggsave(
    paste0(dbltsdir, "umap-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Plot nCount
  p <- VlnPlot(
    bld_lineage, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltsdir, "nCount_log-",i,".png"),
    p,
    width=plot.w,
    height=plot.h
  )
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- bld_lineage@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count),
           rm = ifelse(scDblFinder.class == "doublet" & fraction > 0.5, TRUE, FALSE)) %>% 
    filter(rm==TRUE) %>% 
    pull(RNA_snn_res.0.8) %>% 
    as.character()
  
  # Break loop if no doublet clusters detected
  if (length(cl.rm) == 0) {
    break
  }
  
  # Remove doublet clusters
  bld_lineage_filt <- subset(bld_lineage, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  bld_lineage_filt <- preprocess(bld_lineage_filt)
  
}




#nCount 
ncountdir <- paste0(outdir, "/ncount/")
dir.create(ncountdir, showWarnings=FALSE)
# Calculate thresholds

mads_mult <- 3 # Number of MADs away from median to filter
dt <- data.frame(lineage = character(),
                 nCount_RNA = numeric())
for (i in names(bld_lineage_filt)) {
  dt <- add_row(dt, lineage = i, nCount_RNA = bld_lineage_filt[[i]]$nCount_RNA)
}
mt.dt <- dt %>%
  group_by(lineage) %>%
  mutate(log.nCount_RNA = log(nCount_RNA)) %>% 
  summarize(median = median(nCount_RNA), 
            log.median = median(log.nCount_RNA),
            log.mad = mad(log.nCount_RNA)) %>%
  mutate(cutoff = exp(log.median - mads_mult * log.mad)) %>%
  as.data.frame()

rownames(mt.dt) <- mt.dt$lineage
mt.dt$lineage <- NULL

### Save thresholds
write.csv(mt.dt, paste0(ncountdir, "nCount_cutoffs.csv"))

### Save violin plots with cutoffs
for (g in names(bld_lineage_filt)) {
  VlnPlot(bld_lineage_filt[[g]], "nCount_RNA", pt.size = 0) + 
    geom_hline(yintercept = mt.dt[g, "cutoff"], linetype="dashed") +
    scale_y_log10() +
    NoLegend()
  ggsave(paste0(ncountdir, g, "_nCount.png"))
}

# Apply library size filter
for (i in names(bld_lineage_filt) ) {
  bld_lineage_filt[[i]] <- subset(bld_lineage_filt[[i]], subset = nCount_RNA > mt.dt[i, "cutoff"])
}

### Record how many cells were removed
cells.old <- lapply(bld_lineage,
                    ncol)
cells.new <- lapply(bld_lineage_filt, 
                    ncol)
tibble("Lineage" = names(cells.old),
       "Original" = unlist(cells.old),
       "Filtered" = unlist(cells.new)) %>%
  mutate("Difference" = Original - Filtered,
         "Fraction_removed" = Difference / Original) %>%
  write.csv(paste0(ncountdir, "fraction_removed_nCount.csv"))

#Normalize again
bld_lineage_filt <- future_lapply(bld_lineage_filt, preprocess, future.seed=TRUE)

#Visualize final Product
umapdir <- paste0(outdir, "/umaps/")
## Save UMAPs and objects
objdir <- paste0(outdir, "/objects/")
dir.create(objdir, showWarnings = FALSE)
for (lin in names(bld_lineage_filt)) {
  DimPlot(bld_lineage_filt[[lin]])
  ggsave(paste0(umapdir, lin, "_postfilter.png"))
  saveRDS(bld_lineage_filt[[lin]], paste0(objdir, lin, ".rds"))
}

## Save session info
capture.output(sessionInfo(), file = paste0(outdir, "session_info.txt"))



#Lineage Specific Processing. The following is shown using bladder as an example, but the code can be applied to any tissue specific lineage object. 
#Read in specific lineage object
umapdir <- paste0(outdir, "/umaps/")
## Save UMAPs and objects
objdir <- paste0(outdir, "/objects/")
dir.create(objdir, showWarnings = FALSE)
for (lin in names(bld_lineage_filt)) {
  DimPlot(bld_lineage_filt[[lin]])
  ggsave(paste0(umapdir, lin, "_postfilter.png"))
  saveRDS(bld_lineage_filt[[lin]], paste0(objdir, lin, ".rds"))
}

## Save session info
capture.output(sessionInfo(), file = paste0(outdir, "session_info.txt"))


#Lineage specific processing 
#read in object
epi<-readRDS("/objects/Epithelia.rds")
#new output directory
outdir <- "/Epithelia/"
dir.create(outdir,recursive = T)
#Set parameters again if on a new session
nworkers<-4
plan(multisession, workers=nworkers)
options(future.globals.maxSize=10000*1024^2)
set.seed(42)
#set preprocess function if new session

#remove doublets if needed
epi<-preprocess(epi)
default.res<- "RNA_snn_res.0.9"
epidblts<-epi@meta.data %>%
  group_by(.data[[default.res]], scDblFinder.class) %>%
  summarize(count = n()) %>%
  group_by(.data[[default.res]]) %>%
  mutate(fraction = count/sum(count))
ggplot(epidblts,aes(.data[[default.res]], fraction, fill = scDblFinder.class)) +
  geom_col() + 
  geom_hline(yintercept = 0.5, linetype = "dashed")
ggsave(paste0(outdir, "bldepidblt.png"))

## Remove doublets
keep <- epidblts%>%
  filter(scDblFinder.class == "singlet" & fraction > 0.5) %>%
  pull(.data[[default.res]])
epi <- subset(epi, idents=keep)

#make sure to re-normalize with preprocess function after removing any clusters 
epi<-preprocess(epi)
epidblts<-epi@meta.data %>%
  group_by(.data[[default.res]], scDblFinder.class) %>%
  summarize(count = n()) %>%
  group_by(.data[[default.res]]) %>%
  mutate(fraction = count/sum(count))
ggplot(epidblts,aes(.data[[default.res]], fraction, fill = scDblFinder.class)) +
  geom_col() + 
  geom_hline(yintercept = 0.5, linetype = "dashed")
ggsave(paste0(outdir, "bldepidblt2.png"))
DimPlot(epi, raster = F, label = T)

#elbow, dim, pca plot
#elbow and dim
p.list <- list()
p.list$elbow <- ElbowPlot(epi, ndims=50, reduction='harmony') + 
  geom_vline(xintercept=numPCs)
#PCA and harmony
p.list$pca <- DimPlot(epi, reduction="pca", group.by="Sample")
p.list$harmony <- DimPlot(epi, reduction="harmony", group.by="Sample")

#Clustering
#make idents in order
for (i in res) {
  id <- paste0("RNA_snn_res.", i)
  top.level <- length(levels(epi@meta.data[[id]])) - 1
  epi@meta.data[[id]] <- factor(epi@meta.data[[id]], levels = seq(0, top.level, 1))
}
#removal of clusters based on analysis of low library size, stress score, doublets
#Cluster 10 - low library size, 9 is stressed cells 
Idents(epi)<-"RNA_snn_res.1"
epi<-subset(epi, idents = c("9","10"), invert=T)
DimPlot(epi,raster = F, label = T) + NoLegend()
epi<-preprocess(epi)
#create and save UMAP
groups <- c(paste0("RNA_snn_res.", res), "Sample", "Donor", "Tissue", "Sex", "Chemistry", "Cellranger_version")
umap_dir <- paste0(outdir, "/umaps/")
dir.create(umap_dir, recursive=TRUE)
for (grp in groups) {
  p <- DimPlot(epi, group.by=grp)
  ggsave(paste0(umap_dir, grp, ".png"), plot = p)
}

#clustree, stress, doublet plots
#clustree plot
p <- clustree(epi, prefix = "RNA_snn_res.")
ggsave(paste0(outdir, "clustree.png"),
       height=12,
       width=12*0.618,
       plot = p)
#stress and doublet score plots
p.list$doublet_score <- FeaturePlot(epi, "scDblFinder.score")
p.list$stress_score <- FeaturePlot(epi, "Stress.score")
#save files
for (p in names(p.list)) {
  ggsave(paste0(outdir, p, ".png"),
         plot = p.list[[p]])
}
datadir <- paste0(outdir, "/data/")
dir.create(datadir, recursive = TRUE)
saveRDS(epi,paste0(datadir, "bldepi.rds"))

#Run Differential Expression Analysis and save information
markerdir <- paste0(outdir, "/epimarkers/")
dir.create(markerdir, recursive=TRUE)

grps <- paste0("RNA_snn_res.", res)
for (g in grps) {
  Idents(epi) <- g
  epi %>%
    FindAllMarkers(only.pos=TRUE, min.pct=0.1) %>%
    write.csv(paste0(markerdir, g, ".csv"))
}

# Save data
saveRDS(epi, paste0(datadir, "bldepi.rds"))

# Save session info
capture.output(sessionInfo(), file = paste0(outdir, "sessionInfo.txt"))

#Leukocyte
leu<-readRDS("/lineage/Leukocyte.rds")


outdir <- "/Bladder/leukocyte/"
dir.create(outdir, showWarnings = FALSE)


numPCs<-maxLikGlobalDimEst(data = Embeddings (leu, reduction='harmony'), k=10)$dim.est%>%
  round()
plan(sequential)
leu<-preprocess(leu)
plan(multisession, workers=nworkers)


dbltdir <- paste0(outdir, "/doublets/")
dir.create(dbltdir, showWarnings=FALSE)

## no clusters with >50% doublets remain, or 5 passes
Idents(leu)<-"RNA_snn_res.0.8"
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- leu@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltdir, "dblts_fraction-",i,".png"))
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(leu, "scDblFinder.score")
  ggsave(
    paste0(dbltdir, "dblts_feature-",i,".png"))
  
  # Plot DimPlot
  p <- DimPlot(leu)
  ggsave(
    paste0(dbltdir, "umap-",i,".png"))
  
  # Plot nCount
  p <- VlnPlot(
    leu, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltdir, "nCount_log-",i,".png"))
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- leu@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count),
           rm = ifelse(scDblFinder.class == "doublet" & fraction > 0.5, TRUE, FALSE)) %>% 
    filter(rm==TRUE) %>% 
    pull(RNA_snn_res.0.8) %>% 
    as.character()
  
  # Break loop if no doublet clusters detected
  if (length(cl.rm) == 0) {
    break
  }
  
  # Remove doublet clusters
  leu <- subset(leu, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  leu <- preprocess(leu)
  
}


datadir <- paste0(outdir, "/data/")
dir.create(datadir, recursive = TRUE)
saveRDS(leu,paste0(datadir, "bldleu.rds"))

Idents(leu)<-"RNA_snn_res.1.5"
p<-VlnPlot(leu,features = "Stress.score")
ggsave(paste0(outdir, "stress_score_vlnplot.png"),
       height=12,
       width=12*0.618,
       plot = p)

stress.genes <- c("JUN", "FOS", "EGR1",
                  "ATF3", "JUNB", "GADD45B",
                  "IER2", "ZFP36", "DNAJB1",
                  "RHOB", "NR4A1", "UBC", "HES1")
p<-DotPlot(leu,features=stress.genes)
ggsave(paste0(outdir, "stress_score_dotplot.png"),
       height=12,
       width=12*0.618,
       plot = p)
leu<-subset(leu, idents = "14",invert=TRUE)#stressed
leu<-preprocess(leu)

saveRDS(leu,paste0(datadir, "bldleu.rds"))


#stroma

str<-readRDS("/lineage/Stroma.rds")


outdir <- "/Bladder/stroma/"
dir.create(outdir, showWarnings = FALSE)


numPCs<-maxLikGlobalDimEst(data = Embeddings (str, reduction='harmony'), k=10)$dim.est%>%
  round()
plan(sequential)
str<-preprocess(str)
plan(multisession, workers=nworkers)


dbltdir <- paste0(outdir, "/doublets/")
dir.create(dbltdir, showWarnings=FALSE)

## no clusters with >50% doublets remain, or 5 passes
Idents(str)<-"RNA_snn_res.0.8"
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- str@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltdir, "dblts_fraction-",i,".png"))
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(str, "scDblFinder.score")
  ggsave(
    paste0(dbltdir, "dblts_feature-",i,".png"))
  
  # Plot DimPlot
  p <- DimPlot(str)
  ggsave(
    paste0(dbltdir, "umap-",i,".png"))
  
  # Plot nCount
  p <- VlnPlot(
    str, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltdir, "nCount_log-",i,".png"))
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- str@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count),
           rm = ifelse(scDblFinder.class == "doublet" & fraction > 0.5, TRUE, FALSE)) %>% 
    filter(rm==TRUE) %>% 
    pull(RNA_snn_res.0.8) %>% 
    as.character()
  
  # Break loop if no doublet clusters detected
  if (length(cl.rm) == 0) {
    break
  }
  
  # Remove doublet clusters
  str <- subset(str, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  str <- preprocess(str)
  
}


datadir <- paste0(outdir, "/data/")
dir.create(datadir, recursive = TRUE)
saveRDS(str,paste0(datadir, "bldstr.rds"))

Idents(str)<-"RNA_snn_res.1.5"
p<-VlnPlot(str,features = "Stress.score")
ggsave(paste0(outdir, "stress_score_vlnplot.png"),
       height=12,
       width=12*0.618,
       plot = p)

stress.genes <- c("JUN", "FOS", "EGR1",
                  "ATF3", "JUNB", "GADD45B",
                  "IER2", "ZFP36", "DNAJB1",
                  "RHOB", "NR4A1", "UBC", "HES1")
p<-DotPlot(str,features=stress.genes)
ggsave(paste0(outdir, "stress_score_dotplot.png"),
       height=12,
       width=12*0.618,
       plot = p)
str<-subset(str, idents = "10",invert=TRUE) #stressed
str<-preprocess(str)

saveRDS(str,paste0(datadir, "bldstr.rds"))


#endothelia


endo<-readRDS("/lineage/Endothelia.rds")


outdir <- "/Bladder/endothelia/"
dir.create(outdir, showWarnings = FALSE)


numPCs<-maxLikGlobalDimEst(data = Embeddings (endo, reduction='harmony'), k=10)$dim.est%>%
  round()
plan(sequential)
endo<-preprocess(endo)
plan(multisession, workers=nworkers)


dbltdir <- paste0(outdir, "/doublets/")
dir.create(dbltdir, showWarnings=FALSE)

## no clusters with >50% doublets remain, or 5 passes
Idents(endo)<-"RNA_snn_res.0.8"
for (i in seq(1,5)) {
  
  # Plot doublet fraction per cluster
  p <- endo@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count)) %>% 
    ggplot(aes(RNA_snn_res.0.8, fraction, fill=scDblFinder.class)) +
    geom_col() + 
    geom_hline(yintercept=0.5, linetype="dashed")
  ggsave(
    paste0(dbltdir, "dblts_fraction-",i,".png"))
  
  # Plot feature plot of doublet scores
  p <- FeaturePlot(endo, "scDblFinder.score")
  ggsave(
    paste0(dbltdir, "dblts_feature-",i,".png"))
  
  # Plot DimPlot
  p <- DimPlot(endo)
  ggsave(
    paste0(dbltdir, "umap-",i,".png"))
  
  # Plot nCount
  p <- VlnPlot(
    endo, 
    "nCount_RNA", 
    log=TRUE, 
    group.by="RNA_snn_res.0.8", 
    pt.size=0
  ) + 
    NoLegend()
  ggsave(
    paste0(dbltdir, "nCount_log-",i,".png"))
  
  # Identify clusters with >50% cells called doublets
  cl.rm <- endo@meta.data %>% 
    group_by(RNA_snn_res.0.8, scDblFinder.class) %>% 
    summarize(count=n()) %>% 
    group_by(RNA_snn_res.0.8) %>% 
    mutate(fraction=count/sum(count),
           rm = ifelse(scDblFinder.class == "doublet" & fraction > 0.5, TRUE, FALSE)) %>% 
    filter(rm==TRUE) %>% 
    pull(RNA_snn_res.0.8) %>% 
    as.character()
  
  # Break loop if no doublet clusters detected
  if (length(cl.rm) == 0) {
    break
  }
  
  # Remove doublet clusters
  endo <- subset(endo, idents=cl.rm, invert=TRUE)
  
  # Preprocess data
  endo <- preprocess(endo)
  
}


datadir <- paste0(outdir, "/data/")
dir.create(datadir, recursive = TRUE)
saveRDS(endo,paste0(datadir, "bldendo.rds"))

Idents(endo)<-"RNA_snn_res.1.5"
p<-VlnPlot(endo,features = "Stress.score")
ggsave(paste0(outdir, "stress_score_vlnplot.png"),
       height=12,
       width=12*0.618,
       plot = p)

stress.genes <- c("JUN", "FOS", "EGR1",
                  "ATF3", "JUNB", "GADD45B",
                  "IER2", "ZFP36", "DNAJB1",
                  "RHOB", "NR4A1", "UBC", "HES1")
DotPlot(endo,features=stress.genes)
ggsave(paste0(outdir, "stress_score_dotplot.png"),
       height=12,
       width=12*0.618,
       plot = p)
endo<-subset(endo, idents = c("16","17","18"),invert=TRUE)#stressed
endo<-preprocess(endo)

saveRDS(endo,paste0(datadir, "bldendo.rds"))


#Merge
bladder_final<-merge(epi,c(endo, str, leu))
bladder_final<-preprocess(bladder_final)

outdir <-"/Bladder/"
dir.create(outdir, showWarnings = FALSE)
datadir <- paste0(outdir, "/data/")
dir.create(datadir, recursive = TRUE)
saveRDS(bladder_final,paste0(datadir, "bladder_final.rds"))

