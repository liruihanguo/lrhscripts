#PCA with LEA methods
#####################################################################################################
####################### Creation of the genotype file "genotypes.lfmm"###############################
#####################################################################################################
library(LEA)
library(data.table)
library(ggplot2)
#make inputfile by 
#vcftools --gzvcf INFiltered.vcf.gz --012 --max-missing 1 --out OUT.table.lfmm
workdir="/data/nfs/lrh/treeforg/PCA"
setwd(workdir)
pcdata=fread('pca.lfmm.012')
pcdata[,1]<-NULL
#coluniq=apply(pcdata,2,function(x)length(unique(x)))
#constant=which(coluniq==1)
pcdvar<-as.data.frame(pcdata)
#pcdvar<-pcdvar[,-constant]
#if (length(constant) == 0) {
#  warning("没有找到只有唯一值的列，数据未被修改。")
#} else {
#  pcdvar <- pcdvar[, -constant]
#}
vars <- apply(pcdvar, 2, var, na.rm = TRUE)
pcdvar <- pcdvar[, vars > 0]
fwrite(pcdvar,file='pca_sel_reform.lfmm',quote=FALSE,sep=' ',row.names=FALSE,col.names=FALSE)
#################
# Perform a PCA #
#################

# run of PCA
# Available     options, K (the number of PCs calculated), 
#               center and scale. 
# Creation of   genotypes.pcaProject - the pcaProject object.
#               a directory genotypes.pca containing:
# Create files: genotypes.eigenvalues - eigenvalues,    
#               genotypes.eigenvectors - eigenvectors,
#               genotypes.sdev - standard deviations,
#               genotypes.projections - projections,
# Create a pcaProject object: pc.
pc = pca("pca_sel_reform.lfmm", scale = TRUE)

#############################
# Perform Tracy-Widom tests #
#############################

# Perfom Tracy-Widom tests on all eigenvalues.
# Create file:  genotypes.tracyWidom - tracy-widom test information, 
#               in the directory genotypes.pca/.

tw = tracy.widom(pc)

par(mar=c(4,4,3,2))
# Plot the percentage of variance explained by each component.

pdf("PC_eigenvalues.pdf")  
plot(tw$percentage,type='b',col='red',main='PC eigenvalues',xlab='PC',ylab='percentage')
dev.off()  
# Display the p-values for the Tracy-Widom tests. 
tw$pvalues

write.table(tw,'Tracy-Widom_tests_results.xls',quote=FALSE,sep='\t',row.names=FALSE)
# remove pca Project
#remove.pcaProject("pca_sel_reform.pcaProject")


###plot PCA############################################################################################
#######################################################################################################

pca<-read.table('pca_sel_reform.pca/pca_sel_reform.eigenvectors')
names(pca)<-paste('PC',1:ncol(pca),sep='')

eigenval <- scan("pca_sel_reform.pca/pca_sel_reform.eigenvalues")


# sort out the individual species and pops
traitdata<-read.table('list_ori_new.groupin',sep="\t",stringsAsFactors = F)
#loc <- gsub("_[0-9]+$","",traitdata$V2)
loc<-traitdata$V2
sid <- traitdata$V1
# remake data.frame
pca <- data.frame(pca,loc)

pve = eigenval/sum(eigenval)*100
pve <- data.frame(PC = 1:length(pve), pve)
# make plot

pdf("Percentage_variance_explained.pdf")
a <- ggplot(pve, aes(PC, pve)) + geom_bar(stat = "identity")
a + ylab("Percentage variance explained") + theme_light()
dev.off()  

# calculate the cumulative sum of the percentage variance explained
cumsum(pve$pve)
library(ggrepel)


pcolor=c("orange","lightblue")
pcolor=rainbow(20)

#pca_new <- pca[pca$loc != 'outgroup', ]
# plot pca
pdf("LD0.5pca.pdf")
b <- ggplot(pca, aes(PC1, PC2,col=as.factor(loc))) + geom_point(size=4)
#b<-b+geom_text_repel(aes(label=sid))
#b <- b + scale_colour_manual(values = c("red", "blue"))
b <- b + coord_equal() + theme_light()+
    guides(col=guide_legend(title='sample sites'))+
    scale_color_manual(labels=levels(factor(pca$loc)),values=c("#e4afa4","#89bfed","#ffe196","#5e4fa2","#ADD8E6","#90EE90","#fdae61"))+
    theme_bw()+
  stat_ellipse(level = 0.95)
b + xlab(paste0("PC1 (", signif(pve$pve[1], 3), "%)")) + ylab(paste0("PC2 (", signif(pve$pve[2], 3), "%)"))+
    theme(axis.text=element_text(size=15))+
    theme(axis.title=element_text(size=15))
dev.off()  

