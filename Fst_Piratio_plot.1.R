#!Fst cross piratio plot
library(magrittr)
library(readr)
library(tidyr)
library(dplyr)
library(ggplot2)
library(aplot)
setwd("/data/backup/lrh/02.webbed_foot/05.positive_select/pixy_new/qsub.sh.14180.qsub")
pidf<-read.delim('pixy_pi.reshape.xls',header=TRUE,stringsAsFactors = FALSE)
fstdf<-read.delim('pixy_fst2.reshape.xls',header=TRUE,stringsAsFactors = FALSE)

Zdata<-pidf %>% mutate(piratio=avg_pi_P1/avg_pi_P3) %>% select(1,2,3,"piratio") %>%
    left_join(fstdf %>% select(1,2,3,"avg_wc_fst_P1_P3"),
              by=c("chromosome"="chromosome","start"='start','end'='end'))

Zdata %<>%drop_na() %>%
    filter(!(piratio < 0 | avg_wc_fst_P1_P3 <0 | is.infinite(piratio) | is.infinite(avg_wc_fst_P1_P3)))

#Zdata <- read.table("pixy_FST_PI.txt",sep = "\t",header = TRUE)

pi_boundry=quantile(Zdata$piratio,c(0.05,0.95))
fst_boundry=quantile(Zdata$avg_wc_fst_P1_P3,0.95)
Zdata$color<-ifelse(Zdata$avg_wc_fst_P1_P3<fst_boundry,"D",
                     ifelse(Zdata$piratio>=pi_boundry[2],"A",
                     ifelse(Zdata$piratio<=pi_boundry[1],"C","B")))
save(Zdata,file="piratio_Fst_Zdata.rda")
############################plot 
myblue="#fcb6a5"
myred="#fdebaa"
myorange="#f08c5d"
fst_boundry
pi_boundry[2]
pi_boundry[1]
P1 <- ggplot(Zdata,aes(piratio,avg_wc_fst_P1_P3))+
    geom_point(aes(color=color), size = 0.3)+
    scale_color_manual(values=c(myblue,"grey",myred,"grey","yellow","orange"))+
    scale_x_continuous(limits=c(0,15),expand=c(0,0)) +
    scale_y_continuous(limits=c(0,1),expand=c(0,0)) +
    ylab('Fst')+
    xlab(expression(paste(pi," ratio")))+
    geom_vline(xintercept = pi_boundry[1] ,lty="dashed",color = "grey")+
    geom_vline(xintercept = pi_boundry[2],lty="dashed",color = "grey")+
    geom_hline(yintercept = fst_boundry,lty="dashed",color = "grey")+
    theme_classic()+
    theme( 
        #legend.position="none",
        text=element_text(family = "sans",size=10),
        axis.text=element_text(family = "sans",size=10),
        panel.border = element_rect(fill = NA)
    )
P1

des <- density(Zdata$piratio)
df <- data.frame(x=des$x,y=des$y)
df$quant <- factor(findInterval(df$x,pi_boundry))

P2 <-ggplot(df, aes(x,y)) + 
    geom_line() + 
    geom_ribbon(aes(ymin=0, ymax=y, fill=quant))+
    ylab('density')+
    scale_x_continuous(breaks=pi_boundry,expand=expansion(0,0)) + 
    scale_fill_manual(values = c(myred,"grey",myblue))+
    geom_vline(xintercept =  pi_boundry[1]  ,lty="dashed",color = "grey")+
    geom_vline(xintercept =  pi_boundry[2] ,lty="dashed",color = "grey")+
    theme_classic() +
    theme( 
        #legend.position="none",
        panel.border = element_rect(fill = NA),
        text=element_text(family = "sans",size=10),
        axis.text=element_text(family = "sans",size=10),
        axis.title.x = element_blank(),
        axis.text.x  = element_blank(),
        axis.ticks = element_blank()
    )
P2

des1 <- density(Zdata$avg_wc_fst_P1_P3)
df1 <- data.frame(x=des1$x,y=des1$y)
df1$quant <- factor(findInterval(df1$x,fst_boundry))
P3 <- ggplot(df1, aes(x,y)) + 
    geom_line() + 
    geom_ribbon(aes(ymin=0, ymax=y, fill=quant))+ 
    ylab('density')+
    scale_x_continuous(breaks=fst_boundry,expand=expansion(0,0)) + 
    scale_fill_manual(values = c("grey",myblue))+
    geom_vline(xintercept = fst_boundry,lty="dashed",color = "grey")+
    theme_classic()+
    theme(
        panel.border = element_rect(fill = NA),
        text=element_text(family = "sans",size=10),
        axis.text=element_text(family = "sans",size=10),
        axis.title.y = element_blank(),
        axis.text.y = element_blank(),
        axis.ticks.y = element_blank())+
    coord_flip()
P3

P1 %>%
    insert_top(P2,height = 0.5) %>%
    insert_right(P3,width  = 0.3)

##################################################################################################
#######################################manhhaton plot Fst#########################################
###############plot Fst###########################################################################
data_convert<-function(data,chr,pos,value,j='chr',t=0.95){
    chr_len <- tapply(data[,pos],data[,chr],max)
    tot=data.frame(cumsum(chr_len)-chr_len)
    data$tot=tot[data[,j],]
    data$BPcum=data[,pos]+data$tot
    data$is_highlight=ifelse(data[,value]>quantile(data[,value],t,rm.na=TRUE) , "yes", "no")
    data$is_highlight2=ifelse(data[,value]<quantile(data[,value],1-t,rm.na=TRUE) , "yes", "no")
    #============================================
    axisdf= data.frame(tapply(data$BPcum, data[,chr],function(x)(max(x)/2 + min(x)/2)))
    names(axisdf)<-c("center")
    return(list(data,axisdf))
}
###########################################################################
chrom_color=c("#62c6c1","#4c68b1","#efcfa1","#c275b0")
###########################################################################
hssfst<-Zdata %>% rename("Fst"="avg_wc_fst_P1_P3")
hssfst %<>% mutate(POS=(start+end)/2) %>%
    mutate(ochr=gsub("hic_scaffold_","",chromosome)) %>% arrange(as.numeric(ochr),POS)
hssfst %<>% drop_na()
chrlevels=hssfst$ochr[!duplicated(hssfst$ochr)]
hssfst %<>% mutate(ochr=factor(ochr,levels=chrlevels))
pdata<-data_convert(data=data.frame(hssfst),chr='ochr',pos='POS',value='Fst',j='ochr',t=0.995)

#par(mfcol=c(3,1))

p1<-ggplot(pdata[[1]], aes(x=BPcum, y=Fst)) +
    # Show all points
    geom_point(aes(color=factor(ochr,levels=chrlevels)), alpha=0.8, size=0.1) +
    scale_color_manual(values = chrom_color[1:length(pdata[[2]]$center)%%4+1]) +
    scale_x_continuous( label = chrlevels, breaks= pdata[[2]]$center ) +
    scale_y_continuous(expand = c(0, 0),limits=c(0.532,1) ) +     #  # remove space between plot area and x axis
    # Add highlighted points
    #geom_point(data=subset(pdata[[1]], is_highlight=="yes"), color="orange", size=2) +
    #geom_text_repel( data=pgid, aes(y=value,label=geneid),
    #                 size=2,max.overlaps=100) +
    #scale_x_discrete(label = chrlevels, breaks= pdata[[2]]$center)+
    xlab("chromsomes")+
    ylab(expression(Fst))+
    theme_bw()+
    theme(
        legend.position="none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank()
    )

p2<-ggplot(pdata[[1]], aes(x=BPcum, y=piratio)) +
    # Show all points
    geom_point(aes(color=factor(ochr,levels=chrlevels)), alpha=0.8, size=0.3) +
    scale_color_manual(values = chrom_color[1:length(pdata[[2]]$center)%%4+1]) +
    scale_x_continuous( label = chrlevels, breaks= pdata[[2]]$center ) +
    scale_y_continuous(expand = c(0, 0),limits=c(3.978,20) ) +     #  # remove space between plot area and x axis
    # Add highlighted points
    #geom_point(data=subset(pdata[[1]], is_highlight=="yes"), color="orange", size=2) +
    #geom_text_repel( data=pgid, aes(y=value,label=geneid),
    #                 size=2,max.overlaps=100) +
    #scale_x_discrete(label = chrlevels, breaks= pdata[[2]]$center)+
    xlab("chromsomes")+
    ylab(expression(paste(pi," ratio top 5%")))+
    theme_bw()+
    theme( 
        legend.position="none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank()
    )

p3<-ggplot(pdata[[1]], aes(x=BPcum, y=piratio)) +
    # Show all points
    geom_point(aes(color=factor(ochr,levels=chrlevels)), alpha=0.8, size=0.3) +
    scale_color_manual(values = chrom_color[1:length(pdata[[2]]$center)%%4+1]) +
    scale_x_continuous( label = chrlevels, breaks= pdata[[2]]$center ) +
    scale_y_continuous(expand = c(0, 0),limits=c(0,1.255) ) +     #  # remove space between plot area and x axis
    # Add highlighted points
    #geom_point(data=subset(pdata[[1]], is_highlight=="yes"), color="orange", size=2) +
    #geom_text_repel( data=pgid, aes(y=value,label=geneid),
    #                 size=2,max.overlaps=100) +
    #scale_x_discrete(label = chrlevels, breaks= pdata[[2]]$center)+
    xlab("chromsomes")+
    ylab(expression(paste(pi," ratio bottom 5%")))+
    theme_bw()+
    theme( 
        legend.position="none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank()
    )

# 读取文件
table <- read.table("mapk_pathway.txt.gff.in", header = TRUE)

# 创建一个新的数据框，其中包含你想要高亮的点
#highlight_data <- pdata[[1]][pdata[[1]]$chromosome %in% table$chromosome & 
#                              (pdata[[1]]$POS >= table$start) & 
#                               (pdata[[1]]$POS <= table$end)&
#                             (pdata[[1]]$Fst > 0.471) , ]
highlight_data <- pdata[[1]][, ]

highlight_data <- data.frame()

for (i in 1:nrow(pdata[[1]])) {
  for (j in 1:nrow(table)) {
    if (pdata[[1]]$chromosome[i] == table$chromosome[j] &&
        pdata[[1]]$POS[i] >= (table$start[j] -50000) &&
        pdata[[1]]$POS[i] <= (table$end[j] +50000) &&
        pdata[[1]]$Fst[i] > 0.532) {
      highlight_data <- rbind(highlight_data, pdata[[1]][i, ])
    }
  }
}
# 将 name 列合并到 highlight_data
highlight_data$name <- NA
for (i in 1:nrow(highlight_data)) {
  idx <- which(table$chromosome == highlight_data$chromosome[i] &
                 highlight_data$POS[i] >= (table$start - 50000) &
                 highlight_data$POS[i] <= (table$end + 50000))
  if (length(idx) > 0) {
    highlight_data$name[i] <- table$name[idx[1]]
  }
}


library(ggrepel)
# 在你的图中添加高亮的点
p1 <- p1 + geom_point(data = highlight_data, aes(x=BPcum, y=Fst), color = "orange", size = 2)
p1 <- p1 + geom_text_repel(data = highlight_data, aes(x = BPcum, y = Fst, label = name), size = 3, color = "black", max.overlaps = 10)

write.table(highlight_data, file = "highlight_data.txt", sep = "\t", quote = FALSE)
p1/p2/p3


##########################################################
############boxplot select regione
##########################################################
hssfst$class=ifelse(hssfst$color=='A','W_S',ifelse(hssfst$color=='C','noW_S','Whole'))
p<-ggplot(data=hssfst)
#violin plot
p1<-p+geom_boxplot(aes(x = factor(class,levels=c("W_S","Whole","noW_S")),
                   y = piratio),notch=TRUE,width=0.5,
              color="black",fill=c(myblue,"grey",myred))+
    ylim(0,10)+
    xlab("")+
    ylab(expression(paste(pi," ratio")))+
    theme_classic()+
    theme(axis.text.x=element_text(size=12,angle=0,  hjust = 0.5,
                                   vjust = 0),text=element_text(size=14))


p2<-p+geom_boxplot(aes(x = factor(class,levels=c("W_S","Whole","noW_S")),
                       y = Fst),width = 0.5,notch=TRUE,
                   color="black",fill=c(myblue,"grey",myred))+
    xlab("")+
    ylab(expression(Fst))+
    theme_classic()+
    theme(axis.text.x=element_text(size=12,angle=0,  hjust = 0.5,
                                   vjust = 0),text=element_text(size=14))

p1+p2



##########################################################
##########################################plot region#####
##########################################################
#gggenes genestructure plot
library(gggenes)
library(dplyr)
library(ggplot2)
library(GenomicFeatures)
library("scales")
#####pcadapt#############################################
#write.table(pcadf,file="pcadapt.table",sep="\t",quote=FALSE,row.names=FALSE)
hssfst %>% head()

hssfstrg<-with(hssfst,GRanges(seqnames=chromosome,
                          ranges = IRanges(start=start,end=end),
                          strand = "*",
                          piratio=piratio,
                          Fst=Fst))




############gtf  plot###################################
{
    gtf_file='Rdug.genome.gff'
    txdb<-makeTxDbFromGFF(gtf_file,format="auto")
    
    genegr<-genes(txdb)
    exongr<-unlist(exonsBy(txdb,by="gene"))
    exongr$gene_id=names(exongr)
    exons_df <- data.frame(exongr)
    #gene anno
    anno=read.table("gene.ls",sep="\t",stringsAsFactors = FALSE)
    row.names(anno)=anno$V1
}

Sgenes<-Zdata %>% filter(color=="A")  %>% #A is the P1_selectiveGene.table; C is the P3_selectiveGene.table
with(.,GRanges(seqnames=chromosome,
                              ranges = IRanges(start=start,end=end),
                              strand = "*",
                              Fst=avg_wc_fst_P1_P3))



hits<-findOverlaps(Sgenes,exongr,maxgap=0)

Sgenes=unique(exongr[subjectHits(hits)])
Sgenes$genename=anno[Sgenes$gene_id,"V2"]
write.table(Sgenes,file="P1_selectiveGene.table",sep="\t",quote=FALSE,row.names=FALSE)

#geneID="ENSG00000127463";genename="EMC1"
#geneID="ENSG00000141837";genename="CACNA1A"
#geneID="ENSG00000150995";genename="ITPR1"
#geneID="ENSG00000173692";genename="PSMD1"

{   aimgene=genegr[which(genegr$gene_id==geneID),]
    drawregion=findOverlaps(hssfstrg,aimgene,maxgap=2000)
    aimregions=queryHits(drawregion)
    plotrg=hssfstrg[(min(aimregions)-10):(max(aimregions)+10),]
    #########sub pacdf 
    hssfsthits<-findOverlaps(hssfstrg,plotrg,maxgap=0)
    hssfstdf=hssfst[unique(queryHits(hssfsthits)),]

    #########end sub pcadf
    gene_df=as.data.frame(aimgene)
    exons_in_gene=grep(sprintf('%s.*',geneID),exons_df$gene_id,fixed=FALSE)
    exons_all=c(exons_in_gene) #,exons_in_gene2
    genes_within=queryHits(findOverlaps(genegr,plotrg))
    exons_within=queryHits(findOverlaps(exongr,plotrg))
    exons_in_gene_df=exons_df[exons_in_gene,]
    exons_in_gene_df=exons_df[exons_all,]
    exons_all_gene_df=data.frame(exongr[exons_within,])
}
{    
    
    p = ggplot(hssfstdf)   #add (start+end)/2 20211214
    p1<-p + geom_line(data=hssfstdf,aes(x=POS, y=piratio),
                          col=myred,alpha=1, size=0.8)+
        geom_line(data=hssfstdf,aes(x=POS, y=Fst*4), col=myblue,alpha=1, size=0.8)+
        scale_x_continuous(labels=function(x){x/1e6},expand=c(0,0))
    
    p11<-p1+
        scale_y_continuous(expand = c(0,0),limits = c(0,4),
                           sec.axis = sec_axis(~./4,
                                               name = 'Fst',
                                               breaks = seq(0,1,0.2)))+
        geom_hline(yintercept = pi_boundry[1] ,lty="dashed",color = myred)+
        geom_hline(yintercept = pi_boundry[2],lty="dashed",color = myred)+
        geom_hline(yintercept = fst_boundry*4,lty="dashed",color = myblue)+
        ylab(expression(paste(pi, " ratio")))+
        scale_color_manual(values = brewer.pal(6,"Set2"))+
        theme_test(base_size = 15)+
        theme(axis.title.x = element_blank(),
              axis.text.x = element_blank(),
              axis.ticks.x = element_blank())
    
    p11<-p11+
        geom_rect(data=hssfstdf %>% filter(color %in% c("A","C")),aes(xmin=start, xmax=end, ymin=0, ymax=Inf),
                  fill="grey60",color=NA,alpha=0.2)
    
    #add legend forely
    df <- data.frame(a=c(2.5,2.5,18.5,18.5), 
                     b=c(6000,5300,5300,6000))
    
    (p4 <- p3+
            geom_rect(aes(xmin=4,xmax=5.4,ymin=5550,ymax=5790),
                      fill='#d5a478',color='black')+
            annotate(geom='text',x=7.5,y=5680,label='Gene Count',
                     fontface='bold',size=4.5)+
            annotate('segment',x=10.9,xend = 12.6,y=5670,yend = 5670,
                     linetype=3,cex=1)+
            annotate('text',x=11.7,y=5700,label='•',
                     size=12,color='#589c47')+
            annotate('text',x=15.4,y=5680,label='-Log10(P value)',
                     fontface='bold',size=4.5)+
            geom_line(data = df,aes(a,b),cex=0.5))

        #geom_rect(data=hssfstdf %>% filter(color=="C"),aes(xmin=start, xmax=end, ymin=0, ymax=Inf),fill=myblue,
        #          color=myblue,alpha=0.5)

    p2<-p +
        geom_segment(data=hssfstdf, aes(x=start,xend=end,y=0,yend=0),colour=myblue,size=0.3)+
        geom_rect(data=exons_all_gene_df,aes(xmin=start, xmax=end,ymin=-1,ymax=1),
                  colour=myblue, fill=myblue)+
        geom_rect(data=exons_in_gene_df,aes(xmin=start, xmax=end,ymin=-1,ymax=1),
                  colour=myred, fill=myred)+
        geom_text(data=gene_df, aes(x=(start + end)/2, y = 1.5,label=genename),size=4)+
        ylim(-1,2)+
        scale_x_continuous(labels=function(x){x/1e6},expand=c(0,0))+
        xlab(gene_df$seqnames)+
        ylab("")+
        theme_test(base_size = 15)+
        theme(
              axis.title.y = element_blank(),
              axis.text.y = element_blank(),
              axis.ticks.y = element_blank())
   
    p11 %>%
        insert_bottom(p2,height = 0.3)
    
}

########################################################################
##########################################GWAS manhatton################
########################################################################


#data_convert<-function(data,chr,pos,value,j='chr',t=0.95){
#    chr_len <- tapply(data[,pos],data[,chr],max)
#    tot=data.frame(cumsum(as.numeric(chr_len))-chr_len)
#    data$tot=tot[data[,j],]
#    data$BPcum=data[,pos]+data$tot
#    data$is_highlight=ifelse(data[,value]>quantile(data[,value],t,rm.na=TRUE) , "yes", "no")
#    data$is_highlight2=ifelse(data[,value]<quantile(data[,value],1-t,rm.na=TRUE) , "yes", "no")
    #============================================
#    axisdf= data.frame(tapply(data$BPcum, data[,chr],function(x)(max(x)/2 + min(x)/2)))
#    names(axisdf)<-c("center")
#    return(list(data,axisdf))
#}
###########################################################################
#chrom_color=c("#62c6c1","#4c68b1","#efcfa1","#c275b0")
###########################################################################

#gwas=read.table("/data/backup/yancc/RJL/GATK_pipe/run_plink/Chisq_asso.assoc.adjusted",
#                header=TRUE,stringsAsFactors = FALSE)
#gwas<-gwas %>% filter(!is.na(FDR_BH)) %>% mutate(logq=-log(FDR_BH,10)) %>%
#    mutate(ochr=gsub("hic_scaffold_","",CHR))

#chrlevels=gwas$ochr[!duplicated(gwas$ochr)]

#pdata<-data_convert(data=gwas,chr='CHR',pos='SNP',value='logq',j='ochr',t=0.95)

#par(mfcol=c(3,1))

#p1<-ggplot(pdata[[1]], aes(x=BPcum, y=logq)) +
    # Show all points
#    geom_point(aes(color=factor(CHR,levels=chrlevels)), alpha=0.8, size=0.1) +
#    scale_color_manual(values = chrom_color[1:length(pdata[[2]]$center)%%4+1]) +
#    scale_x_continuous( label = chrlevels, breaks= pdata[[2]]$center ) +
    #scale_y_continuous(expand = c(0, 0),limits=c(0.5,1) ) +     #  # remove space between plot area and x axis
    # Add highlighted points
    #geom_point(data=subset(pdata[[1]], is_highlight=="yes"), color="orange", size=2) +
    #geom_text_repel( data=pgid, aes(y=value,label=geneid),
    #                 size=2,max.overlaps=100) +
    #scale_x_discrete(label = chrlevels, breaks= pdata[[2]]$center)+
#    xlab("chromsomes")+
#    ylab(expression(-logFDR))+
#    theme_bw()+
#    theme(
#        legend.position="none",
#        panel.border = element_blank(),
#        panel.grid.major.x = element_blank(),
#        panel.grid.minor.x = element_blank()
#    )

