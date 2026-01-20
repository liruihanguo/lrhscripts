library(magrittr)
library(readr)
library(tidyr)
library(dplyr)
library(ggplot2)
library(aplot)
setwd("/data/nfs/lrh/treeforg/balance_select")
Zdata<-read.delim('chrALL.betascores.bed',header=TRUE,stringsAsFactors = FALSE)
Zdata %<>%drop_na() %>%
     filter(!(beta1 <0))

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
hssfst<-Zdata 
hssfst %<>% mutate(POS=(start+end)/2) %>%
    mutate(ochr=gsub("chr","",chr)) %>% arrange(as.numeric(ochr),POS)
hssfst %<>% drop_na()
chrlevels=hssfst$ochr[!duplicated(hssfst$ochr)]
hssfst %<>% mutate(ochr=factor(ochr,levels=chrlevels))
pdata<- data_convert(data=data.frame(hssfst),chr='ochr',pos='POS',value='beta1',j='ochr',t=0.995)

#par(mfcol=c(3,1))

p1<-ggplot(pdata[[1]], aes(x=BPcum, y=beta1)) +
    # Show all points
    geom_point(aes(color=factor(ochr,levels=chrlevels)), alpha=0.8, size=0.1) +
    scale_color_manual(values = chrom_color[1:length(pdata[[2]]$center)%%4+1]) +
    scale_x_continuous( label = chrlevels, breaks= pdata[[2]]$center ) +
    scale_y_continuous(expand = c(0, 0),limits=c(0,310) ) +     #  # remove space between plot area and x axis
    # Add highlighted points
    #geom_point(data=subset(pdata[[1]], is_highlight=="yes"), color="orange", size=2) +
    #geom_text_repel( data=pgid, aes(y=value,label=geneid),
    #                 size=2,max.overlaps=100) +
    #scale_x_discrete(label = chrlevels, breaks= pdata[[2]]$center)+
    xlab("chromsomes")+
    ylab("Beta score")+
    theme_bw()+
    theme(
        legend.position="none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank()
    )+
      # Add a horizontal line at y=164.381158
      #geom_hline(yintercept = 164.381158, color = "red")
      geom_hline(yintercept = 182.047513, color = "red")
    # 读取文件
    table <- read.table("highlight.txt", header = TRUE)
    
    # 创建一个新的数据框，其中包含你想要高亮的点
    #highlight_data <- pdata[[1]][pdata[[1]]$chromosome %in% table$chromosome &
    #                              (pdata[[1]]$POS >= table$start) &
    #                               (pdata[[1]]$POS <= table$end)&
    #                             (pdata[[1]]$Fst > 0.471) , ]
    highlight_data <- pdata[[1]][, ]
    
    highlight_data <- data.frame()
    
    for (i in 1:nrow(pdata[[1]])) {
      for (j in 1:nrow(table)) {
        if (pdata[[1]]$chr[i] == table$chromosome[j] &&
            pdata[[1]]$POS[i] >= (table$start[j]) &&
            pdata[[1]]$POS[i] <= (table$end[j]) ) {
          highlight_data <- rbind(highlight_data, pdata[[1]][i, ])
        }
      }
    }
    
    
    
    # 在你的图中添加高亮的点
    p1 <- p1 + geom_point(data = highlight_data, aes(x=BPcum, y=beta1), color = "orange", size = 2)
    write.table(highlight_data, file = "highlight_data.txt", sep = "\t", quote = FALSE)
    p1
    
    
    
    
##########################################
##############point regions###############
    library(dplyr)
    library(ggplot2)
    
    # Filter data for chr6 and within the specified range
    filtered_data <- pdata[[1]] %>%
      filter(ochr == "6", POS >= 77150000, POS <= 78150000)
    
    # Calculate average beta1 score for every 5K window
    avg_data <- filtered_data %>%
      mutate(window = cut(POS, breaks = seq(min(POS), max(POS), by = 5000))) %>%
      group_by(window) %>%
      summarize(avg_beta1 = mean(beta1, na.rm = TRUE))
    
    # Plot the data
    ggplot(avg_data, aes(x = as.numeric(window), y = avg_beta1)) +
      geom_line() +
      scale_x_continuous() +
      scale_y_continuous(expand = c(0, 0), limits = c(0, 250)) +
      xlab("chromsomes") +
      ylab("Beta score") +
      theme_bw() +
      theme(
        legend.position = "none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank()
      )
    
###########################################
    # 读取其他group单独的数据 无用的一步
    new_data <- read.table("/data/backup/lrh/02.webbed_foot/09.balance_select/splitgroup/new_AB/chrALL.betascores.bed", header = TRUE)
    data2 <- read.table("/data/backup/lrh/02.webbed_foot/09.balance_select/splitgroup/new_SH/chrALL.betascores.bed", header = TRUE, stringsAsFactors = FALSE)
    data3 <- read.table("/data/backup/lrh/02.webbed_foot/09.balance_select/splitgroup/new_SW/chrALL.betascores.bed", header = TRUE, stringsAsFactors = FALSE)
    
    # 定义一个函数来处理数据并生成平均值
    process_data <- function(data) {
      filtered_data <- data %>%
        filter(chr == "chr6", start >= 77150000, start <= 78150000)
      
      if(nrow(filtered_data) > 0) {
        avg_data <- filtered_data %>%
          mutate(window = cut(start, breaks = seq(min(start), max(start), by = 5000))) %>%
          group_by(window) %>%
          summarize(avg_beta1 = mean(beta1, na.rm = TRUE))
      } else {
        avg_data <- data.frame(window = numeric(0), avg_beta1 = numeric(0))
      }
      
      return(avg_data)
    }
    
    # 处理新数据
    avg_new_data <- process_data(new_data)
    avg_data2 <- process_data(data2)
    avg_data3 <- process_data(data3)
    
    # 在原图上添加新的折线
    ggplot() +
      geom_line(data = avg_data, aes(x = as.numeric(window), y = avg_beta1), color = "blue") +
      geom_line(data = avg_new_data, aes(x = as.numeric(window), y = avg_beta1), color = "red") +
      geom_line(data = avg_data2, aes(x = as.numeric(window), y = avg_beta1), color = "green") +
      geom_line(data = avg_data3, aes(x = as.numeric(window), y = avg_beta1), color = "purple") +
#      geom_hline(yintercept = 0, color = "black") +
      scale_x_continuous() +
      scale_y_continuous(expand = c(0, 0), limits = c(0, 250)) +
      xlab("chromsomes") +
      ylab("Beta score") +
      theme_bw() +
      theme(
        legend.position = "none",
        panel.border = element_blank(),
        panel.grid.major.x = element_blank(),
        panel.grid.minor.x = element_blank()
      )
    ########################################
    
