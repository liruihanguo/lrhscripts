#draw Q estimates
library(RColorBrewer)
setwd('D:/成都生物所/2.树蛙项目/1.蹼大小基因或通路筛选/新分析2025/admixture')
trait<-read.table('Finallplink.fam',header=FALSE,stringsAsFactors = FALSE)
samples<-trait$V2
colpool <- colorRampPalette(brewer.pal(10, 'Paired'))(26)
#colpool=colorRampPalette(brewer.pal(10,'Spectral'))(8)
path='.'
keyw="Finallplink"

ReshStruTable<-function(path,keyw,n,blockorder=NA,decrease=NA){
        tbl=read.table(sprintf("%s/%s.%s.Q",path,keyw,n))
        row.names(tbl)<-samples
        fixcolorder=order(apply(tbl,2,function(x){return(mean(((1:length(x))^2)[x>0.5]))}))
        tbl<-tbl[,fixcolorder]
        whichmax<-apply(tbl,1,which.max)
        if(is.na(blockorder)){blockorder=unique(whichmax)}
        if(is.na(decrease)){decrease=ifelse(1:length(blockorder)%%2,TRUE,FALSE)}
        cat(blockorder,decrease,"\n")
        for (i in seq(length(blockorder))){
                tbltmp=tbl[whichmax==blockorder[i],]
                tbltmp=tbltmp[order(tbltmp[,blockorder[i]],decreasing = decrease[i]),]
                if (i==1){
                        #rm(newtbl)
                        newtbl=tbltmp
                }else{
                        newtbl=rbind(newtbl,tbltmp)
                        #cat(dim(newtbl),"\n")
                }
        }
        return(newtbl)
}

assign_color<-function(colpool,n){
  ncols=length(colpool)
  midcol=ceiling(n/2)
  headcol<-colpool[1:midcol]
  tailcol<-colpool[(ncols-(n-(midcol))+1):ncols]
  return(c(headcol,tailcol))
}

tree_order<-read.table("tree.tre.tre.tac.ls",stringsAsFactors = FALSE)

Kmax <- 8

pdf("group.pdf", width = 20, height = 10)

for (i in seq(2, Kmax, by = 4)) {
  par(mfrow = c(4, 1), mar = c(6, 4, 4, 2) + 0.1)
  
  for (n in i:min(i+3, Kmax)) {
    newtbl <- ReshStruTable(path, keyw, n)
    o <- match(tree_order$V1, row.names(newtbl))
    newtbl <- newtbl[o, ]
    
    barplot(
      t(as.matrix(newtbl)),
      col = assign_color(colpool, n),
      las = 2,
      space = 0,
      ylab = (paste("K =", n)),
      yaxt = "n",
      border = "white",
      lwd = 0.1,
      cex.names = 0.5
    )
  }
}

dev.off()

######优化长图

Kmax <- 26
pdf("group_long.pdf", width = 20, height = 25)

par(mfrow = c(Kmax - 1, 1),
    mar = c(0.1, 6, 2, 1))
#    mar = c(1.5, 6, 2, 1))

for (n in 2:Kmax) {
  
  newtbl <- ReshStruTable(path, keyw, n)
  o <- match(tree_order$V1, row.names(newtbl))
  newtbl <- newtbl[o, ]
  
  show_names <- (n == Kmax)
  
  barplot(
    t(as.matrix(newtbl)),
    col = assign_color(colpool, n),
    las = 2,
    space = 0,
    ylab = paste("K =", n),
    yaxt = "n",
    border = "white",
    lwd = 0.1,
    names.arg = if (show_names) row.names(newtbl) else NULL, 
    cex.names = if (show_names) 0.5 else 0.01
  )
}

dev.off()


########cv error折线图
df <- read.table("cv_error_ls.txt", header = TRUE)
df <- df[order(df$K), ]
pdf("cv_error_plot.pdf", width = 8, height = 6)

plot(df$K, df$cv_error,
     type = "b",
     pch = 19,
     col = "steelblue",
     lwd = 2,
     xlab = "K",
     ylab = "CV error"
     )

dev.off()


