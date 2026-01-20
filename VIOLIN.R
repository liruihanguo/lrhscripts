setwd("D:/成都生物所/2.树蛙项目/1.蹼大小基因或通路筛选/新分析2025/形态")
df <-read.csv("violin.csv")
library(vioplot)
#ggviolin(df, "dose", "len", fill = "dose",
#         palette = c("#00AFBB", "#E7B800", "#FC4E07"),
#         add = "boxplot", add.params = list(fill = "white"))
vioplot(Q~S, data = df, 
        col=c("#fcb6a5", "#bae1ff", "#fdebaa")) # 设置小提琴颜色
# 添加图例
legend("topright", legend=c("arboreal", "shrubby", "swampy"),
       fill=c("#fcb6a5", "#bae1ff", "#fdebaa"), cex = 1)

vioplot(H~S, data = df, 
        col=c("#fcb6a5", "#bae1ff", "#fdebaa")) # 设置小提琴颜色
# 添加图例
legend("topright", legend=c("arboreal", "shrubby", "swampy"),
       fill=c("#fcb6a5", "#bae1ff", "#fdebaa"), cex = 1)

library(ggpubr)
df$S <- factor(df$S, levels = c("arboreal", "shrubby", "swampy"))
my_compare=list(c("shrubby","swampy"),c("arboreal","shrubby"),c("arboreal","swampy"))
                 ggviolin(df,x="S",y="Q",fill = "S",
         palette = c("#fcb6a5", "#bae1ff", "#fdebaa"),add = "boxplot",
         add.params = list(fill="white"))+
           stat_compare_means(comparisons = my_compare,label = "p.signif")
                 
my_compare=list(c("shrubby","swampy"),c("arboreal","shrubby"),c("arboreal","swampy"))
                 ggviolin(df,x="S",y="H",fill = "S",
         palette = c("#fcb6a5", "#bae1ff", "#fdebaa"),add = "boxplot",
         add.params = list(fill="white"))+
           stat_compare_means(comparisons = my_compare,label = "p.signif")    
                 
                 
                 
                 library(ggplot2)
                 
                 # 读取数据
                 data <- read.csv("D:/成都生物所/2.树蛙项目/1.蹼大小基因或通路筛选/新分析2025/形态/violin.csv", header = TRUE, na.strings = "NA")
                 
                 # 数据预处理
                 analysis_data <- data[complete.cases(data[, c("Q", "H")]), ]  # 移除包含NA的行
                 pca_data <- analysis_data[, c("Q", "H")]  # 选择前蹼和后蹼数据
                 groups <- analysis_data$S 
                 
                 # 执行PCA
                 pca_result <- prcomp(pca_data, center = TRUE, scale = TRUE)
                 
                 # 创建绘图数据框
                 pca_df <- data.frame(
                   PC1 = pca_result$x[, 1],
                   PC2 = pca_result$x[, 2],
                   Group = factor(groups)
                 )
                 
                 # 计算方差解释比例
                 pve <- pca_result$sdev^2 / sum(pca_result$sdev^2) * 100
                 
                 # 绘制PCA图
                 pdf("frog_pca.pdf", width = 8, height = 6)
                 ggplot(pca_df, aes(x = PC1, y = PC2, color = Group)) +
                   geom_point(size = 2) +  # 绘制样本点
                   stat_ellipse(
                     type = "t",
                     level = 0.95,        # 95%置信椭圆
                     size = 0.8,
                     linetype = "dashed",
                     show.legend = FALSE
                   ) +
                   scale_color_manual(
                     #name = "生态环境",
                     values = c("#FCB6A5", "#BED0F9", "#FDEBAA"),  # 三组颜色
                     labels = levels(factor(pca_df$Group))
                   ) +
                   labs(
                     x = paste0("PC1 (", round(pve[1], 1), "%)"),
                     y = paste0("PC2 (", round(pve[2], 1), "%)")
                   ) +
                   theme_bw() +
                   theme(
                     axis.text = element_text(size = 12),
                     axis.title = element_text(size = 14),
                     legend.title = element_text(size = 12),
                     legend.text = element_text(size = 10)
                   ) +
                   coord_equal()
                 
                 dev.off()
     
                 
                 
                 
                 library(multcomp)
                 foreweb <- df[, c("Q", "S")]
                 attach(foreweb)
                 table(S)
                 aggregate(Q, by=list(S), FUN=mean)
                 aggregate(Q, by=list(S), FUN=sd)
                 fit <- aov(Q ~ S)
                 summary(fit)
                 bartlett.test(Q ~ S,data=foreweb)
                 
                 library(multcomp)
                 posteriorweb <- df[, c("H", "S")]
                 attach(posteriorweb)
                 table(S)
                 aggregate(H, by=list(S), FUN=mean)
                 aggregate(H, by=list(S), FUN=sd)
                 fit <- aov(H ~ S)
                 summary(fit)
                 bartlett.test(H ~ S,data=posteriorweb)
                 
                 
                 
                 
 