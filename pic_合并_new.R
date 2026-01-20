obj<-read.csv("D:/成都生物所/2.树蛙项目/1.蹼大小基因或通路筛选/新分析2025/pic/PIC2020.8.6new.csv")
ids_to_remove <- obj$id[!complete.cases(obj)]
obj
obj<- na.omit(obj)
plot(obj[,c("habitat",as.factor(posterior))],
#plot(obj["habitat"],obj["posterior"],
     xlab="relative habitat",
     ylab="relative posterior",pch=21,bg="grey",
     cex=1.4)
fit.ols<-lm(posterior~habitat,data=obj)
fit.ols
summary(fit.ols)
library(ape)
cent.tree<-read.tree("D:/成都生物所/2.树蛙项目/1.蹼大小基因或通路筛选/新分析2025/pic/Finall.merge.BWAOUT.251120_20.filtered0.2_filtered.min4.fasta.treefile")
cent.tree_2 <- root(cent.tree, outgroup = "62", resolve.root = TRUE)
cent.tree_2=drop.tip(cent.tree,ids_to_remove)
plot(cent.tree_2)
obj <- obj[match(cent.tree_2$tip.label, obj$id), ]
#habitat<-setNames(obj[,"habitat"],
#                  rownames(obj))
#posterior<-setNames(obj[,"posterior"],rownames(obj))
habitat <- obj[, "habitat"]
names(habitat) <- obj$id
posterior <- obj[, "posterior"]
names(posterior) <- obj$id
pic.habitat<-pic(as.factor(habitat),cent.tree_2)
pic.posterior<-pic(posterior,cent.tree_2)
fit.pic<-lm(pic.posterior~pic.habitat+0)
fit.pic
summary(fit.pic)
plot(pic.posterior ~ pic.habitat,col="red",pch = 20, cex = 2)
abline(a = 0, b = coef(fit.pic))


obj<-read.csv("D:/成都生物所/2.树蛙项目/1.蹼大小基因或通路筛选/新分析2025/pic/PIC2020.8.6new.csv")
ids_to_remove <- obj$id[!complete.cases(obj)]
obj
obj<- na.omit(obj)
plot(obj[,c("habitat","fore.web")],
     xlab="relative habitat",
     ylab="relative fore.web",pch=21,bg="grey",
     cex=1.4)
fit.ols<-lm(fore.web~habitat,data=obj)
fit.ols
summary(fit.ols)
library(ape)
cent.tree<-read.tree("D:/成都生物所/2.树蛙项目/1.蹼大小基因或通路筛选/新分析2025/pic/Finall.merge.BWAOUT.251120_20.filtered0.2_filtered.min4.fasta.treefile")
cent.tree_2 <- root(cent.tree, outgroup = "62", resolve.root = TRUE)
cent.tree_2=drop.tip(cent.tree,ids_to_remove)
plot(cent.tree_2)
obj <- obj[match(cent.tree_2$tip.label, obj$id), ]
#habitat<-setNames(obj[,"habitat"],
#                  rownames(obj))
#fore.web<-setNames(obj[,"fore.web"],rownames(obj))
habitat <- obj[, "habitat"]
names(habitat) <- obj$id
posterior <- obj[, "fore.web"]
names(posterior) <- obj$id
pic.habitat<-pic(as.factor(habitat),cent.tree_2)
pic.fore.web<-pic(posterior,cent.tree_2)
fit.pic<-lm(pic.fore.web~pic.habitat+0)
fit.pic
summary(fit.pic)
plot(pic.fore.web ~ pic.habitat,col="red",pch = 20, cex = 2)
abline(a = 0, b = coef(fit.pic))


###########dbRDA+方差分解###########
library(vegan)
phylo_dist <- cophenetic(cent.tree_2)
library(geosphere)
geog_dist <- distm( x = obj[, c("Lon", "Lat")], fun = distGeo)
rownames(geog_dist) <- obj$id
colnames(geog_dist) <- obj$id

library(cluster)
obj$habitat <- as.factor(obj$habitat)
habitat <- data.frame(habitat = obj$habitat)
rownames(habitat) <- obj$id
habitat_dist <- daisy(habitat, metric = "gower")
habitat_dist <- as.matrix(habitat_dist)

traitQ_dist  <- dist(obj$fore.web)
traitQ_dist  <- as.matrix(traitQ_dist)
rownames(traitQ_dist) <- obj$id
colnames(traitQ_dist) <- obj$id

traitH_dist  <- dist(obj$posterior)
traitH_dist  <- as.matrix(traitH_dist)
rownames(traitH_dist) <- obj$id
colnames(traitH_dist) <- obj$id


library(vegan)
# 转换为PCoA主坐标
pcoa_genetic <- cmdscale(phylo_dist, eig = TRUE, k = 10)
pcoa_geog <- cmdscale(geog_dist, eig = TRUE, k = 10)
pcoa_habitat <- cmdscale(habitat_dist, eig = TRUE, k = 10)
pcoa_traitQ <- cmdscale(traitQ_dist, eig = TRUE, k = 10)
pcoa_traitH <- cmdscale(traitH_dist, eig = TRUE, k = 10)

# 选择解释率>80%的主轴
exp_var_genetic <- cumsum(pcoa_genetic$eig)/sum(pcoa_genetic$eig)
k_genetic <- sum(exp_var_genetic < 0.8) + 1

exp_var_geog <- cumsum(pcoa_geog$eig)/sum(pcoa_geog$eig)
k_geog <- sum(exp_var_geog < 0.8) + 1

exp_var_habitat <- cumsum(pcoa_habitat$eig)/sum(pcoa_habitat$eig)
k_habitat <- sum(exp_var_habitat < 0.8) + 1

exp_var_traitQ <- cumsum(pcoa_traitQ$eig)/sum(pcoa_traitQ$eig)
k_traitQ <- sum(exp_var_traitQ < 0.8) + 1

exp_var_traitH <- cumsum(pcoa_traitH$eig)/sum(pcoa_traitH$eig)
k_traitH <- sum(exp_var_traitH < 0.8) + 1

# 提取主坐标
scores_genetic <- pcoa_genetic$points[, 1:k_genetic]
scores_geog <- pcoa_geog$points[, 1:k_geog]
scores_habitat <- pcoa_habitat$points[, 1:k_habitat]
scores_traitQ <- pcoa_traitQ$points[, 1:k_traitQ]
scores_traitH <- pcoa_traitH$points[, 1:k_traitH]

# RDA
rda_full <- dbrda(scores_habitat ~ scores_genetic + scores_geog + scores_traitQ + scores_traitH)
anova(rda_full, permutations = 999)

rda_genetic <- dbrda(scores_habitat ~ scores_genetic + Condition(scores_geog + scores_traitQ+scores_traitH))
anova(rda_genetic, permutations = 999)

rda_geog <- dbrda(scores_habitat ~ scores_geog + Condition(scores_genetic + scores_traitQ+scores_traitH))
anova(rda_geog, permutations = 999)

rda_traitQ <- dbrda(scores_habitat ~ scores_traitQ + Condition(scores_genetic + scores_geog+scores_traitH))
anova(rda_traitQ, permutations = 999)

rda_traitH <- dbrda(scores_habitat ~ scores_traitH + Condition(scores_genetic + scores_geog+scores_traitQ))
anova(rda_traitH, permutations = 999)

# 方差分解
var_part <- varpart(scores_habitat, 
                    ~ scores_genetic,
                    ~ scores_geog,
                    ~ scores_traitQ,
                    ~ scores_traitH)

# 可视化
plot(var_part, digits = 2, Xnames = c("phylo", "geo", "hands", "feet"))
