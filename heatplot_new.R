library(ggplot2)
library(scales)

# 你的数据存储在一个名为"refined.ibd.gz.pair.ibdlength.stat.all"的文件中，每列之间用制表符分隔
# 添加列名
data <- read.table('refined_0.5re.ibd.gz.pair.ibdlength.stat.all', header = FALSE, sep = "\t")
colnames(data) <- c("col1", "col2", "total_length", "ibd_count")

# 删除total_length和ibd_count为0的行
data <- data[!(data$total_length == 0 & data$ibd_count == 0), ]

# 创建一个新的数据框，将col1和col2的位置互换
data_swapped <- data
names(data_swapped)[names(data_swapped) == "col1"] <- "temp"
names(data_swapped)[names(data_swapped) == "col2"] <- "col1"
names(data_swapped)[names(data_swapped) == "temp"] <- "col2"

# 将原始数据和互换位置的数据合并
data_combined <- rbind(data, data_swapped)

# 读取"dir.ls.new.new.sort.ls"文件，获取因子的级别
mapping <- read.table('list_ori_new.ls', header = FALSE, sep = "\t")
levels <- as.character(mapping$V2)
id_to_name <- setNames(as.character(mapping$V1), as.character(mapping$V2))
#levels <- read.table('list_ori_new.ls.in', header = FALSE, sep = "\t")$V1

# 创建一个完全的数据框，其中col1和col2的每一对组合都有一个对应的值
data_full <- expand.grid(col1 = levels, col2 = levels)
data_full <- merge(data_full, data_combined, all.x = TRUE)

# 对total_length列取对数
data_full$total_length[is.na(data_full$total_length)] <- 0
data_full$total_length <- log10(data_full$total_length)

# 创建一个新的因子级别，以便按顺序标出每一个个体
data_full$col1 <- factor(data_full$col1, levels = levels)
data_full$col2 <- factor(data_full$col2, levels = levels)

# 创建total_length的热图
p1 <- ggplot(data_full, aes(x = col1, y = col2, fill = total_length)) +
  geom_tile() +
  scale_fill_gradientn(colors =c("#000070", "#00659F", "#ADD8E6", "white", "#FF8F70", "#F16359", "#B22222"), 
                       values = rescale(c(0, 1, 2, 5, 6, 8, 10)), na.value = "#000070") +
  scale_x_discrete(limits = levels(data_full$col1)) +
  scale_y_discrete(limits = levels(data_full$col1)) +
  theme_minimal() +
  labs(x = 'col1', y = 'col2', fill = 'total_length') +
  coord_fixed()

# 保存total_length的热图为PDF文件
ggsave("total_length_heatmap.pdf", plot = p1, width = 12, height = 10)

# 创建ibd_count的热图
p2 <- ggplot(data_full, aes(x = col1, y = col2, fill = ibd_count)) +
  geom_tile() +
  scale_fill_gradientn(colors = c("#000080", "#00659F", "#ADD8E6", "white", "#FF8F70", "#FF6001", "#B22222"), 
                       values = rescale(c(0, 1, 4, 10, 20, 50, 150)), na.value = "#000070") +
  scale_x_discrete(limits = levels(data_full$col1)) +
  scale_y_discrete(limits = levels(data_full$col1)) +
  theme_minimal() +
  labs(x = 'col1', y = 'col2', fill = 'ibd_count') +
  coord_fixed()

# 保存ibd_count的热图为PDF文件
ggsave("ibd_count_heatmap.pdf", plot = p2, width = 12, height = 10)






############################################
p1 <- ggplot(data_full, aes(x = col1, y = col2, fill = total_length)) +
  geom_tile() +
  scale_fill_gradientn(colors =c("#000070", "#00659F", "#ADD8E6", "white", "#FF8F70", "#F16359", "#B22222"), 
                       values = rescale(c(0, 1, 2, 5, 6, 8, 10)), na.value = "#000070") +
  scale_x_discrete(limits = levels(data_full$col1), 
                   labels = function(x) id_to_name[x]) +
  scale_y_discrete(limits = levels(data_full$col1),
                   labels = function(x) id_to_name[x]) +
  theme_minimal() +
  labs(x = 'col1', y = 'col2', fill = 'total_length') +
  coord_fixed() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))

# 同样修改ibd_count热图的创建
p2 <- ggplot(data_full, aes(x = col1, y = col2, fill = ibd_count)) +
  geom_tile() +
  scale_fill_gradientn(colors = c("#000080", "#00659F", "#ADD8E6", "white", "#FF8F70", "#FF6001", "#B22222"), 
                       values = rescale(c(0, 1, 4, 10, 20, 50, 150)), na.value = "#000070") +
  scale_x_discrete(limits = levels(data_full$col1),
                   labels = function(x) id_to_name[x]) +
  scale_y_discrete(limits = levels(data_full$col1),
                   labels = function(x) id_to_name[x]) +
  theme_minimal() +
  labs(x = 'col1', y = 'col2', fill = 'ibd_count') +
  coord_fixed() +
  theme(axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5))
ggsave("total_length_heatmap.pdf", plot = p1, width = 12, height = 10)
ggsave("ibd_count_heatmap.pdf", plot = p2, width = 12, height = 10)
#####################################################





