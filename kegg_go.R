# 安装/加载依赖
packages <- c("dplyr", "readr", "tidyr", "ggplot2", "stringr", "forcats")
to_install <- packages[!packages %in% installed.packages()[, "Package"]]
if (length(to_install) > 0) install.packages(to_install)
library(dplyr)
library(readr)
library(tidyr)
library(ggplot2)
library(stringr)
library(forcats)

# ========= 改成你的文件路径 =========
bg_file         <- "BG.gene.table.new"        # 一列：背景基因ID
go2genes_file   <- "GO2genes.table"            # 两列：GO_ID\tGeneID
go2term_file    <- "GO2term.table"             # 两列：GO_ID\tGO_NAME
kegg2genes_file <- "KEGG2genes.table"          # 两列：KEGG_ID\tGeneID
kegg2term_file  <- "KEGG2term.table"           # 两列：KEGG_ID\tKEGG_NAME

# ========= 可选：只画这些 term（精确匹配 ID 或名称）=========

# 读取背景基因
bg <- read_tsv(bg_file, col_names = FALSE, show_col_types = FALSE) %>%
  distinct(X1) %>% rename(gene = X1)

# 读取 GO 映射与名称
go2genes <- read_tsv(go2genes_file, col_names = FALSE, show_col_types = FALSE) %>%
  select(term_id = X1, gene = X2)

go2term  <- read_tsv(go2term_file,  col_names = FALSE, show_col_types = FALSE) %>%
  distinct(X1, X2) %>% rename(term_id = X1, term_name = X2)

# 读取 KEGG 映射与名称
kegg2genes <- read_tsv(kegg2genes_file, col_names = FALSE, show_col_types = FALSE) %>%
  select(term_id = X1, gene = X2)

kegg2term  <- read_tsv(kegg2term_file,  col_names = FALSE, show_col_types = FALSE) %>%
  distinct(X1, X2) %>% rename(term_id = X1, term_name = X2)

# 目标基因：你说明 GO2genes.table 的第二列就是目标基因（且包含在背景中）
target_genes <- go2genes %>% distinct(gene)

# 确保背景与目标的交集（去掉不在背景中的目标）
target_genes <- target_genes %>% semi_join(bg, by = "gene")

bg_total      <- nrow(bg)
target_total  <- nrow(target_genes)

message("背景基因数：", bg_total)
message("目标基因数：", target_total)

# 超几何检验：
# k = 每个 term 中目标基因数
# m = 每个 term 中背景基因数
# t = 目标基因总数
# N = 背景基因总数
# p = phyper(k-1, m, N-m, t, lower.tail = FALSE)

enrich_one <- function(term2genes_df, term_name_df, bg_df, target_df,
                       universe_label = c("GO", "KEGG")) {
  universe_label <- match.arg(universe_label)
  
  # 只保留背景中的映射
  term_bg_map <- term2genes_df %>%
    semi_join(bg_df, by = "gene")
  
  # 每个 term 的背景基因集合与计数 m
  term_bg_counts <- term_bg_map %>%
    group_by(term_id) %>%
    summarise(bg_genes = list(sort(unique(gene))),
              m = length(unique(gene)),
              .groups = "drop")
  
  # 每个 term 的目标基因集合与计数 k
  term_target_map <- term2genes_df %>%
    semi_join(target_df, by = "gene")
  
  term_target_counts <- term_target_map %>%
    group_by(term_id) %>%
    summarise(target_genes = list(sort(unique(gene))),
              k = length(unique(gene)),
              .groups = "drop")
  
  # 合并背景与目标计数
  res <- term_bg_counts %>%
    full_join(term_target_counts, by = "term_id") %>%
    replace_na(list(k = 0)) %>%
    # 计算超几何检验 p 值
    mutate(N = nrow(bg_df),
           t = nrow(target_df),
           n = N - m,
           pvalue = ifelse(m > 0 & t > 0,
                           phyper(k - 1, m, n, t, lower.tail = FALSE),
                           NA_real_),
           # 指标
           GeneRatio = ifelse(t > 0, k / t, NA_real_),
           BgRatio   = ifelse(N > 0, m / N, NA_real_)) %>%
    left_join(term_name_df, by = "term_id") %>%
    mutate(term_name = ifelse(is.na(term_name), term_id, term_name),
           universe  = universe_label) %>%
    arrange(desc(k), pvalue)
  
  # 多重检验校正（只对非 NA 的 p 值）
  res <- res %>%
    mutate(qvalue = ifelse(!is.na(pvalue),
                           p.adjust(pvalue, method = "BH"),
                           NA_real_))
  
  # 展平基因列表为逗号分隔字符串
  res <- res %>%
    mutate(bg_genes_str     = sapply(bg_genes,     function(x) paste(x, collapse = ",")),
           target_genes_str = sapply(replace(target_genes, sapply(target_genes, is.null), list(character(0))),
                                     function(x) paste(x, collapse = ","))) %>%
    select(universe, term_id, term_name,
           k, m, t, N, GeneRatio, BgRatio, pvalue, qvalue,
           target_genes_str, bg_genes_str)
  
  # 去掉完全没有背景基因的 term
  res <- res %>% filter(m > 0)
  
  return(res)
}

# 跑 GO 和 KEGG
go_enrich   <- enrich_one(go2genes,   go2term,   bg, target_genes, universe_label = "GO")
kegg_enrich <- enrich_one(kegg2genes, kegg2term, bg, target_genes, universe_label = "KEGG")

# 输出完整结果到 CSV
write_csv(go_enrich,   "GO_enrichment_results.csv")
write_csv(kegg_enrich, "KEGG_enrichment_results.csv")
message("已输出：GO_enrichment_results.csv 和 KEGG_enrichment_results.csv")

# 选择 TOP 20（按 k 降序再按 q 值升序，避免只看 p 值导致小集合偏差）
top_n_terms <- function(df, n = 20) {
  df %>%
    arrange(desc(k), qvalue, pvalue) %>%
    slice_head(n = n)
}

# ====== 指定的 KEGG 和 GO term（ID 或名称都可） ======
kegg_terms <- c("p53 signaling pathway",
                "MAPK signaling pathway",
                "Tight junction",
                "Ras signaling pathway",
                "Axon guidance",
                "Wnt signaling pathway",
                "Hippo signaling pathway",
                "Toll-like receptor signaling pathway",
                "MAPK signaling pathway - fly",
                "Cell adhesion molecules",
                "FGF signaling pathway",
                "Endothelin signaling pathway",
                "VEGF signaling pathway")

go_terms <- c("protein folding", "intracellular signal transduction",
              "Ras protein signal transduction", "Rap protein signal transduction", "regulation of cell cycle arrest",
              "limb morphogenesis",
              "branching morphogenesis of an epithelial tube",
              "cell differentiation",
              "angiogenesis",
              "skeletal system development",
              "extracellular matrix organization",
              "positive regulation of osteoblast differentiation")

# ====== 筛选 KEGG 和 GO（每个 term_id 仅保留“最好”的一条） ======
# 规则：优先 qvalue 最小，其次 pvalue 最小，再次 k 最大
kegg_plot_df <- kegg_enrich %>%
  filter(term_name %in% kegg_terms | term_id %in% kegg_terms) %>%
  group_by(term_id) %>%
  arrange(qvalue, pvalue, desc(k), .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  # 统一名称：如果匹配到你提供的名称，优先用你提供的名称显示
  mutate(term_name = ifelse(term_name %in% kegg_terms, term_name,
                            ifelse(term_id %in% kegg_terms, term_id, term_name))) %>%
  # 防止同名不同 ID 的重复（只在可视化时按名称去重）
  distinct(term_name, .keep_all = TRUE)

go_plot_df <- go_enrich %>%
  filter(term_id %in% go_terms | term_name %in% go_terms) %>%
  group_by(term_id) %>%
  arrange(qvalue, pvalue, desc(k), .by_group = TRUE) %>%
  slice_head(n = 1) %>%
  ungroup() %>%
  mutate(term_name = ifelse(term_name %in% go_terms, term_name,
                            ifelse(term_id %in% go_terms, term_id, term_name))) %>%
  distinct(term_name, .keep_all = TRUE)

# ====== 绘图函数 ======
bubble_plot <- function(df, title_text) {
  df %>%
    mutate(term_f = fct_reorder(term_name, GeneRatio)) %>%
    ggplot(aes(x = GeneRatio, y = term_f)) +
    geom_point(aes(size = k, color = pvalue), alpha = 0.8) +
    scale_color_gradientn(colors = c("red", "blue"),
                          trans = "log10",
                          name = "p value") +
    scale_size_continuous(name = "Target genes (k)") +
    labs(x = "GeneRatio (k / total targets)",
         y = "Term",
         title = title_text) +
    theme_bw(base_size = 12) +
    theme(panel.grid.minor = element_blank(),
          axis.title.y = element_text(size = 11),
          axis.title.x = element_text(size = 11))
}

p_kegg <- bubble_plot(kegg_plot_df, "KEGG enrichment (Selected pathways)")
p_go   <- bubble_plot(go_plot_df,   "GO enrichment (Selected terms)")


library(patchwork)

pdf("Selected_KEGG_GO_enrichment.pdf", width = 8, height = 10)

# 上下排列
(p_kegg / p_go)

dev.off()



# 合并 KEGG 和 GO 的结果
selected_terms_df <- bind_rows(
  kegg_plot_df %>% mutate(source = "KEGG"),
  go_plot_df %>% mutate(source = "GO")
)

# 导出到 CSV
write.csv(selected_terms_df,
          file = "Selected_KEGG_GO_terms.csv",
          row.names = FALSE)

