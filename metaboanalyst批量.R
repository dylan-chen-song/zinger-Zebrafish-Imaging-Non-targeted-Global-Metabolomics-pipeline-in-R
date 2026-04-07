library(MetaboAnalystR)
NEW_DIR <- "G:/MSI_Analysis_Results/FINAL_RESULTS"

jobs <- list(
  # M2 vs CTR
  list(file = "logFC_POS/M2_vs_CTR_POS_Brain_STRICT_filtered_abslogFC_1.csv",      mode = "positive", tag = "M2_vs_CTR_POS_ALL"),
  list(file = "logFC_POS/M2_vs_CTR_POS_Brain_STRICT_filtered_abslogFC_1_UP.csv",   mode = "positive", tag = "M2_vs_CTR_POS_UP"),
  list(file = "logFC_POS/M2_vs_CTR_POS_Brain_STRICT_filtered_abslogFC_1_DOWN.csv", mode = "positive", tag = "M2_vs_CTR_POS_DOWN"),
  list(file = "logFC_NEG/M2_vs_CTR_NEG_Brain_STRICT_filtered_abslogFC_1.csv",      mode = "negative", tag = "M2_vs_CTR_NEG_ALL"),
  list(file = "logFC_NEG/M2_vs_CTR_NEG_Brain_STRICT_filtered_abslogFC_1_UP.csv",   mode = "negative", tag = "M2_vs_CTR_NEG_UP"),
  list(file = "logFC_NEG/M2_vs_CTR_NEG_Brain_STRICT_filtered_abslogFC_1_DOWN.csv", mode = "negative", tag = "M2_vs_CTR_NEG_DOWN"),
  
  # T1 vs M2
  list(file = "logFC_POS/T1_vs_M2_POS_Brain_STRICT_filtered_abslogFC_1.csv",      mode = "positive", tag = "T1_vs_M2_POS_ALL"),
  list(file = "logFC_POS/T1_vs_M2_POS_Brain_STRICT_filtered_abslogFC_1_UP.csv",   mode = "positive", tag = "T1_vs_M2_POS_UP"),
  list(file = "logFC_POS/T1_vs_M2_POS_Brain_STRICT_filtered_abslogFC_1_DOWN.csv", mode = "positive", tag = "T1_vs_M2_POS_DOWN"),
  list(file = "logFC_NEG/T1_vs_M2_NEG_Brain_STRICT_filtered_abslogFC_1.csv",      mode = "negative", tag = "T1_vs_M2_NEG_ALL"),
  list(file = "logFC_NEG/T1_vs_M2_NEG_Brain_STRICT_filtered_abslogFC_1_UP.csv",   mode = "negative", tag = "T1_vs_M2_NEG_UP"),
  list(file = "logFC_NEG/T1_vs_M2_NEG_Brain_STRICT_filtered_abslogFC_1_DOWN.csv", mode = "negative", tag = "T1_vs_M2_NEG_DOWN"),
  
  # S4 vs M2
  list(file = "logFC_POS/S4_vs_M2_POS_Brain_STRICT_filtered_abslogFC_1.csv",      mode = "positive", tag = "S4_vs_M2_POS_ALL"),
  list(file = "logFC_POS/S4_vs_M2_POS_Brain_STRICT_filtered_abslogFC_1_UP.csv",   mode = "positive", tag = "S4_vs_M2_POS_UP"),
  list(file = "logFC_POS/S4_vs_M2_POS_Brain_STRICT_filtered_abslogFC_1_DOWN.csv", mode = "positive", tag = "S4_vs_M2_POS_DOWN"),
  list(file = "logFC_NEG/S4_vs_M2_NEG_Brain_STRICT_filtered_abslogFC_1.csv",      mode = "negative", tag = "S4_vs_M2_NEG_ALL"),
  list(file = "logFC_NEG/S4_vs_M2_NEG_Brain_STRICT_filtered_abslogFC_1_UP.csv",   mode = "negative", tag = "S4_vs_M2_NEG_UP"),
  list(file = "logFC_NEG/S4_vs_M2_NEG_Brain_STRICT_filtered_abslogFC_1_DOWN.csv", mode = "negative", tag = "S4_vs_M2_NEG_DOWN")
)

for (job in jobs) {
  input_file <- file.path(NEW_DIR, job$file)
  
  # 跳过不存在的文件
  if (!file.exists(input_file)) {
    message(sprintf("⏭️  %s 文件不存在，跳过", job$tag))
    next
  }
  
  # 跳过行数太少的文件（mummichog至少需要几十个峰）
  n_lines <- nrow(read.csv(input_file))
  if (n_lines < 20) {
    message(sprintf("⏭️  %s 只有 %d 个峰，太少跳过", job$tag, n_lines))
    next
  }
  
  message(sprintf("\n========== %s (%d peaks) ==========", job$tag, n_lines))
  
  mSet <- InitDataObjects("mass_all", "mummichog", FALSE, 150)
  mSet <- SetPeakFormat(mSet, "mpt")
  mSet <- UpdateInstrumentParameters(mSet, 10.0, job$mode, "yes", 0.02)
  mSet <- Read.PeakListData(mSet, input_file)
  mSet <- SanityCheckMummichogData(mSet)
  mSet <- SetPeakEnrichMethod(mSet, "mum", "v2")
  mSet <- SetMummichogPval(mSet, 0.05)
  mSet <- PerformPSEA(mSet, "dre_kegg", "current", 3, 100)
  
  out_dir <- file.path(NEW_DIR, "mummichog_results", job$tag)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  
  # 通路图
  plot_path <- file.path(out_dir, "peaks_to_paths_")
  mSet <- PlotPeaks2Paths(mSet, plot_path, "png", 150, width = NA)
  
  # 搬运官方生成的文件
  auto_files <- list.files(".", pattern = "^mummichog.*\\.csv$")
   for (af in auto_files) {
     file.copy(af, file.path(out_dir, af), overwrite = TRUE)
     file.remove(af)
   
  }
  
  message(sprintf("  ✅ %s 完成", job$tag))
}

message("\n✅ 全部 18 组 mummichog 分析完成")