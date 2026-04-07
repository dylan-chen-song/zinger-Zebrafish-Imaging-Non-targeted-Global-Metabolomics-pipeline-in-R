# =============================================================================
# 🎛️ 运行控制面板 — 每次跑之前只改这个区域
# =============================================================================

SAMPLE <- "CTR"                 # CTR / M2 / T1 / S4
MODE   <- "POS"                 # POS / NEG

# ── 背景剔除策略 ──
BG_METHOD    <- "kmeans"        # "tic" 或 "kmeans"

# tic 参数（选了 tic 才需要填）
BG_PROB      <- 0.32            # TIC 分位数阈值
BG_DIRECTION <- "below"         # "below" = 保留低TIC (POS)
                                # "above" = 保留高TIC (NEG)

# kmeans 参数（选了 kmeans 才需要填）
BG_K                <- 8        # K-means 聚类数
BG_SEED             <- 42       # 随机种子（保证可复现）
BG_TISSUE_CLUSTERS  <- c(3)     # ⚠️ 看完 K-means 图后填入

# ── SSC 聚类参数 ──
SSC_K <- 20
SSC_S <- 1

# =============================================================================
# 以下不需要改
# =============================================================================

cfg <- yaml::read_yaml("config.yaml")

source("R/utils.R")
source("R/io.R")
source("R/preprocess.R")
source("R/clustering.R")
source("R/region.R")
source("R/logfc.R")
source("R/artifact.R")
source("R/mummichog.R")

KEY <- paste0(SAMPLE, "_", MODE)

run_params <- list(
  sample = SAMPLE,
  mode   = MODE,
  key    = KEY,
  bg     = list(method = BG_METHOD, prob = BG_PROB, direction = BG_DIRECTION,
                k = BG_K, seed = BG_SEED, tissue_clusters = BG_TISSUE_CLUSTERS),
  ssc    = list(k = SSC_K, s = SSC_S,
                r = cfg$clustering$r, weights = cfg$clustering$weights)
)

# ── Phase A: 单样本处理 ──
source("scripts/01_import_bin.R")
source("scripts/02_downsample_peak.R")
source("scripts/03_filter.R")
source("scripts/04_clean.R")            # kmeans首次跑到这会暂停，看图填cluster后重跑
source("scripts/05_cluster.R")          # 跑完看聚类图，填 config.yaml regions
source("scripts/06_region_extract.R")

message("✅ Phase A 完成: ", KEY)

# ── Phase B: 跨样本比较（全部样本的 Phase A 跑完后，取消注释跑一次）──
# source("scripts/07_logfc.R")
# source("scripts/08_artifact_filter.R")
# source("scripts/09_mummichog.R")
