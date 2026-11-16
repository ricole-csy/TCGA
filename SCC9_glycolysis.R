genes <- list(
  SLC2A1 = "NM_006516",
  HK2 = "NM_000189",
  PFKP = "NM_002627",
  ALDOA = c("NM_000034", "NM_001127617", "NM_184041"),
  ENO1 = "NM_001428",
  PKM = c("NM_002654", "NM_182470"),
  LDHA = c("NM_001135239", "NM_005566"),
  PDK1 = "NM_002610",
  SLC16A1 = "NM_003051",
  SLC16A3 = c("NM_001042422", "NM_001042423", "NM_004207")
)
raw <- read.delim("~/Desktop/jeremy/TCGA/GEO/GSE111585_series_matrix.txt.gz",
                  comment.char = "!", quote = "\"", check.names = FALSE)
samples <- c("GSM3034616", "GSM3034617", "GSM3034618",
             "GSM3034619", "GSM3034620", "GSM3034621")
logv <- sapply(genes, function(ids) {
  rows <- raw[raw$ID_REF %in% ids, samples]
  colMeans(log2(rows))
})
z <- scale(logv)
score <- rowMeans(z)
group <- ifelse(samples %in% c("GSM3034619", "GSM3034620", "GSM3034621"),
                "cisplatin-resistant", "parental")

auc <- function(score, worse) {
  ok <- !is.na(score) & !is.na(worse)
  score <- score[ok]
  worse <- worse[ok]
  s1 <- score[worse == 1]
  s0 <- score[worse == 0]
  (sum(outer(s1, s0, ">")) + 0.5 * sum(outer(s1, s0, "=="))) / (length(s1) * length(s0))
}
worse <- ifelse(group == "cisplatin-resistant", 1, 0)
cat("Cisplatin-resistant AUC:", auc(score, worse), "\n")



