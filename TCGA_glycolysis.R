library(survival)

genes <- c("SLC2A1", "HK2", "PFKP", "ALDOA", "ENO1", "PKM", "LDHA", "PDK1", "SLC16A1", "SLC16A3")

expr <- read.delim("~/Desktop/jeremy/TCGA/TCGA-HNSC_oral_cisplatin_dx_rnaseq_43_glycolysis10.tsv",
                   check.names = FALSE)
z <- scale(as.matrix(expr[, genes]))
expr$glycolysis_score <- rowMeans(z)

clin <- read.delim("~/Desktop/jeremy/TCGA/TCGA-HNSC_43_glycolysis_outcomes_CDR.tsv",
                   check.names = FALSE, stringsAsFactors = FALSE)
clin$glycolysis_score <- NULL
d <- merge(expr[, c("submitter_id", "primary_site", "glycolysis_score")],
           clin[, c("submitter_id", "cisplatin_response",
                    "CDR_treatment_outcome_first_course",
                    "CDR_OS", "CDR_OS.time",
                    "CDR_DSS", "CDR_DSS.time",
                    "CDR_PFI", "CDR_PFI.time")],
           by = "submitter_id")

fit <- coxph(Surv(CDR_PFI.time, CDR_PFI) ~ glycolysis_score, data = d)
print(summary(fit))

auc <- function(score, worse) {
  ok <- !is.na(score) & !is.na(worse)
  score <- score[ok]
  worse <- worse[ok]
  s1 <- score[worse == 1]
  s0 <- score[worse == 0]
  (sum(outer(s1, s0, ">")) + 0.5 * sum(outer(s1, s0, "=="))) / (length(s1) * length(s0))
}

fc <- d$CDR_treatment_outcome_first_course
fc_worse <- ifelse(fc == "", NA, ifelse(fc == "Complete Remission/Response", 0, 1))
cat("First-course AUC:", auc(d$glycolysis_score, fc_worse), "\n")

cis <- d$cisplatin_response
cis_worse <- ifelse(cis %in% c("Complete Response", "Partial Response"), 0,
                    ifelse(cis == "Progressive Disease", 1, NA))
cat("Cisplatin AUC:", auc(d$glycolysis_score, cis_worse), "\n")

c_index <- function(time, event, score) {
  ok <- complete.cases(time, event, score)
  dd <- data.frame(time = time[ok], event = event[ok], score = score[ok])
  fit <- coxph(Surv(time, event) ~ score, data = dd)
  cc <- unname(concordance(fit)$concordance)
  if (unname(coef(fit)) < 0) 1 - cc else cc
}

cat("PFI C-index:", c_index(d$CDR_PFI.time, d$CDR_PFI, d$glycolysis_score), "\n")
cat("OS C-index:", c_index(d$CDR_OS.time, d$CDR_OS, d$glycolysis_score), "\n")
cat("DSS C-index:", c_index(d$CDR_DSS.time, d$CDR_DSS, d$glycolysis_score), "\n")
