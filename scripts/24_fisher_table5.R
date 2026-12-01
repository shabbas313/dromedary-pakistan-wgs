#!/usr/bin/env Rscript
# 24_fisher_table5.R - Fisher exact tests and Bonferroni correction for Table 5
# Allele counts: ALT alleles out of 12 (Pakistani, n = 6) and 20 (Arabian, n = 10),
# obtained with: bcftools view -S <group>.txt -R t5.pos | bcftools +fill-tags -- -t AC,AN
# Alleles are defined relative to the CamDro3 reference (annotated, GATK-based VCF).
# Bonferroni correction for the number of missense variants screened (N = 142).

n_tests <- 142
t5 <- data.frame(
  gene     = c("RNF217", "USP35", "RAD21L1", "SNPH", "SIRPB2", "LLGL1"),
  chr      = c(8, 10, 19, 19, 19, 16),
  pos      = c(47366548, 48200394, 24642924, 24693851, 24803691, 1127414),
  alt_pak  = c(12, 8, 8, 9, 1, 12), an_pak  = 12,
  alt_arab = c(6, 1, 2, 4, 12, 10), an_arab = 20
)

t5$af_pak  <- t5$alt_pak / t5$an_pak
t5$af_arab <- t5$alt_arab / t5$an_arab
t5$delta_af <- abs(t5$af_pak - t5$af_arab)
t5$fisher_p <- mapply(function(a, n1, b, n2)
  fisher.test(matrix(c(a, n1 - a, b, n2 - b), nrow = 2))$p.value,
  t5$alt_pak, t5$an_pak, t5$alt_arab, t5$an_arab)
t5$p_bonferroni <- pmin(1, t5$fisher_p * n_tests)

print(format(t5, digits = 3), row.names = FALSE)
write.csv(t5, "Table5_fisher.csv", row.names = FALSE)
