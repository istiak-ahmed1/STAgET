# STAgET - worked examples with simulated data
#
# Run this script in R (e.g. source() it, or paste piece by piece into the
# console) after installing the package, to see every design function in
# action and to sanity-check the package on your machine.
#
#   devtools::load_all(".")     # from the package source directory, or
#   library(STAgET)           # after installing
#   source(system.file("examples", "run_examples.R", package = "STAgET"))

library(STAgET)
set.seed(1)

## ---- CRD: 1, 2, and 3 factor ------------------------------------------

crd1 <- expand.grid(Variety = paste0("V", 1:4), Rep = 1:5)
crd1$Yield <- 20 + as.numeric(factor(crd1$Variety)) * 2 + rnorm(nrow(crd1), 0, 2)
res_crd1 <- crd_analysis(crd1["Yield"], crd1$Variety, test = "LSD")
print(res_crd1$ANOVA)

crd2 <- expand.grid(N = paste0("N", 1:3), Variety = paste0("V", 1:3), Rep = 1:4)
crd2$Yield <- 15 + as.numeric(factor(crd2$N)) + as.numeric(factor(crd2$Variety)) + rnorm(nrow(crd2), 0, 2)
res_crd2 <- crd_analysis(crd2["Yield"], crd2$N, crd2$Variety, test = "HSD")
print(res_crd2$ANOVA)

crd3 <- expand.grid(N = paste0("N", 1:2), Variety = paste0("V", 1:2), Method = paste0("M", 1:2), Rep = 1:4)
crd3$Yield <- 10 + rnorm(nrow(crd3), 0, 2)
res_crd3 <- crd_analysis(crd3["Yield"], crd3$N, crd3$Variety, crd3$Method, test = "DMRT")
print(res_crd3$ANOVA)

## ---- RCBD: 1, 2, and 3 factor -----------------------------------------

rcbd1 <- expand.grid(Variety = paste0("V", 1:4), Rep = 1:4)
rcbd1$Yield <- 20 + as.numeric(factor(rcbd1$Variety)) * 2 + as.numeric(factor(rcbd1$Rep)) + rnorm(nrow(rcbd1), 0, 1.5)
res_rcbd1 <- rcbd_analysis(rcbd1["Yield"], rcbd1$Variety, rcbd1$Rep, test = "LSD")
print(res_rcbd1$ANOVA)

rcbd2 <- expand.grid(N = paste0("N", 1:3), Variety = paste0("V", 1:3), Rep = 1:4)
rcbd2$Yield <- 15 + as.numeric(factor(rcbd2$N)) + as.numeric(factor(rcbd2$Variety)) + rnorm(nrow(rcbd2), 0, 1.5)
res_rcbd2 <- rcbd_analysis(rcbd2["Yield"], rcbd2$N, rcbd2$Rep, rcbd2$Variety, test = "HSD")
print(res_rcbd2$ANOVA)

rcbd3 <- expand.grid(N = paste0("N", 1:2), Variety = paste0("V", 1:2), Method = paste0("M", 1:2), Rep = 1:4)
rcbd3$Yield <- 10 + rnorm(nrow(rcbd3), 0, 1.5)
res_rcbd3 <- rcbd_analysis(rcbd3["Yield"], rcbd3$N, rcbd3$Rep, rcbd3$Variety, rcbd3$Method, test = "DMRT")
print(res_rcbd3$ANOVA)

## ---- Split-plot --------------------------------------------------------

sp <- expand.grid(Rep = 1:4, Main = paste0("M", 1:3), Sub = paste0("S", 1:4))
sp$Yield <- 20 + as.numeric(factor(sp$Main)) + as.numeric(factor(sp$Sub)) + rnorm(nrow(sp), 0, 2)
res_sp <- splitplot_analysis(sp["Yield"], sp$Rep, sp$Main, sp$Sub, test = "LSD")
print(res_sp$ANOVA)

## ---- Split-split-plot ---------------------------------------------------

ssp <- expand.grid(Rep = 1:4, Main = paste0("M", 1:2), Sub = paste0("S", 1:2), SubSub = paste0("X", 1:3))
ssp$Yield <- 20 + as.numeric(factor(ssp$Main)) + as.numeric(factor(ssp$Sub)) + as.numeric(factor(ssp$SubSub)) + rnorm(nrow(ssp), 0, 2)
res_ssp <- splitsplitplot_analysis(ssp["Yield"], ssp$Rep, ssp$Main, ssp$Sub, ssp$SubSub, test = "LSD")
print(res_ssp$ANOVA)

## ---- Strip-plot ----------------------------------------------------------

strp <- expand.grid(Rep = 1:4, A = paste0("A", 1:3), B = paste0("B", 1:3))
strp$Yield <- 20 + as.numeric(factor(strp$A)) + as.numeric(factor(strp$B)) + rnorm(nrow(strp), 0, 2)
res_strp <- stripplot_analysis(strp["Yield"], strp$Rep, strp$A, strp$B, test = "LSD")
print(res_strp$ANOVA)

## ---- Strip-split-plot -----------------------------------------------------

sssp <- expand.grid(Rep = 1:4, A = paste0("A", 1:2), B = paste0("B", 1:2), C = paste0("C", 1:3))
sssp$Yield <- 20 + as.numeric(factor(sssp$A)) + as.numeric(factor(sssp$B)) + as.numeric(factor(sssp$C)) + rnorm(nrow(sssp), 0, 2)
res_sssp <- stripsplitplot_analysis(sssp["Yield"], sssp$Rep, sssp$A, sssp$B, sssp$C, test = "LSD")
print(res_sssp$ANOVA)

## ---- Latin Square Design --------------------------------------------------

n <- 4
lsq <- expand.grid(Row = 1:n, Col = 1:n)
lsq$Treatment <- paste0("T", ((lsq$Row + lsq$Col - 2) %% n) + 1)
lsq$Yield <- 20 + as.numeric(factor(lsq$Treatment)) + rnorm(nrow(lsq), 0, 1.5)
res_lsd <- lsd_analysis(lsq["Yield"], lsq$Row, lsq$Col, lsq$Treatment, test = "LSD")
print(res_lsd$ANOVA)

## ---- Augmented RCBD --------------------------------------------------------

blocks <- rep(c("I", "II", "III"), each = 7)
checks <- rep(c("A", "B", "C", "D"), times = 3)        # 4 checks, replicated in every block
new_entries <- paste0("E", 1:9)                         # 9 unreplicated test entries, 3 per block
treatment <- c()
for (b in 1:3) {
  treatment <- c(treatment, checks[((b - 1) * 4 + 1):(b * 4)], new_entries[((b - 1) * 3 + 1):(b * 3)])
}
aug <- data.frame(Block = blocks, Treatment = treatment)
aug$Yield <- 20 + rnorm(nrow(aug), 0, 2)
res_aug <- augmented_rcbd_analysis(aug["Yield"], aug$Block, aug$Treatment, test = "LSD")
print(res_aug$ANOVA)

## ---- Export everything to a single workbook -------------------------------

export_results(
  list(
    CRD_1F = res_crd1, CRD_2F = res_crd2, CRD_3F = res_crd3,
    RCBD_1F = res_rcbd1, RCBD_2F = res_rcbd2, RCBD_3F = res_rcbd3,
    SplitPlot = res_sp, SplitSplitPlot = res_ssp,
    StripPlot = res_strp, StripSplitPlot = res_sssp,
    LSD = res_lsd, AugmentedRCBD = res_aug
  ),
  file.path(tempdir(), "agribari_examples.xlsx")
)

cat("\nAll designs ran successfully. Workbook written to:\n",
    file.path(tempdir(), "agribari_examples.xlsx"), "\n")
