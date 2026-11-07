################################################################################
#     MATERNAL VEGETARIAN/PLANT-BASED DIETS AND CORD BLOOD DNA METHYLATION     #
################################################################################

# Last edited date: 26-Oct-2026
# This script is to compare EWAS meta-analysis results (fully-adjusted model) before and after restricting Project Viva to non-Hispanic White participants.

## --------------------------------------------------------------------------- ##
## 0.  House-keeping                                                           ##
## --------------------------------------------------------------------------- ##

rm(list = ls())
options(width = 200)  # wide console so that tables print on one line in the log

## --------------------------------------------------------------------------- ##
## 1.  Libraries                                                               ##
## --------------------------------------------------------------------------- ##

suppressPackageStartupMessages({
  library(data.table)
  library(meffil)
  library(maxprobes)
  library(ggplot2)
  library(ggforestplot)
  library(glue)
})

# Packages used without attaching
# [NOTE: fread() needs R.utils to read the gzipped Zhou masks, and ggforce provides facet_col().]
for (pkg in c("R.utils", "ggforce")) {
  if (!requireNamespace(pkg, quietly = TRUE))
    stop("Package not installed: ", pkg)
}

message(paste(capture.output(sessionInfo()), collapse = "\n"))

## --------------------------------------------------------------------------- ##
## 2.  Paths & parameters                                                      ##
## --------------------------------------------------------------------------- ##

base_dir <- "/user/work/zd20208/MatVegDiet_PACE_EWAS"
main_dir <- file.path(base_dir, "results", "meta")             # main analysis (Project Viva: all participants)
viva_dir <- file.path(base_dir, "results", "meta_Viva_White")  # Project Viva restricted to non-Hispanic White participants
out_dir  <- file.path(viva_dir, "consistency")
dir.create(out_dir, showWarnings = FALSE)

# [PLEASE CHANGE] Zhou SNP masks (the same two files as used in 04_screen_EWAS.meta.R)
zhou.hm450 <- file.path(base_dir, "data", "resources", "HM450.hg38.mask.tsv.gz")
zhou.epic  <- file.path(base_dir, "data", "resources", "EPIC.hg38.mask.tsv.gz")

prefix      <- "450K&EPIC"
model       <- "AddModel"
model_label <- "Fully-adjusted model"

exp_order  <- c("veggie2", "PDI", "hPDI", "uPDI")
exp_labels <- c(
  veggie2 = "Pesco-/full vs. non-vegetarian",
  PDI     = "Overall plant-based diet index (PDI)",
  hPDI    = "Healthful plant-based diet index (hPDI)",
  uPDI    = "Unhealthful plant-based diet index (uPDI)"
)

veggie_exps <- c("veggie2")
pdi_exps    <- c("PDI", "hPDI", "uPDI")

n_studies <- c(veggie2 = 4, PDI = 9, hPDI = 9, uPDI = 9)  # length of the METAL Direction string

# Labels and colours of the two runs
# [NOTE: The main analysis is the last level so that, like the fully-adjusted model in
#        450K&EPIC_05_model.compare_EWAS.meta.R, it is plotted on top and listed first in the legend.]
run_labels <- c(
  viva = "Project Viva restricted to\nnon-Hispanic White participants",
  main = "Main analysis"
)
run_colours <- setNames(c("navyblue", "darkred"), run_labels)

# Check that every input file exists before any heavy reading
in_files <- c(
  zhou.hm450,
  zhou.epic,
  file.path(c(main_dir, viva_dir), "metal_commands.txt"),
  file.path(main_dir, glue("ewas.res.{model}.{exp_order}.txt")),
  file.path(viva_dir, glue("ewas.res.{model}.{exp_order}.txt"))
)
if (!all(file.exists(in_files)))
  stop("Input file(s) not found:\n  ", paste(in_files[!file.exists(in_files)], collapse = "\n  "))
if (!dir.exists(out_dir))
  stop("Output folder not found: ", out_dir)

## --------------------------------------------------------------------------- ##
## 3.  Main-analysis results reported in the manuscript                        ##
## --------------------------------------------------------------------------- ##

# [NOTE: Copied from Supplementary Table 5 (CpGs available on both 450K and EPIC with p < 1e-5),
#        Table 2 and the Methods. They are used only to confirm that this script reproduces the
#        main analysis exactly before the two runs are compared.]
st5 <- data.table(
  Exposure = rep(exp_order, times = c(4, 5, 4, 11)),
  CpG = c(
    # veggie2
    "cg23084016", "cg21853542", "cg19949550", "cg23127291",
    # PDI
    "cg22503047", "cg09344644", "cg23381267", "cg05329906", "cg07457882",
    # hPDI
    "cg17396404", "cg25963505", "cg04789644", "cg13396080",
    # uPDI
    "cg14972155", "cg16875104", "cg18262201", "cg05833351", "cg24371425", "cg10237479",
    "cg21964481", "cg01253826", "cg01434559", "cg03511628", "cg01671895"
  ),
  Effect = c(
    1.50e-02, 9.78e-03, -1.16e-02, -1.51e-02,
    1.23e-04, -3.27e-05, -2.10e-04, 6.89e-05, 8.92e-05,
    -0.0004405, -7.50e-04, 1.13e-04, -1.31e-04,
    1.09e-03, -1.08e-03, -7.33e-04, 7.13e-05, 8.88e-04, 1.23e-04,
    2.81e-04, -3.28e-05, 0.0006665, -1.86e-03, -7.70e-05
  ),
  P = c(
    1.09e-07, 5.09e-06, 9.66e-06, 9.78e-06,
    5.94e-07, 7.22e-07, 6.46e-06, 8.55e-06, 8.93e-06,
    3.96e-06, 5.01e-06, 6.61e-06, 6.70e-06,
    6.52e-08, 4.41e-07, 8.29e-07, 1.08e-06, 2.15e-06, 4.59e-06,
    4.76e-06, 5.15e-06, 6.13e-06, 7.40e-06, 8.18e-06
  )
)
stopifnot(nrow(st5) == 24, !anyDuplicated(st5$CpG))  # 4 + 5 + 4 + 11 CpGs

fdr_st5 <- data.table(
  Exposure = c("veggie2", "uPDI"),
  CpG      = c("cg23084016", "cg14972155"),
  FDR      = c("0.042", "0.025")
)  # the only common-probe CpGs with FDR < 0.05 (Table 2)

n_common_range <- c(380546, 380573)  # common CpGs analysed per exposure (Methods)
n_epiconly_pdi <- 357885             # EPIC-specific CpGs analysed for the PDIs (Methods)

## --------------------------------------------------------------------------- ##
## 4.  Probe universes & BAD-probe list (as in 04_screen_EWAS.meta.R)          ##
## --------------------------------------------------------------------------- ##

### 4.1  Probe universes  --------------------------------------------------- ###

cpg.450k <- meffil.get.features("450k")$name
cpg.epic <- meffil.get.features("epic")$name

cpg.overlap  <- intersect(cpg.450k, cpg.epic)
cpg.epiconly <- setdiff(cpg.epic, cpg.450k)

### 4.2  Zhou SNP masking  -------------------------------------------------- ###

read_zhou_mask <- function(fn) {
  if (!file.exists(fn))
    stop("File not found: ", fn)
  hdr <- names(fread(fn, nrows = 0))
  id.col   <- hdr[match(TRUE, tolower(hdr) %in% c("probe_id", "probeid"))]
  if (is.na(id.col))
    stop("Probe-ID column not found in ", basename(fn))
  mask.col <- hdr[match(TRUE, tolower(hdr) %in% c("mask_general", "mask.general"))]
  if (is.na(mask.col))
    stop("MASK_general column not found in ", basename(fn))
  dt <- fread(fn,
              select = c(id.col, mask.col),
              showProgress = FALSE)
  dt[get(mask.col) != 0 & !is.na(get(mask.col)), get(id.col)]
}

message("Reading Zhou SNP mask ...")
bad.snp <- union(read_zhou_mask(zhou.hm450), read_zhou_mask(zhou.epic))
message("  SNP-affected probes (Zhou)    : ", length(bad.snp))

### 4.3  Cross-reactive probes (maxprobes)  --------------------------------- ###

xr_450k       <- maxprobes::xreactive_probes("450K")
xr_epic       <- maxprobes::xreactive_probes("EPIC")
bad.xreactive <- union(xr_450k, xr_epic)
if (!length(bad.xreactive))
  stop("Cross-reactive list is empty! Please check platform args in xreactive_probes().")
message("  Cross-reactive probes         : ", length(bad.xreactive))

### 4.4  Sex chromosomes & control probes  ---------------------------------- ###

anno_450k <- meffil.get.features("450k")
anno_epic <- meffil.get.features("epic")

bad.sex.450k <- anno_450k$name[anno_450k$chromosome %in% c("chrX", "chrY")]
bad.sex.epic <- anno_epic$name[anno_epic$chromosome %in% c("chrX", "chrY")]
bad.sex      <- union(bad.sex.450k, bad.sex.epic)

bad.ctrl.450k <- anno_450k$name[!grepl("^cg|^ch", anno_450k$name)]
bad.ctrl.epic <- anno_epic$name[!grepl("^cg|^ch", anno_epic$name)]
bad.ctrl      <- union(bad.ctrl.450k, bad.ctrl.epic)

message("  Sex-chromosome probes         : ", length(bad.sex))
message("  Control probes                : ", length(bad.ctrl))

### 4.5  Combined BAD list & probes kept  ----------------------------------- ###

bad.probes <- Reduce(union, list(bad.snp, bad.xreactive, bad.sex, bad.ctrl))
message("  TOTAL probes to exclude       : ", length(bad.probes))

cpg.overlap_keep  <- setdiff(cpg.overlap,  bad.probes)  # same as the 450K&EPIC_ files
cpg.epiconly_keep <- setdiff(cpg.epiconly, bad.probes)  # same as the EPIC.only_ files

## --------------------------------------------------------------------------- ##
## 5.  Helper functions                                                        ##
## --------------------------------------------------------------------------- ##

# Read one METAL output file (fixed-effect columns only) and harmonise column names
read_meta <- function(mydir, myexp) {
  fn   <- file.path(mydir, glue("ewas.res.{model}.{myexp}.txt"))
  cols <- c("MarkerName", "Effect", "StdErr", "Pvalue", "Direction")
  dt   <- fread(fn, select = cols, showProgress = FALSE)
  if (!all(cols %in% names(dt)))
    stop("Missing column(s) in ", fn, ": ", paste(setdiff(cols, names(dt)), collapse = ", "))
  setnames(dt, c("MarkerName", "StdErr", "Pvalue"), c("CpG", "SE", "P"))
  if (anyDuplicated(dt$CpG))
    stop("Duplicated CpGs in ", fn)
  if (!all(sapply(dt[, .(Effect, SE, P)], is.numeric)))
    stop("Effect, StdErr or Pvalue not read as numbers in ", fn)
  return(dt)
}

# List the cohort files (cohort folder + file name) read by METAL for each model and exposure
get_metal_inputs <- function(mydir) {
  cmd   <- readLines(file.path(mydir, "metal_commands.txt"))
  block <- cumsum(grepl("^\\s*OUTFILE", cmd))
  out <- rbindlist(lapply(setdiff(unique(block), 0), function(b) {
    lines <- cmd[block == b]
    files <- trimws(sub("^\\s*PROCESSFILE", "", grep("^\\s*PROCESSFILE", lines, value = TRUE)))
    if (!length(files))
      return(NULL)
    data.table(
      Model    = sub(".*ewas\\.res\\.([^.]+)\\.([^ .]+).*", "\\1", lines[1]),
      Exposure = sub(".*ewas\\.res\\.([^.]+)\\.([^ .]+).*", "\\2", lines[1]),
      Input    = sub(".*/([^/]+/[^/]+)$", "\\1", files)
    )
  }))
  if (!nrow(out))
    out <- data.table(Model = character(), Exposure = character(), Input = character())
  return(out)
}

# One row of the reconciliation table
check_row <- function(mystep, myexp, myexpected, myactual, mypass) {
  data.table(
    Step     = mystep,
    Exposure = myexp,
    Expected = as.character(myexpected),
    Actual   = as.character(myactual),
    Flag     = ifelse(isTRUE(mypass), "PASS", "FAIL")
  )
}

# Print a table into the log (via message, so that it stays in order with the progress lines)
show_table <- function(mytab) {
  message(paste(capture.output(print(mytab, nrows = Inf)), collapse = "\n"))
}

fmt_n <- function(x) format(x, big.mark = ",")

# Drop one cohort's character (position mypos) from METAL Direction strings
drop_char <- function(mydirection, mypos) {
  paste0(substr(mydirection, 1, mypos - 1), substr(mydirection, mypos + 1, nchar(mydirection)))
}

## --------------------------------------------------------------------------- ##
## 6.  Cohort files read by METAL in each run                                  ##
## --------------------------------------------------------------------------- ##

inputs_main <- get_metal_inputs(main_dir)[Model == model]
inputs_viva <- get_metal_inputs(viva_dir)[Model == model]

inputs_all <- merge(
  inputs_main[, .(Exposure, Input, In_main = rep(TRUE, .N))],
  inputs_viva[, .(Exposure, Input, In_viva = rep(TRUE, .N))],
  by  = c("Exposure", "Input"),
  all = TRUE
)
inputs_all[is.na(In_main), In_main := FALSE]
inputs_all[is.na(In_viva), In_viva := FALSE]

message("\nCohort files read by METAL (", model, "; veggie1 listed for information only):")
show_table(inputs_all)

## --------------------------------------------------------------------------- ##
## 7.  Compare the two runs, exposure by exposure                              ##
## --------------------------------------------------------------------------- ##

summary_list <- list()
top_list     <- list()
check_list   <- list()

for (my_exp in exp_order) {
  message("\n======= ", my_exp, " (", model, ") =======")

  ### 7.1  Read both runs  -------------------------------------------------- ###

  res_main <- read_meta(main_dir, my_exp)
  res_viva <- read_meta(viva_dir, my_exp)

  ### 7.2  Same studies in both runs, except Project Viva  ------------------ ###

  inp     <- inputs_all[Exposure == my_exp]
  is_viva <- grepl("viva", inp$Input, ignore.case = TRUE)
  check_list[[length(check_list) + 1]] <- check_row(
    "Cohort files: non-Viva files shared / Viva files in main / Viva files in restricted run",
    my_exp,
    "all shared / 1 / 1",
    glue("{sum(!is_viva & inp$In_main & inp$In_viva)} shared, ",
         "{sum(!is_viva & xor(inp$In_main, inp$In_viva))} not shared / ",
         "{sum(is_viva & inp$In_main)} / {sum(is_viva & inp$In_viva)}"),
    nrow(inp) > 0 && all(inp$In_main[!is_viva] & inp$In_viva[!is_viva]) &&
      sum(is_viva & inp$In_main) == 1 && sum(is_viva & inp$In_viva) == 1
  )

  # Cohort files in METAL order (= order of the Direction characters)
  ord_main <- inputs_main[Exposure == my_exp, Input]
  ord_viva <- inputs_viva[Exposure == my_exp, Input]
  pos_main <- grep("viva", ord_main, ignore.case = TRUE)
  pos_viva <- grep("viva", ord_viva, ignore.case = TRUE)
  same_order <- length(pos_main) == 1 && length(pos_viva) == 1 &&
    identical(ord_main[-pos_main], ord_viva[-pos_viva])

  nchar_main <- unique(nchar(res_main$Direction))
  nchar_viva <- unique(nchar(res_viva$Direction))
  check_list[[length(check_list) + 1]] <- check_row(
    "Number of studies (Direction length | cohort files): main | restricted run",
    my_exp,
    n_studies[[my_exp]],
    glue("{paste(nchar_main, collapse = '/')} | {length(ord_main)} : ",
         "{paste(nchar_viva, collapse = '/')} | {length(ord_viva)}"),
    setequal(c(nchar_main, nchar_viva, length(ord_main), length(ord_viva)), n_studies[[my_exp]])
  )

  ### 7.3  Split into probe sets & compute FDR (as in 03(1)_top)  ----------- ###
  # [NOTE: FDR is calculated separately for common and EPIC-only probes, as in the main analysis.]

  res_main.common <- res_main[CpG %in% cpg.overlap_keep]
  res_viva.common <- res_viva[CpG %in% cpg.overlap_keep]
  res_main.epic   <- res_main[CpG %in% cpg.epiconly_keep]
  res_viva.epic   <- res_viva[CpG %in% cpg.epiconly_keep]

  res_main.common[, FDR := p.adjust(P, "fdr")]
  res_viva.common[, FDR := p.adjust(P, "fdr")]

  message("  Common CpGs   : ", fmt_n(nrow(res_main.common)), " (main) | ", fmt_n(nrow(res_viva.common)), " (restricted)")
  message("  EPIC-only CpGs: ", fmt_n(nrow(res_main.epic)), " (main) | ", fmt_n(nrow(res_viva.epic)), " (restricted)")

  ### 7.4  Main run reproduces the manuscript  ------------------------------ ###

  n_main.2plus <- res_main.common[nchar(gsub("?", "", Direction, fixed = TRUE)) >= 2, .N]
  check_list[[length(check_list) + 1]] <- check_row(
    "Common CpGs analysed (main run)",
    my_exp,
    paste(fmt_n(n_common_range), collapse = " to "),
    glue("{fmt_n(nrow(res_main.common))} ({fmt_n(n_main.2plus)} in >= 2 studies)"),
    between(nrow(res_main.common), n_common_range[1], n_common_range[2])
  )

  top_main <- res_main.common[P < 1e-5]
  st5_exp  <- st5[Exposure == my_exp, .(CpG, Effect_st5 = Effect, P_st5 = P)]
  check_list[[length(check_list) + 1]] <- check_row(
    "Common CpGs with p < 1e-5 (main run) = Supplementary Table 5",
    my_exp,
    nrow(st5_exp),
    nrow(top_main),
    setequal(top_main$CpG, st5_exp$CpG)
  )

  st5_chk  <- merge(st5_exp, top_main, by = "CpG")
  rel_diff <- if (nrow(st5_chk)) st5_chk[, max(abs(c(Effect / Effect_st5 - 1, P / P_st5 - 1)))] else NA
  check_list[[length(check_list) + 1]] <- check_row(
    "Effect and P of these CpGs = Supplementary Table 5 (CpGs matched; max relative difference)",
    my_exp,
    glue("{nrow(st5_exp)}; < 0.01"),
    glue("{nrow(st5_chk)}; {signif(rel_diff, 2)}"),
    nrow(st5_chk) == nrow(st5_exp) && isTRUE(rel_diff < 0.01)
  )

  fdr_main <- res_main.common[FDR < 0.05, paste(CpG, sprintf("%.3f", FDR))]
  fdr_exp  <- fdr_st5[Exposure == my_exp, paste(CpG, FDR)]
  check_list[[length(check_list) + 1]] <- check_row(
    "Common CpGs with FDR < 0.05 (main run) = Table 2",
    my_exp,
    if (length(fdr_exp)) paste(fdr_exp, collapse = "; ") else "none",
    if (length(fdr_main)) paste(fdr_main, collapse = "; ") else "none",
    setequal(fdr_main, fdr_exp)
  )

  if (my_exp %in% pdi_exps) {
    check_list[[length(check_list) + 1]] <- check_row(
      "EPIC-only CpGs analysed (main run)",
      my_exp,
      fmt_n(n_epiconly_pdi),
      fmt_n(nrow(res_main.epic)),
      nrow(res_main.epic) == n_epiconly_pdi
    )
  }

  ### 7.5  EPIC-only probes unchanged (Project Viva used the 450K array)  --- ###

  res_both.epic <- merge(res_main.epic, res_viva.epic, by = "CpG", suffixes = c("_main", "_viva"))
  epic_maxdiff  <- if (nrow(res_both.epic)) res_both.epic[, max(abs(c(Effect_main - Effect_viva, SE_main - SE_viva, P_main - P_viva)))] else NA
  epic_dir_same <- identical(res_both.epic$Direction_main, res_both.epic$Direction_viva)
  epic_same <- nrow(res_both.epic) > 0 &&
    nrow(res_both.epic) == nrow(res_main.epic) &&
    nrow(res_both.epic) == nrow(res_viva.epic) &&
    identical(res_both.epic$Effect_main, res_both.epic$Effect_viva) &&
    identical(res_both.epic$SE_main, res_both.epic$SE_viva) &&
    identical(res_both.epic$P_main, res_both.epic$P_viva) &&
    epic_dir_same
  check_list[[length(check_list) + 1]] <- check_row(
    "EPIC-only CpGs identical in both runs",
    my_exp,
    "identical",
    glue("{fmt_n(nrow(res_both.epic))} matched; max |difference| = {signif(epic_maxdiff, 2)}; ",
         "Direction identical = {epic_dir_same}"),
    epic_same
  )

  ### 7.6  Genome-wide concordance of effect estimates (common probes)  ----- ###

  res_both.common <- merge(res_main.common, res_viva.common, by = "CpG", suffixes = c("_main", "_viva"))
  r_effect <- if (nrow(res_both.common) > 2) res_both.common[, cor(Effect_main, Effect_viva, use = "complete.obs")] else NA_real_
  max_diff <- if (nrow(res_both.common)) res_both.common[, max(abs(Effect_main - Effect_viva), na.rm = TRUE)] else NA_real_
  check_list[[length(check_list) + 1]] <- check_row(
    "Common-probe estimates changed (Project Viva results replaced)",
    my_exp,
    "max |difference| > 0",
    signif(max_diff, 2),
    isTRUE(max_diff > 0)
  )
  message("  Pearson r of effect estimates (common CpGs): ", sprintf("%.3f", r_effect))

  # Non-Viva studies unchanged on common probes
  # [NOTE: METAL writes one Direction character per cohort file in PROCESSFILE order, so once the
  #        Project Viva character is dropped the two runs must agree exactly; CpGs without Project
  #        Viva data in both runs must have identical results.]
  if (same_order) {
    dir_same  <- identical(drop_char(res_both.common$Direction_main, pos_main),
                           drop_char(res_both.common$Direction_viva, pos_viva))
    no_viva   <- res_both.common[substr(Direction_main, pos_main, pos_main) == "?" &
                                   substr(Direction_viva, pos_viva, pos_viva) == "?"]
    novv_same <- identical(no_viva$Effect_main, no_viva$Effect_viva) &&
      identical(no_viva$SE_main, no_viva$SE_viva) &&
      identical(no_viva$P_main, no_viva$P_viva)
  } else {
    dir_same  <- FALSE
    no_viva   <- res_both.common[0]
    novv_same <- FALSE
  }
  check_list[[length(check_list) + 1]] <- check_row(
    "Non-Viva studies unchanged: Direction without Viva identical; CpGs without Viva data identical",
    my_exp,
    "TRUE; TRUE",
    glue("{dir_same}; {novv_same} ({fmt_n(nrow(no_viva))} CpGs)"),
    same_order && dir_same && novv_same
  )

  ### 7.7  Top CpGs from the main run, looked up in the restricted run  ----- ###

  top_both <- merge(
    top_main[, .(CpG, Effect, SE, P, FDR, Direction)],
    res_viva.common[, .(CpG, Effect, SE, P, FDR, Direction)],
    by       = "CpG",
    all.x    = TRUE,
    suffixes = c("_main", "_viva")
  )
  check_list[[length(check_list) + 1]] <- check_row(
    "Top CpGs available in the restricted run",
    my_exp,
    nrow(top_main),
    sum(!is.na(top_both$Effect_viva)),
    !anyNA(top_both$Effect_viva)
  )

  z <- qnorm(0.975)  # same 95% CI as ggforestplot
  top_both[, `:=`(
    Exposure         = my_exp,
    LCI_main         = Effect_main - z * SE_main,
    UCI_main         = Effect_main + z * SE_main,
    LCI_viva         = Effect_viva - z * SE_viva,
    UCI_viva         = Effect_viva + z * SE_viva,
    Same_direction   = sign(Effect_main) == sign(Effect_viva),
    P_lt_1e5_viva    = P_viva < 1e-5,
    FDR_lt_0.05_main = FDR_main < 0.05,
    FDR_lt_0.05_viva = FDR_viva < 0.05
  )]
  setcolorder(top_both, c(
    "Exposure", "CpG",
    "Effect_main", "SE_main", "LCI_main", "UCI_main", "P_main", "FDR_main", "Direction_main",
    "Effect_viva", "SE_viva", "LCI_viva", "UCI_viva", "P_viva", "FDR_viva", "Direction_viva",
    "Same_direction", "P_lt_1e5_viva", "FDR_lt_0.05_main", "FDR_lt_0.05_viva"
  ))
  setorder(top_both, P_main)
  top_list[[my_exp]] <- top_both

  ### 7.8  Summary row  ----------------------------------------------------- ###

  top_viva <- res_viva.common[P < 1e-5, CpG]
  summary_list[[my_exp]] <- data.table(
    Exposure         = my_exp,
    N_CpG_main       = nrow(res_main.common),
    N_CpG_viva       = nrow(res_viva.common),
    N_CpG_both       = nrow(res_both.common),
    r_Effect         = r_effect,
    N_top_main       = nrow(top_both),
    N_same_direction = sum(top_both$Same_direction, na.rm = TRUE),
    N_top_retained   = sum(top_both$P_lt_1e5_viva, na.rm = TRUE),
    N_top_viva       = length(top_viva),
    Top_new_viva     = paste(setdiff(top_viva, top_both$CpG), collapse = "; "),
    FDR_CpG_main     = paste(res_main.common[FDR < 0.05, CpG], collapse = "; "),
    FDR_CpG_viva     = paste(res_viva.common[FDR < 0.05, CpG], collapse = "; ")
  )

  rm(res_main, res_viva, res_main.common, res_viva.common, res_main.epic, res_viva.epic,
     res_both.common, res_both.epic)
}

summary_all <- rbindlist(summary_list)
top_all     <- rbindlist(top_list)

## --------------------------------------------------------------------------- ##
## 8.  Save tables                                                             ##
## --------------------------------------------------------------------------- ##

summary_fn <- file.path(out_dir, glue("{prefix}_VivaWhite.compare_{model}_summary.csv"))
top_fn     <- file.path(out_dir, glue("{prefix}_VivaWhite.compare_{model}_TopCpGs.csv"))

fwrite(summary_all, summary_fn)
fwrite(top_all, top_fn)

message("\nGenome-wide concordance and top CpGs, by exposure:")
show_table(summary_all)
message("\nTop CpGs (p < 1e-5 in the main analysis) in both runs:")
show_table(top_all)

## --------------------------------------------------------------------------- ##
## 9.  Forest plots (style of 450K&EPIC_05_model.compare_EWAS.meta.R)          ##
## --------------------------------------------------------------------------- ##

# [NOTE: ggforestplot orders CpGs by first appearance (top to bottom), so the rows are kept in the
#        order of the main-analysis p-values within each exposure.]
plot_data <- rbindlist(list(
  top_all[, .(Exp = Exposure, CpG, beta = Effect_main, se = SE_main, pval = P_main, Analysis = run_labels[["main"]])],
  top_all[, .(Exp = Exposure, CpG, beta = Effect_viva, se = SE_viva, pval = P_viva, Analysis = run_labels[["viva"]])]
))
plot_data[, Analysis := factor(Analysis, levels = run_labels)]
plot_data[, Exposure := factor(exp_labels[Exp], levels = exp_labels[exp_order])]

for (group in c("veggies", "PDIs")) {
  sub_exps <- if (group == "veggies")
    veggie_exps
  else
    pdi_exps
  sub_data <- plot_data[Exp %in% sub_exps]
  plot_fn  <- file.path(out_dir, glue("{prefix}_VivaWhite.compare_{model}.{group}.png"))

  # [NOTE: A plotting error is recorded as a failed check, so that the reconciliation is still written.]
  plot_ok <- tryCatch({
    p <- ggforestplot::forestplot(
      df       = sub_data,
      name     = CpG,
      estimate = beta,
      se       = se,
      pvalue   = pval,
      psignif  = 0.05,
      shape    = Analysis,
      colour   = Analysis,
      xlab     = "Beta and 95% CI",
      logodds  = FALSE,
      title    = glue(
        "CpGs (available on both 450K and EPIC) with p < 1e-5 in {model_label}"
      )
    ) +
      ggforce::facet_col(facets = ~ Exposure,
                         scales = "free_y",
                         space  = "free") +
      scale_colour_manual(values = run_colours) +
      scale_shape_manual(values = c(21, 21)) +
      theme(strip.text = element_text(face = "bold"),
            plot.title = element_text(size = 11))

    ggsave(
      filename = plot_fn,
      plot     = p,
      width    = ifelse(group == "veggies", 8, 14),
      height   = 4 * length(unique(sub_data$Exposure)),
      dpi      = 300
    )
    TRUE
  }, error = function(e) {
    message("  Forest plot FAILED (", group, "): ", conditionMessage(e))
    FALSE
  })

  check_list[[length(check_list) + 1]] <- check_row(
    "Forest plot saved",
    group,
    basename(plot_fn),
    if (plot_ok) "saved" else "error (see log)",
    plot_ok
  )
  if (plot_ok)
    message("-> Forest plot saved: ", model, ".", group)
}

## --------------------------------------------------------------------------- ##
## 10.  Sanity Check                                                           ##
## --------------------------------------------------------------------------- ##

check_all <- rbindlist(check_list)
check_fn  <- file.path(out_dir, glue("VivaWhite.compare_{model}_reconciliation.csv"))
fwrite(check_all, check_fn)

message("\n---------------------------------------------------------------------")
message("Sanity check: reconciliation against the manuscript and between runs")
show_table(check_all)
message("---------------------------------------------------------------------")

n_fail <- sum(check_all$Flag == "FAIL")
if (n_fail > 0)
  stop(n_fail, " check(s) FAILED (see the table above and ", check_fn,
       "); the tables were still written to ", out_dir)

message("All ", nrow(check_all), " checks passed. Outputs written to: ", out_dir)

################################################################################
