dec_for <- function(x, digits = 3) {
  nz <- abs(x[!is.na(x) & x != 0])
  if (length(nz) == 0) return(digits - 1)
  max(digits - 1 - floor(log10(min(nz))), 0)
}

median_ci_str <- function(row, digits = 3) {
  lo <- row[4]
  hi <- row[8]
  medi <- row[6]
  dec <- dec_for(medi, digits)
  c("median" = sprintf("$%.*f$", dec, medi),
    "ci" = sprintf("$(%.*f,\\, %.*f)$", dec, lo, dec, hi))
}

fixed_str <- function(f_row, digits = 3) {
  lo <- unname(f_row$`0.025quant`)
  hi <- unname(f_row$`0.975quant`)
  medi <- unname(f_row$`0.5quant`)

  dec <- dec_for(medi, digits)
  c("median" = sprintf("$%.*f$", dec, medi),
    "ci" = sprintf("$(%.*f,\\, %.*f)$", dec, lo, dec, hi))
}

make_stan_tbl_strs_ars_adult <- function(stats, digs = 3) {

  lst(alpha = median_ci_str(stats["alpha", ], digs),
      beta_bv = median_ci_str(stats["beta_bv", ], digs),
      beta_bv2 = median_ci_str(stats["beta_bv2", ], digs),
      beta_age_q1 = median_ci_str(stats["beta_age_q1", ], digs),
      beta_age_q2 = median_ci_str(stats["beta_age_q2", ], digs),
      beta_f = median_ci_str(stats["beta_f", ], digs),
      sigma_ll = median_ci_str(stats["sigma_ll", ], digs),
      sigma_ye = median_ci_str(stats["sigma_ye", ], digs),
      sigma_id = median_ci_str(stats["sigma_id", ], digs),
      alpha_zi = median_ci_str(stats["alpha_zi", ], digs))
}

make_stan_tbl_strs_surv_adult <- function(stats, digs = 3) {

  lst(alpha = median_ci_str(stats["alpha", ], digs),
      beta_bv = median_ci_str(stats["beta_bv", ], digs),
      beta_bv2 = median_ci_str(stats["beta_bv2", ], digs),
      beta_age_q1 = median_ci_str(stats["beta_age_q1", ], digs),
      beta_age_q2 = median_ci_str(stats["beta_age_q2", ], digs),
      beta_f = median_ci_str(stats["beta_f", ], digs),
      sigma_ll = median_ci_str(stats["sigma_ll", ], digs),
      sigma_ye = median_ci_str(stats["sigma_ye", ], digs),
      sigma_id = median_ci_str(stats["sigma_id", ], digs))
}

make_stan_tbl_strs_n2 <- function(stats, digs = 3) {

  lst(alpha = median_ci_str(stats["alpha", ], digs),
      beta_bv = median_ci_str(stats["beta_bv", ], digs),
      beta_bv2 = median_ci_str(stats["beta_bv2", ], digs),
      beta_hatch_doy = median_ci_str(stats["beta_hatch_doy", ], digs),
      beta_hatch_doy2 = median_ci_str(stats["beta_hatch_doy2", ], digs),
      beta_first_dna_age = median_ci_str(stats["beta_first_dna_age", ], digs),
      beta_f = median_ci_str(stats["beta_f", ], digs),
      sigma_hi = median_ci_str(stats["sigma_hi", ], digs),
      sigma_hy = median_ci_str(stats["sigma_hy", ], digs),
      sigma_clutch = median_ci_str(stats["sigma_clutch", ], digs),
      sigma_dam = median_ci_str(stats["sigma_dam", ], digs),
      sigma_sire = median_ci_str(stats["sigma_sire", ], digs))
}

make_stan_tbl_strs_ars_parent <- function(stats, digs = 3) {

  lst(alpha = median_ci_str(stats["alpha", ], digs),
      beta_bv = median_ci_str(stats["beta_bv", ], digs),
      beta_bv2 = median_ci_str(stats["beta_bv2", ], digs),
      beta_age_q1 = median_ci_str(stats["beta_age_q1", ], digs),
      beta_age_q2 = median_ci_str(stats["beta_age_q2", ], digs),
      beta_f = median_ci_str(stats["beta_f", ], digs),
      sigma_ll = median_ci_str(stats["sigma_ll", ], digs),
      sigma_ye = median_ci_str(stats["sigma_ye", ], digs),
      sigma_id = median_ci_str(stats["sigma_id", ], digs),
      sigma_dam = median_ci_str(stats["sigma_dam", ], digs),
      sigma_sire = median_ci_str(stats["sigma_sire", ], digs),
      alpha_zi = median_ci_str(stats["alpha_zi", ], digs))
}

make_stan_tbl_strs_surv_parent <- function(stats, digs = 3) {

  lst(alpha = median_ci_str(stats["alpha", ], digs),
      beta_bv = median_ci_str(stats["beta_bv", ], digs),
      beta_bv2 = median_ci_str(stats["beta_bv2", ], digs),
      beta_age_q1 = median_ci_str(stats["beta_age_q1", ], digs),
      beta_age_q2 = median_ci_str(stats["beta_age_q2", ], digs),
      beta_f = median_ci_str(stats["beta_f", ], digs),
      sigma_ll = median_ci_str(stats["sigma_ll", ], digs),
      sigma_ye = median_ci_str(stats["sigma_ye", ], digs),
      sigma_id = median_ci_str(stats["sigma_id", ], digs),
      sigma_dam = median_ci_str(stats["sigma_dam", ], digs),
      sigma_sire = median_ci_str(stats["sigma_sire", ], digs))
}

make_stan_tbl_strs_nest <- function(stats, digs = 3) {

  lst(alpha = median_ci_str(stats["alpha", ], digs),
      beta_bv = median_ci_str(stats["beta_bv", ], digs),
      beta_bv2 = median_ci_str(stats["beta_bv2", ], digs),
      beta_hatch_doy = median_ci_str(stats["beta_hatch_doy", ], digs),
      beta_hatch_doy2 = median_ci_str(stats["beta_hatch_doy2", ], digs),
      beta_first_dna_age = median_ci_str(stats["beta_first_dna_age", ], digs),
      beta_f = median_ci_str(stats["beta_f", ], digs),
      sigma_hi = median_ci_str(stats["sigma_hi", ], digs),
      sigma_hy = median_ci_str(stats["sigma_hy", ], digs),
      sigma_clutch = median_ci_str(stats["sigma_clutch", ], digs),
      sigma_dam = median_ci_str(stats["sigma_dam", ], digs),
      sigma_sire = median_ci_str(stats["sigma_sire", ], digs))
}

# ===========================================================================
# ARS / AS table
#   columns: label | ars: F, M | as: F, M
#   models : ars_f, ars_m, as_f, as_m   (make_tbl_strs_gvf_ars / _as)
# ===========================================================================
make_gvf_table_ars_as <- function(path, ars_f, ars_m, as_f, as_m, cc = FALSE) {
  # -------------------------------------------------------------------------
  # 1.  Make sure the directory exists (creates it if needed)
  # -------------------------------------------------------------------------
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)

  # -------------------------------------------------------------------------
  # 2.  What goes into the table
  # -------------------------------------------------------------------------
  models <- list(
    "ars, F" = ars_f,
    "ars, M" = ars_m,
    "as, F"  = as_f,
    "as, M"  = as_m
  )

  # LaTeX label for every parameter defined in make_tbl_strs_gvf_ars/_as()
  param_labels <- c(
    alpha       = "$\\alpha$",                # intercept
    alpha_zi    = "$\\gamma_\\text{0}$",     # zero-inflation intercept
    beta_bv     = "$\\beta_g$",
    beta_bv2    = "$\\beta_{g^2}$",
    beta_age_q1 = "$\\beta_\\text{age,1}$",
    beta_age_q2 = "$\\beta_\\text{age,2}$",
    beta_f      = "$\\beta_{F_\\text{ROH}}$",
    sigma_ll    = "$\\sigma_\\text{island}$",
    sigma_ye    = "$\\sigma_\\text{year}$",
    sigma_id    = "$\\sigma_\\text{ID}$"
  )

  # Row order: intercepts, then effects, then variance components
  param_order <- c(
    "alpha", "alpha_zi",
    "beta_bv", "beta_bv2",
    "beta_age_q1", "beta_age_q2", "beta_f",
    "sigma_ll", "sigma_ye", "sigma_id"
  )

  # Rows = union of the parameters the models define (e.g. alpha_zi is in ars
  # only, so its "as" cells become "-"); anything unexpected is appended so
  # that a new parameter is never silently dropped
  used <- unique(unlist(lapply(models, names)))
  param_order <- c(intersect(param_order, used), setdiff(used, param_order))

  # -------------------------------------------------------------------------
  # 3.  Cells and rows
  # -------------------------------------------------------------------------
  # Two lines per cell: posterior median above, 95% CrI beneath.
  # c("-", "") if the parameter is not part of that model.
  cell2 <- function(strs, param) {
    v <- strs[[param]]
    if (is.null(v)) return(c("-", ""))
    med <- v[["median"]]
    ci  <- v[["ci"]]
    if (is.null(med) || is.null(ci)) return(c("-", ""))
    med <- unname(med)
    ci  <- unname(ci)
    if (is.na(med) || is.na(ci) ||
        grepl("NA|NaN|Inf", med) || grepl("NA|NaN|Inf", ci))
      return(c("-", ""))
    c(med, ci)
  }

  label <- function(param) {
    l <- unname(param_labels[param])
    if (is.na(l)) paste0("\\texttt{", gsub("_", "\\\\_", param), "}") else l
  }

  body_lines <- character(0)
  shade_idx  <- integer(0)
  for (k in seq_along(param_order)) {
    param <- param_order[k]

    cells <- vapply(models, cell2, character(2), param = param)  # 2 x 4
    i0 <- length(body_lines)
    body_lines <- c(body_lines,
                    paste0(label(param), " & ", paste(cells[1, ], collapse = " & "), " \\\\"),
                    paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
    # shade both lines of every other parameter
    if (k %% 2 == 1) shade_idx <- c(shade_idx, i0 + 1:2)
  }
  body_lines[shade_idx] <- paste0("\\rowcolor{LightGray}", body_lines[shade_idx])

  # -------------------------------------------------------------------------
  # 4.  Assemble the table line-by-line
  # -------------------------------------------------------------------------
  tex_lines <- c(
    "\\begin{table*}[!hb]",
    "\\centering",
    "\\begingroup\\scriptsize",
    "\\ra{1.3}",
    "\\begin{tabular}{@{}lcccc@{}}",
    "\\toprule",
    " & \\multicolumn{2}{c}{ARS} & \\multicolumn{2}{c}{AS} \\\\",
    "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
    "Parameter & Female & Male & Female & Male \\\\",
    "\\midrule",
    body_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup",
    paste0("\\caption{Parameter estimates from the GV-F models for ARS and ",
           "AS",
           ifelse(cc, " in the complete-case scenario", ""),
           ". Posterior medians are given above a $95\\%$ CI. All estimates are ",
           "given on the latent scale. $\\alpha$ is the intercept. ",
           "$\\beta_\\bullet$ are fixed effect coefficients back-transformed to ",
           "the original scale of the covariates (before standardizing). ",
           "$\\beta_\\text{age,i}$ is the coefficient for the $i^\\text{th}$ ",
           "polynomial basis for age. $\\sigma_\\bullet$ are posterior ",
           "standard deviations of the random effects.}"),
    "\\label{tab-gvf-ars-as}",
    "\\end{table*}"
  )

  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}


# ===========================================================================
# NS table
#   columns: label | F | M
#   models : ns_f, ns_m   (make_tbl_strs_gvf_n2)
# ===========================================================================
make_gvf_table_ns <- function(path, ns_f, ns_m, cc = FALSE) {
  # -------------------------------------------------------------------------
  # 1.  Make sure the directory exists (creates it if needed)
  # -------------------------------------------------------------------------
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)

  # -------------------------------------------------------------------------
  # 2.  What goes into the table
  # -------------------------------------------------------------------------
  models <- list(
    "F" = ns_f,
    "M" = ns_m
  )

  # LaTeX label for every parameter defined in make_tbl_strs_gvf_n2()
  param_labels <- c(
    alpha              = "$\\alpha$",                # intercept
    alpha_zi           = "$\\gamma_0$",     # zero-inflation intercept
    beta_bv            = "$\\beta_g$",
    beta_bv2           = "$\\beta_{g^2}$",
    beta_hatch_doy     = "$\\beta_\\text{hatch doy}$",
    beta_hatch_doy2    = "$\\beta_{\\text{hatch doy}^2}$",
    beta_first_dna_age = "$\\beta_\\text{1st dna age}$",
    beta_f             = "$\\beta_{f_\\text{ROH}}$",
    sigma_hi           = "$\\sigma_\\text{hatch island}$",
    sigma_hy           = "$\\sigma_\\text{hatch year}$",
    sigma_clutch       = "$\\sigma_\\text{clutch ID}$",
    sigma_dam          = "$\\sigma_\\text{mother}$",
    sigma_sire         = "$\\sigma_\\text{father}$"
  )

  # Row order: intercepts, then effects, then variance components
  param_order <- c(
    "alpha", "alpha_zi",
    "beta_bv", "beta_bv2",
    "beta_hatch_doy", "beta_hatch_doy2", "beta_first_dna_age", "beta_f",
    "sigma_hi", "sigma_hy",
    "sigma_clutch", "sigma_dam", "sigma_sire"
  )

  # Rows = union of the parameters the two models define; anything unexpected
  # is appended so that a new parameter is never silently dropped
  used <- unique(unlist(lapply(models, names)))
  param_order <- c(intersect(param_order, used), setdiff(used, param_order))

  # -------------------------------------------------------------------------
  # 3.  Cells and rows
  # -------------------------------------------------------------------------
  # Two lines per cell: posterior median above, 95% CrI beneath.
  # c("-", "") if the parameter is not part of that model.
  cell2 <- function(strs, param) {
    v <- strs[[param]]
    if (is.null(v)) return(c("-", ""))
    med <- v[["median"]]
    ci  <- v[["ci"]]
    if (is.null(med) || is.null(ci)) return(c("-", ""))
    med <- unname(med)
    ci  <- unname(ci)
    if (is.na(med) || is.na(ci) ||
        grepl("NA|NaN|Inf", med) || grepl("NA|NaN|Inf", ci))
      return(c("-", ""))
    c(med, ci)
  }

  label <- function(param) {
    l <- unname(param_labels[param])
    if (is.na(l)) paste0("\\texttt{", gsub("_", "\\\\_", param), "}") else l
  }

  body_lines <- character(0)
  shade_idx  <- integer(0)
  for (k in seq_along(param_order)) {
    param <- param_order[k]

    cells <- vapply(models, cell2, character(2), param = param)  # 2 x 2
    i0 <- length(body_lines)
    body_lines <- c(body_lines,
                    paste0(label(param), " & ", paste(cells[1, ], collapse = " & "), " \\\\"),
                    paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
    # shade both lines of every other parameter
    if (k %% 2 == 1) shade_idx <- c(shade_idx, i0 + 1:2)
  }
  body_lines[shade_idx] <- paste0("\\rowcolor{LightGray}", body_lines[shade_idx])

  # -------------------------------------------------------------------------
  # 4.  Assemble the table line-by-line
  # -------------------------------------------------------------------------
  tex_lines <- c(
    "\\begin{table*}[!hb]",
    "\\centering",
    "\\begingroup\\scriptsize",
    "\\ra{1.3}",
    "\\begin{tabular}{@{}lcc@{}}",
    "\\toprule",
    "Parameter & Female & Male \\\\",
    "\\midrule",
    body_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup",
    paste0("\\caption{Parameter estimates from the GV-F models for NS",
           ifelse(cc, " in the complete-case scenario.", ""),
           ". ",
           "Posterior medians are given above a $95\\%$ CI. All estimates are ",
           "given on the latent scale. $\\alpha$ is the intercept. ",
           "$\\beta_\\bullet$ are fixed effect coefficients back-transformed to ",
           "the original scale of the covariates (before standardizing). $\\sigma_\\bullet$ are posterior ",
           "standard deviations of the random effects.}"),
    "\\label{tab-gvf-ns}",
    "\\end{table*}"
  )

  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}

med_ci_str_df <- function(vec, digits = 3) {
  lo <- vec[1]
  medi <- vec[2]
  hi <- vec[3]
  dec <- dec_for(medi, digits)
  c("median" = sprintf("$%.*f$", dec, medi),
    "ci" = sprintf("$(%.*f,\\, %.*f)$", dec, lo, dec, hi))
}

make_dirfit_tbl_strs_ars <- function(samps, digs = 3) {

  stats <- lapply(samps, function(x) quantile(x, probs = c(0.025, 0.5, 0.975)))

  lst(
    alpha = med_ci_str_df(stats[["alpha_std"]], digs),
    beta_co_count_sire = med_ci_str_df(stats[["beta_co_count_sire_std"]], digs),
    beta_co_count_sire2 = med_ci_str_df(stats[["beta_co_count_sire2_std"]], digs),
    beta_co_count_dam = med_ci_str_df(stats[["beta_co_count_dam_std"]], digs),
    beta_co_count_dam2 = med_ci_str_df(stats[["beta_co_count_dam2_std"]], digs),
    beta_age_q1 = med_ci_str_df(stats[["beta_age_q1_std"]], digs),
    beta_age_q2 = med_ci_str_df(stats[["beta_age_q2_std"]], digs),
    beta_f = med_ci_str_df(stats[["beta_f_std"]], digs),
    alpha_zi_smooth = med_ci_str_df(stats[["alpha_zi_smooth"]], digs),
    sigma_y = med_ci_str_df(stats[["sigma_y"]], digs),
    sigma_ll = med_ci_str_df(stats[["sigma_ll"]], digs),
    sigma_ringnr = med_ci_str_df(stats[["sigma_ringnr"]], digs),
    sigma_sire = med_ci_str_df(stats[["sigma_sire"]], digs),
    sigma_dam = med_ci_str_df(stats[["sigma_dam"]], digs))
}

make_dirfit_tbl_strs_as <- function(samps, digs = 3) {

  stats <- lapply(samps, function(x) quantile(x, probs = c(0.025, 0.5, 0.975)))

  lst(
    alpha = med_ci_str_df(stats[["alpha_std"]], digs),
    beta_co_count_sire = med_ci_str_df(stats[["beta_co_count_sire_std"]], digs),
    beta_co_count_sire2 = med_ci_str_df(stats[["beta_co_count_sire2_std"]], digs),
    beta_co_count_dam = med_ci_str_df(stats[["beta_co_count_dam_std"]], digs),
    beta_co_count_dam2 = med_ci_str_df(stats[["beta_co_count_dam2_std"]], digs),
    beta_age_q1 = med_ci_str_df(stats[["beta_age_q1_std"]], digs),
    beta_age_q2 = med_ci_str_df(stats[["beta_age_q2_std"]], digs),
    beta_f = med_ci_str_df(stats[["beta_f_std"]], digs),
    sigma_y = med_ci_str_df(stats[["sigma_y"]], digs),
    sigma_ll = med_ci_str_df(stats[["sigma_ll"]], digs),
    sigma_ringnr = med_ci_str_df(stats[["sigma_ringnr"]], digs),
    sigma_sire = med_ci_str_df(stats[["sigma_sire"]], digs),
    sigma_dam = med_ci_str_df(stats[["sigma_dam"]], digs))
}

make_dirfit_tbl_strs_ns <- function(samps, digs = 3) {

  stats <- lapply(samps, function(x) quantile(x, probs = c(0.025, 0.5, 0.975)))

  lst(
    alpha = med_ci_str_df(stats[["alpha_std"]], digs),
    beta_co_count_sire = med_ci_str_df(stats[["beta_co_count_sire_std"]], digs),
    beta_co_count_sire2 = med_ci_str_df(stats[["beta_co_count_sire2_std"]], digs),
    beta_co_count_dam = med_ci_str_df(stats[["beta_co_count_dam_std"]], digs),
    beta_co_count_dam2 = med_ci_str_df(stats[["beta_co_count_dam2_std"]], digs),
    beta_f = med_ci_str_df(stats[["beta_f_std"]], digs),
    beta_hatch_doy = med_ci_str_df(stats[["beta_hatch_doy_std"]], digs),
    beta_hatch_doy2 = med_ci_str_df(stats[["beta_hatch_doy2_std"]], digs),
    beta_first_dna_age = med_ci_str_df(stats[["beta_first_dna_age_std"]], digs),
    sigma_hy = med_ci_str_df(stats[["sigma_hy"]], digs),
    sigma_hi = med_ci_str_df(stats[["sigma_hi"]], digs),
    sigma_clutch_ID = med_ci_str_df(stats[["sigma_clutch_ID"]], digs),
    sigma_sire = med_ci_str_df(stats[["sigma_sire"]], digs),
    sigma_dam = med_ci_str_df(stats[["sigma_dam"]], digs))
}

make_dirfit_parsum_tbl_strs_ars <- function(samps, digs = 3) {

  stats <- lapply(samps, function(x) quantile(x, probs = c(0.025, 0.5, 0.975)))

  lst(
    alpha = med_ci_str_df(stats[["alpha_std"]], digs),
    beta_co_count_parsum = med_ci_str_df(stats[["beta_co_count_parsum_std"]], digs),
    beta_co_count_parsum2 = med_ci_str_df(stats[["beta_co_count_parsum2_std"]], digs),
    beta_age_q1 = med_ci_str_df(stats[["beta_age_q1_std"]], digs),
    beta_age_q2 = med_ci_str_df(stats[["beta_age_q2_std"]], digs),
    beta_f = med_ci_str_df(stats[["beta_f_std"]], digs),
    alpha_zi_smooth = med_ci_str_df(stats[["alpha_zi_smooth"]], digs),
    sigma_y = med_ci_str_df(stats[["sigma_y"]], digs),
    sigma_ll = med_ci_str_df(stats[["sigma_ll"]], digs),
    sigma_ringnr = med_ci_str_df(stats[["sigma_ringnr"]], digs),
    sigma_sire = med_ci_str_df(stats[["sigma_sire"]], digs),
    sigma_dam = med_ci_str_df(stats[["sigma_dam"]], digs))
}

make_dirfit_parsum_tbl_strs_as <- function(samps, digs = 3) {

  stats <- lapply(samps, function(x) quantile(x, probs = c(0.025, 0.5, 0.975)))

  lst(
    alpha = med_ci_str_df(stats[["alpha_std"]], digs),
    beta_co_count_parsum = med_ci_str_df(stats[["beta_co_count_parsum_std"]], digs),
    beta_co_count_parsum2 = med_ci_str_df(stats[["beta_co_count_parsum2_std"]], digs),
    beta_age_q1 = med_ci_str_df(stats[["beta_age_q1_std"]], digs),
    beta_age_q2 = med_ci_str_df(stats[["beta_age_q2_std"]], digs),
    beta_f = med_ci_str_df(stats[["beta_f_std"]], digs),
    sigma_y = med_ci_str_df(stats[["sigma_y"]], digs),
    sigma_ll = med_ci_str_df(stats[["sigma_ll"]], digs),
    sigma_ringnr = med_ci_str_df(stats[["sigma_ringnr"]], digs),
    sigma_sire = med_ci_str_df(stats[["sigma_sire"]], digs),
    sigma_dam = med_ci_str_df(stats[["sigma_dam"]], digs))
}

make_dirfit_parsum_tbl_strs_ns <- function(samps, digs = 3) {

  stats <- lapply(samps, function(x) quantile(x, probs = c(0.025, 0.5, 0.975)))

  lst(
    alpha = med_ci_str_df(stats[["alpha_std"]], digs),
    beta_co_count_parsum = med_ci_str_df(stats[["beta_co_count_parsum_std"]], digs),
    beta_co_count_parsum2 = med_ci_str_df(stats[["beta_co_count_parsum2_std"]], digs),
    beta_f = med_ci_str_df(stats[["beta_f_std"]], digs),
    beta_hatch_doy = med_ci_str_df(stats[["beta_hatch_doy_std"]], digs),
    beta_hatch_doy2 = med_ci_str_df(stats[["beta_hatch_doy2_std"]], digs),
    beta_first_dna_age = med_ci_str_df(stats[["beta_first_dna_age_std"]], digs),
    sigma_hy = med_ci_str_df(stats[["sigma_hy"]], digs),
    sigma_hi = med_ci_str_df(stats[["sigma_hi"]], digs),
    sigma_clutch_ID = med_ci_str_df(stats[["sigma_clutch_ID"]], digs),
    sigma_sire = med_ci_str_df(stats[["sigma_sire"]], digs),
    sigma_dam = med_ci_str_df(stats[["sigma_dam"]], digs))
}

# ===========================================================================
# DirFit ARS / AS table
#   columns: label | ARS: Female, Male | AS: Female, Male
#   models : ars_f, ars_m, as_f, as_m
#            = make_dirfit_tbl_strs_ars() / make_dirfit_tbl_strs_as()
# ===========================================================================
make_dirfit_table_ars_as <- function(path, ars_f, ars_m, as_f, as_m) {
  # -------------------------------------------------------------------------
  # 1.  Make sure the directory exists (creates it if needed)
  # -------------------------------------------------------------------------
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  # -------------------------------------------------------------------------
  # 2.  What goes into the table
  # -------------------------------------------------------------------------
  models <- list(
    "ARS, F" = ars_f,
    "ARS, M" = ars_m,
    "AS, F"  = as_f,
    "AS, M"  = as_m
  )
  # LaTeX label for every parameter defined in make_dirfit_tbl_strs_ars/_as()
  param_labels <- c(
    alpha               = "$\\alpha$",                # intercept
    alpha_zi_smooth     = "$\\gamma_0$",              # zero-inflation intercept
    beta_co_count_sire  = "$\\beta_\\text{sire ACC}$",
    beta_co_count_sire2 = "$\\beta_{\\text{sire ACC}^2}$",
    beta_co_count_dam   = "$\\beta_\\text{dam ACC}$",
    beta_co_count_dam2  = "$\\beta_{\\text{dam ACC}^2}$",
    beta_age_q1         = "$\\beta_\\text{age,1}$",
    beta_age_q2         = "$\\beta_\\text{age,2}$",
    beta_f              = "$\\beta_{F_\\text{ROH}}$",
    sigma_y             = "$\\sigma_\\text{year}$",
    sigma_ll            = "$\\sigma_\\text{island}$",
    sigma_ringnr        = "$\\sigma_\\text{ID}$",
    sigma_sire          = "$\\sigma_\\text{father}$",
    sigma_dam           = "$\\sigma_\\text{mother}$"
  )
  # Row order: intercepts, then effects, then variance components
  param_order <- c(
    "alpha", "alpha_zi_smooth",
    "beta_co_count_sire", "beta_co_count_sire2",
    "beta_co_count_dam", "beta_co_count_dam2",
    "beta_age_q1", "beta_age_q2", "beta_f",
    "sigma_y", "sigma_ll", "sigma_ringnr", "sigma_sire", "sigma_dam"
  )
  # Rows = union of the parameters the models define (alpha_zi_smooth is in
  # ARS only, so its AS cells become "-"); anything unexpected is appended so
  # that a new parameter is never silently dropped
  used <- unique(unlist(lapply(models, names)))
  param_order <- c(intersect(param_order, used), setdiff(used, param_order))
  # -------------------------------------------------------------------------
  # 3.  Cells and rows
  # -------------------------------------------------------------------------
  # Two lines per cell: posterior median above, 95% CrI beneath.
  # c("-", "") if the parameter is not part of that model.
  cell2 <- function(strs, param) {
    v <- strs[[param]]
    if (is.null(v)) return(c("-", ""))
    med <- v[["median"]]
    ci  <- v[["ci"]]
    if (is.null(med) || is.null(ci)) return(c("-", ""))
    med <- unname(med)
    ci  <- unname(ci)
    if (is.na(med) || is.na(ci) ||
        grepl("NA|NaN|Inf", med) || grepl("NA|NaN|Inf", ci))
      return(c("-", ""))
    c(med, ci)
  }
  label <- function(param) {
    l <- unname(param_labels[param])
    if (is.na(l)) paste0("\\texttt{", gsub("_", "\\\\_", param), "}") else l
  }
  body_lines <- character(0)
  shade_idx  <- integer(0)
  for (k in seq_along(param_order)) {
    param <- param_order[k]
    cells <- vapply(models, cell2, character(2), param = param)  # 2 x 4
    i0 <- length(body_lines)
    body_lines <- c(body_lines,
                    paste0(label(param), " & ", paste(cells[1, ], collapse = " & "), " \\\\"),
                    paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
    # shade both lines of every other parameter
    if (k %% 2 == 1) shade_idx <- c(shade_idx, i0 + 1:2)
  }
  body_lines[shade_idx] <- paste0("\\rowcolor{LightGray}", body_lines[shade_idx])
  # -------------------------------------------------------------------------
  # 4.  Assemble the table line-by-line
  # -------------------------------------------------------------------------
  tex_lines <- c(
    "\\begin{table*}[!hb]",
    "\\centering",
    "\\begingroup\\scriptsize",
    "\\ra{1.3}",
    "\\begin{tabular}{@{}lcccc@{}}",
    "\\toprule",
    " & \\multicolumn{2}{c}{ARS} & \\multicolumn{2}{c}{AS} \\\\",
    "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
    "Parameter & Female & Male & Female & Male \\\\",
    "\\midrule",
    body_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup",
    paste0("\\caption{Parameter estimates from the MP models for ARS and ",
           "AS. Posterior medians are given above a $95\\%$ CI. All estimates are ",
           "given on the latent scale. $\\alpha$ is the intercept. ",
           "$\\beta_\\bullet$ are fixed effect coefficients for the ",
           "standardized versions of the covariates. $\\beta_\\text{age,i}$ is the coefficient for the $i^\\text{th}$ ",
           "polynomial basis for age. $\\sigma_\\bullet$ are posterior ",
           "standard deviations of the random effects.}"),
    "\\label{tab-dirfit-ars-as}",
    "\\end{table*}"
  )
  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}

# ===========================================================================
# DirFit NS table
#   columns: label | Female | Male
#   models : ns_f, ns_m = make_dirfit_tbl_strs_ns()
# ===========================================================================
make_dirfit_table_ns <- function(path, ns_f, ns_m) {
  # -------------------------------------------------------------------------
  # 1.  Make sure the directory exists (creates it if needed)
  # -------------------------------------------------------------------------
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  # -------------------------------------------------------------------------
  # 2.  What goes into the table
  # -------------------------------------------------------------------------
  models <- list(
    "F" = ns_f,
    "M" = ns_m
  )
  # LaTeX label for every parameter defined in make_dirfit_tbl_strs_ns()
  param_labels <- c(
    alpha               = "$\\alpha$",                # intercept
    beta_co_count_sire  = "$\\beta_\\text{sire ACC}$",
    beta_co_count_sire2 = "$\\beta_{\\text{sire ACC}^2}$",
    beta_co_count_dam   = "$\\beta_\\text{dam ACC}$",
    beta_co_count_dam2  = "$\\beta_{\\text{dam ACC}^2}$",
    beta_f              = "$\\beta_{F_\\text{ROH}}$",
    beta_hatch_doy      = "$\\beta_\\text{hatch doy}$",
    beta_hatch_doy2     = "$\\beta_{\\text{hatch doy}^2}$",
    beta_first_dna_age  = "$\\beta_\\text{1st dna age}$",
    sigma_hy            = "$\\sigma_\\text{hatch year}$",
    sigma_hi            = "$\\sigma_\\text{hatch island}$",
    sigma_clutch_ID     = "$\\sigma_\\text{clutch ID}$",
    sigma_sire          = "$\\sigma_\\text{father}$",
    sigma_dam           = "$\\sigma_\\text{mother}$"
  )
  # Row order: intercepts, then effects, then variance components
  param_order <- c(
    "alpha",
    "beta_co_count_sire", "beta_co_count_sire2",
    "beta_co_count_dam", "beta_co_count_dam2",
    "beta_hatch_doy", "beta_hatch_doy2", "beta_first_dna_age", "beta_f",
    "sigma_hy", "sigma_hi", "sigma_clutch_ID", "sigma_sire", "sigma_dam"
  )
  # Rows = union of the parameters the two models define; anything unexpected
  # is appended so that a new parameter is never silently dropped
  used <- unique(unlist(lapply(models, names)))
  param_order <- c(intersect(param_order, used), setdiff(used, param_order))
  # -------------------------------------------------------------------------
  # 3.  Cells and rows
  # -------------------------------------------------------------------------
  # Two lines per cell: posterior median above, 95% CrI beneath.
  # c("-", "") if the parameter is not part of that model.
  cell2 <- function(strs, param) {
    v <- strs[[param]]
    if (is.null(v)) return(c("-", ""))
    med <- v[["median"]]
    ci  <- v[["ci"]]
    if (is.null(med) || is.null(ci)) return(c("-", ""))
    med <- unname(med)
    ci  <- unname(ci)
    if (is.na(med) || is.na(ci) ||
        grepl("NA|NaN|Inf", med) || grepl("NA|NaN|Inf", ci))
      return(c("-", ""))
    c(med, ci)
  }
  label <- function(param) {
    l <- unname(param_labels[param])
    if (is.na(l)) paste0("\\texttt{", gsub("_", "\\\\_", param), "}") else l
  }
  body_lines <- character(0)
  shade_idx  <- integer(0)
  for (k in seq_along(param_order)) {
    param <- param_order[k]
    cells <- vapply(models, cell2, character(2), param = param)  # 2 x 2
    i0 <- length(body_lines)
    body_lines <- c(body_lines,
                    paste0(label(param), " & ", paste(cells[1, ], collapse = " & "), " \\\\"),
                    paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
    # shade both lines of every other parameter
    if (k %% 2 == 1) shade_idx <- c(shade_idx, i0 + 1:2)
  }
  body_lines[shade_idx] <- paste0("\\rowcolor{LightGray}", body_lines[shade_idx])
  # -------------------------------------------------------------------------
  # 4.  Assemble the table line-by-line
  # -------------------------------------------------------------------------
  tex_lines <- c(
    "\\begin{table*}[!hb]",
    "\\centering",
    "\\begingroup\\scriptsize",
    "\\ra{1.3}",
    "\\begin{tabular}{@{}lcc@{}}",
    "\\toprule",
    "Parameter & Female & Male \\\\",
    "\\midrule",
    body_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup",
    paste0("\\caption{Parameter estimates from the MP models for NS. ",
           "Posterior medians are given above a $95\\%$ CI. All estimates are ",
           "given on the latent scale. $\\alpha$ is the intercept. ",
           "$\\beta_\\bullet$ are fixed effect coefficients for the ",
           "standardized versions of the covariates. $\\sigma_\\bullet$ are posterior ",
           "standard deviations of the random effects.}"),
    "\\label{tab-dirfit-ns}",
    "\\end{table*}"
  )
  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}

# ===========================================================================
# DirFit parsum ARS / AS table
#   columns: label | ARS: Female, Male | AS: Female, Male
#   models : ars_f, ars_m, as_f, as_m
#            = make_dirfit_parsum_tbl_strs_ars() / _as()
# ===========================================================================
make_dirfit_parsum_table_ars_as <- function(path, ars_f, ars_m, as_f, as_m) {
  # -------------------------------------------------------------------------
  # 1.  Make sure the directory exists (creates it if needed)
  # -------------------------------------------------------------------------
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  # -------------------------------------------------------------------------
  # 2.  What goes into the table
  # -------------------------------------------------------------------------
  models <- list(
    "ARS, F" = ars_f,
    "ARS, M" = ars_m,
    "AS, F"  = as_f,
    "AS, M"  = as_m
  )
  # LaTeX label for every parameter defined in the parsum helpers
  param_labels <- c(
    alpha                 = "$\\alpha$",                # intercept
    alpha_zi_smooth       = "$\\gamma_0$",              # zero-inflation intercept
    beta_co_count_parsum  = "$\\beta_\\text{parental ACC}$",
    beta_co_count_parsum2 = "$\\beta_{\\text{parental ACC}^2}$",
    beta_age_q1           = "$\\beta_\\text{age,1}$",
    beta_age_q2           = "$\\beta_\\text{age,2}$",
    beta_f                = "$\\beta_{F_\\text{ROH}}$",
    sigma_y               = "$\\sigma_\\text{year}$",
    sigma_ll              = "$\\sigma_\\text{island}$",
    sigma_ringnr          = "$\\sigma_\\text{ID}$",
    sigma_sire            = "$\\sigma_\\text{father}$",
    sigma_dam             = "$\\sigma_\\text{mother}$"
  )
  # Row order: intercepts, then effects, then variance components
  param_order <- c(
    "alpha", "alpha_zi_smooth",
    "beta_co_count_parsum", "beta_co_count_parsum2",
    "beta_age_q1", "beta_age_q2", "beta_f",
    "sigma_y", "sigma_ll", "sigma_ringnr", "sigma_sire", "sigma_dam"
  )
  # Rows = union of the parameters the models define (alpha_zi_smooth is in
  # ARS only, so its AS cells become "-"); anything unexpected is appended so
  # that a new parameter is never silently dropped
  used <- unique(unlist(lapply(models, names)))
  param_order <- c(intersect(param_order, used), setdiff(used, param_order))
  # -------------------------------------------------------------------------
  # 3.  Cells and rows
  # -------------------------------------------------------------------------
  # Two lines per cell: posterior median above, 95% CrI beneath.
  # c("-", "") if the parameter is not part of that model.
  cell2 <- function(strs, param) {
    v <- strs[[param]]
    if (is.null(v)) return(c("-", ""))
    med <- v[["median"]]
    ci  <- v[["ci"]]
    if (is.null(med) || is.null(ci)) return(c("-", ""))
    med <- unname(med)
    ci  <- unname(ci)
    if (is.na(med) || is.na(ci) ||
        grepl("NA|NaN|Inf", med) || grepl("NA|NaN|Inf", ci))
      return(c("-", ""))
    c(med, ci)
  }
  label <- function(param) {
    l <- unname(param_labels[param])
    if (is.na(l)) paste0("\\texttt{", gsub("_", "\\\\_", param), "}") else l
  }
  body_lines <- character(0)
  shade_idx  <- integer(0)
  for (k in seq_along(param_order)) {
    param <- param_order[k]
    cells <- vapply(models, cell2, character(2), param = param)  # 2 x 4
    i0 <- length(body_lines)
    body_lines <- c(body_lines,
                    paste0(label(param), " & ", paste(cells[1, ], collapse = " & "), " \\\\"),
                    paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
    # shade both lines of every other parameter
    if (k %% 2 == 1) shade_idx <- c(shade_idx, i0 + 1:2)
  }
  body_lines[shade_idx] <- paste0("\\rowcolor{LightGray}", body_lines[shade_idx])
  # -------------------------------------------------------------------------
  # 4.  Assemble the table line-by-line
  # -------------------------------------------------------------------------
  tex_lines <- c(
    "\\begin{table*}[!hb]",
    "\\centering",
    "\\begingroup\\scriptsize",
    "\\ra{1.3}",
    "\\begin{tabular}{@{}lcccc@{}}",
    "\\toprule",
    " & \\multicolumn{2}{c}{ARS} & \\multicolumn{2}{c}{AS} \\\\",
    "\\cmidrule(lr){2-3} \\cmidrule(lr){4-5}",
    "Parameter & Female & Male & Female & Male \\\\",
    "\\midrule",
    body_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup",
    paste0("\\caption{Parameter estimates from the PS models for ARS and AS. ",
           "Posterior medians are given above a ",
           "$95\\%$ CI. All estimates are given on the latent scale. ",
           "$\\alpha$ is the intercept. ",
           "$\\beta_\\bullet$ are fixed effect coefficients for the ",
           "standardized versions of the covariates. $\\beta_\\text{age,i}$ is the coefficient for the $i^\\text{th}$ ",
           "polynomial basis for age. $\\sigma_\\bullet$ are posterior ",
           "standard deviations of the random effects.}"),
    "\\label{tab-dirfit-parsum-ars-as}",
    "\\end{table*}"
  )
  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}


# ===========================================================================
# DirFit parsum NS table
#   columns: label | Female | Male
#   models : ns_f, ns_m = make_dirfit_parsum_tbl_strs_ns()
# ===========================================================================
make_dirfit_parsum_table_ns <- function(path, ns_f, ns_m) {
  # -------------------------------------------------------------------------
  # 1.  Make sure the directory exists (creates it if needed)
  # -------------------------------------------------------------------------
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  # -------------------------------------------------------------------------
  # 2.  What goes into the table
  # -------------------------------------------------------------------------
  models <- list(
    "F" = ns_f,
    "M" = ns_m
  )
  # LaTeX label for every parameter defined in make_dirfit_parsum_tbl_strs_ns()
  param_labels <- c(
    alpha                 = "$\\alpha$",                # intercept
    beta_co_count_parsum  = "$\\beta_\\text{parental ACC}$",
    beta_co_count_parsum2 = "$\\beta_{\\text{parental ACC}^2}$",
    beta_f                = "$\\beta_{F_\\text{ROH}}$",
    beta_hatch_doy        = "$\\beta_\\text{hatch doy}$",
    beta_hatch_doy2       = "$\\beta_{\\text{hatch doy}^2}$",
    beta_first_dna_age    = "$\\beta_\\text{1st dna age}$",
    sigma_hy              = "$\\sigma_\\text{hatch year}$",
    sigma_hi              = "$\\sigma_\\text{hatch island}$",
    sigma_clutch_ID       = "$\\sigma_\\text{clutch ID}$",
    sigma_sire            = "$\\sigma_\\text{father}$",
    sigma_dam             = "$\\sigma_\\text{mother}$"
  )
  # Row order: intercepts, then effects, then variance components
  param_order <- c(
    "alpha",
    "beta_co_count_parsum", "beta_co_count_parsum2",
    "beta_hatch_doy", "beta_hatch_doy2", "beta_first_dna_age", "beta_f",
    "sigma_hy", "sigma_hi", "sigma_clutch_ID", "sigma_sire", "sigma_dam"
  )
  # Rows = union of the parameters the two models define; anything unexpected
  # is appended so that a new parameter is never silently dropped
  used <- unique(unlist(lapply(models, names)))
  param_order <- c(intersect(param_order, used), setdiff(used, param_order))
  # -------------------------------------------------------------------------
  # 3.  Cells and rows
  # -------------------------------------------------------------------------
  # Two lines per cell: posterior median above, 95% CrI beneath.
  # c("-", "") if the parameter is not part of that model.
  cell2 <- function(strs, param) {
    v <- strs[[param]]
    if (is.null(v)) return(c("-", ""))
    med <- v[["median"]]
    ci  <- v[["ci"]]
    if (is.null(med) || is.null(ci)) return(c("-", ""))
    med <- unname(med)
    ci  <- unname(ci)
    if (is.na(med) || is.na(ci) ||
        grepl("NA|NaN|Inf", med) || grepl("NA|NaN|Inf", ci))
      return(c("-", ""))
    c(med, ci)
  }
  label <- function(param) {
    l <- unname(param_labels[param])
    if (is.na(l)) paste0("\\texttt{", gsub("_", "\\\\_", param), "}") else l
  }
  body_lines <- character(0)
  shade_idx  <- integer(0)
  for (k in seq_along(param_order)) {
    param <- param_order[k]
    cells <- vapply(models, cell2, character(2), param = param)  # 2 x 2
    i0 <- length(body_lines)
    body_lines <- c(body_lines,
                    paste0(label(param), " & ", paste(cells[1, ], collapse = " & "), " \\\\"),
                    paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
    # shade both lines of every other parameter
    if (k %% 2 == 1) shade_idx <- c(shade_idx, i0 + 1:2)
  }
  body_lines[shade_idx] <- paste0("\\rowcolor{LightGray}", body_lines[shade_idx])
  # -------------------------------------------------------------------------
  # 4.  Assemble the table line-by-line
  # -------------------------------------------------------------------------
  tex_lines <- c(
    "\\begin{table*}[!hb]",
    "\\centering",
    "\\begingroup\\scriptsize",
    "\\ra{1.3}",
    "\\begin{tabular}{@{}lcc@{}}",
    "\\toprule",
    "Parameter & Female & Male \\\\",
    "\\midrule",
    body_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup",
    paste0("\\caption{Parameter estimates from the PS models for NS. ",
           "Posterior medians are given above a ",
           "$95\\%$ CI. All estimates are given on the latent scale. ",
           "$\\alpha$ is the intercept. ",
           "$\\beta_\\bullet$ are fixed effect coefficients for the ",
           "standardized versions of the covariates. $\\sigma_\\bullet$ are posterior ",
           "standard deviations of the random effects.}"),
    "\\label{tab-dirfit-parsum-ns}",
    "\\end{table*}"
  )
  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}

# ---------------------------------------------------------------------------
# INLA helpers
# ---------------------------------------------------------------------------
inla_posterior_variances <- function(prec_marginal) {
  sigma_marg <- inla.tmarginal(function(x) 1 / x, prec_marginal)
  inla.zmarginal(sigma_marg, silent = TRUE)
}

# inla.zmarginal() output -> c(median, ci) LaTeX strings
hyp_str <- function(h, digs = 3) {
  lo   <- h[["quant0.025"]]
  medi <- h[["quant0.5"]]
  hi   <- h[["quant0.975"]]
  if (is.null(lo) || is.null(medi) || is.null(hi))
    return(c(median = "-", ci = ""))
  dec <- dec_for(medi, digs)
  c("median" = sprintf("$%.*f$", dec, medi),
    "ci"     = sprintf("$(%.*f,\\, %.*f)$", dec, lo, dec, hi))
}

# raw INLA names -> canonical parameter keys (edit here, not in the table)
inla_fixed_key <- function(nm) {
  nm <- trimws(nm)
  switch(nm,
         "(Intercept)"           = "alpha",
         "total_coverage_scaled" = "beta_cov",
         "froh"                  = "beta_f",
         paste0("fixed_", gsub("[^A-Za-z0-9]+", "_", nm)))
}

inla_hyp_key <- function(nm) {
  is_prec <- grepl("^Precision for ", nm)
  bare <- trimws(sub("^Precision for ", "", nm))
  key <- switch(bare,
                "the Gaussian observations" = "sigma_resid",
                "hatch_year"                = "sigma_hy",
                "first_locality"            = "sigma_hl",
                "id1"                       = "sigma_id1",
                "id2"                       = "sigma_id2",
                NA_character_)
  if (!is.na(key)) return(key)
  paste0(if (is_prec) "sigma_" else "hyp_", gsub("[^A-Za-z0-9]+", "_", bare))
}

# INLA model -> list(<param> = c(median, ci)) in the same shape as
# make_tbl_strs_gvf_*(), so the table code below is the same
make_gp_tbl_strs <- function(model, digs = 3) {
  fixed <- model$summary.fixed[, c("0.025quant", "0.5quant", "0.975quant"),
                               drop = FALSE]
  hyp <- lapply(model$marginals.hyperpar, FUN = inla_posterior_variances)

  out <- list()
  for (nm in rownames(fixed))
    out[[inla_fixed_key(nm)]] <- fixed_str(fixed[nm, , drop = FALSE], digs)
  for (nm in names(hyp))
    out[[inla_hyp_key(nm)]] <- hyp_str(hyp[[nm]], digs)
  out
}

make_gp_table <- function(path, f = NULL, m = NULL, digs = 3) {
  # -------------------------------------------------------------------------
  # 1.  Make sure the directory exists (creates it if needed)
  # -------------------------------------------------------------------------
  dir <- dirname(path)
  if (!dir.exists(dir)) dir.create(dir, recursive = TRUE)
  # -------------------------------------------------------------------------
  # 2.  What goes into the table
  # -------------------------------------------------------------------------
  models <- list()
  if (!is.null(f)) models[["Female"]] <- make_gp_tbl_strs(f, digs)
  if (!is.null(m)) models[["Male"]]   <- make_gp_tbl_strs(m, digs)
  if (length(models) == 0) stop("supply at least one of `f` or `m`")
  param_labels <- c(
    alpha         = "$\\mu$",                # intercept
    beta_cov      = "$\\beta_\\text{coverage}$",
    beta_f        = "$\\beta_{f}$",
    sigma_resid   = "$\\sigma^2_\\varepsilon$",
    sigma_hy      = "$\\sigma^2_\\text{hy}$",
    sigma_hl      = "$\\sigma^2_\\text{hi}$",
    sigma_id1     = "$\\sigma^2_\\text{G}$",
    sigma_id2     = "$\\sigma^2_\\text{id}$"
  )
  # Row order: intercepts, then effects, then variance components
  param_order <- c(
    "alpha", "beta_cov", "beta_f",
    "sigma_resid", "sigma_hy", "sigma_hl", "sigma_id1", "sigma_id2"
  )
  # Rows = union of the parameters the models contain; anything unexpected is
  # appended so that a new parameter is never silently dropped
  used <- unique(unlist(lapply(models, names)))
  param_order <- c(intersect(param_order, used), setdiff(used, param_order))
  # -------------------------------------------------------------------------
  # 3.  Cells and rows
  # -------------------------------------------------------------------------
  # Two lines per cell: posterior median above, 95% CrI beneath.
  # c("-", "") if the parameter is not part of that model.
  cell2 <- function(strs, param) {
    v <- strs[[param]]
    if (is.null(v)) return(c("-", ""))
    med <- v[["median"]]
    ci  <- v[["ci"]]
    if (is.null(med) || is.null(ci)) return(c("-", ""))
    med <- unname(med)
    ci  <- unname(ci)
    if (is.na(med) || is.na(ci) ||
        grepl("NA|NaN|Inf", med) || grepl("NA|NaN|Inf", ci))
      return(c("-", ""))
    c(med, ci)
  }
  label_fun <- function(param) {
    l <- unname(param_labels[param])
    if (is.na(l)) paste0("\\texttt{", gsub("_", "\\\\_", param), "}") else l
  }
  body_lines <- character(0)
  shade_idx  <- integer(0)
  for (k in seq_along(param_order)) {
    param <- param_order[k]
    cells <- vapply(models, cell2, character(2), param = param)
    i0 <- length(body_lines)
    body_lines <- c(body_lines,
                    paste0(label_fun(param), " & ",
                           paste(cells[1, ], collapse = " & "), " \\\\"),
                    paste0(" & ", paste(cells[2, ], collapse = " & "), " \\\\"))
    # shade both lines of every other parameter
    if (k %% 2 == 1) shade_idx <- c(shade_idx, i0 + 1:2)
  }
  body_lines[shade_idx] <- paste0("\\rowcolor{LightGray}", body_lines[shade_idx])
  # -------------------------------------------------------------------------
  # 4.  Assemble the table line-by-line
  # -------------------------------------------------------------------------
  n_col <- length(models)
  tex_lines <- c(
    "\\begin{table*}[!hb]",
    "\\centering",
    "\\begingroup\\scriptsize",
    "\\ra{1.3}",
    paste0("\\begin{tabular}{@{}l", strrep("c", n_col), "@{}}"),
    "\\toprule",
    paste0("Parameter & ", paste(names(models), collapse = " & "), " \\\\"),
    "\\midrule",
    body_lines,
    "\\bottomrule",
    "\\end{tabular}",
    "\\endgroup",
    paste0("\\caption{Parameter estimates from the GP models. ",
           "Posterior medians are shown above a $95\\%$ credible interval. ",
           "$\\alpha$ is the intercept; $\\sigma^2_\\bullet$ are posterior ",
           "variances of the random effects.}"),
    "\\label{tab_gp}",
    "\\end{table*}"
  )
  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}
