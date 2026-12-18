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
    "given on the latent scale. $\\alpha$ is the intercept and ",
    "$\\beta_\\text{age,i}$ is the coefficient for the $i^\\text{th}$ ",
    "polynomial basis for age.}"),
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
           "given on the latent scale. $\\alpha$ is the intercept.}"),
    "\\label{tab-gvf-ns}",
    "\\end{table*}"
  )

  # -------------------------------------------------------------------------
  # 5.  Write the file (UTF-8, LF line endings)
  # -------------------------------------------------------------------------
  writeLines(tex_lines, con = path, useBytes = TRUE)
  path
}
