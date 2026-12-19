make_cv_test_sets <- function(analysis_inds,
                              num_folds = 10) {
  n <- length(analysis_inds)

  # Split individuals into n folds
  scrambled <- sample(n)
  folds <- cut(seq_len(n), num_folds)
  levels(folds) <- seq_len(num_folds)

  # Create list of test individuals in each fold
  lapply(1:num_folds, function(fo) {
    x <- analysis_inds[sort(scrambled[folds == fo])]
    attributes(x) <- list(fo = fo)
    x
  })
}

make_co_data_cv <- function(co_data,
                            test_set,
                            sex_lc) {
  co_data$test <- co_data$ringnr %in% test_set
  co_data[, paste0("co_count_", sex_lc, "_test")] <-
    co_data[, paste0("co_count_", sex_lc)]
  co_data[co_data$test, paste0("co_count_", sex_lc, "_test")] <- NA
  co_data
}

# Rename columns so that existing code remains compatible with both data sets
co_data_rename_cols <- function(recomb_data_path) {

  dat <- fread(recomb_data_path, data.table = FALSE)

  dat$co_count <- dat$total_CO_count
  dat$id <- dat$parent
  dat$total_coverage <- dat$Total_Coverage

  path <- gsub(x = recomb_data_path, pattern = ".txt", "")
  new_path <- paste0(path, "_newcols.txt")

  write.table(dat, file = new_path, quote = FALSE, row.names = FALSE)
  new_path
}

prep_co_data <- function(recomb_data_path,
                         lrs_data_path,
                         lrs_data_path2,
                         sex_keep) {
  ############## Data Wrangling ##################

  # Load data
  pheno_data_all <- fread(recomb_data_path, data.table = FALSE)

  pheno_data_all %<>% filter(., !is.na(co_count))

  # These two files contain all our inds with co_count measurements
  lrs <- fread(file = lrs_data_path)
  lrs2 <- fread(file = lrs_data_path2)
  pheno_data_all$id_red <- gsub(pattern = "_.+",
                                replacement = "",
                                x = pheno_data_all$id)
  missing_lrs <- with(pheno_data_all, id_red[which(!id_red %in% lrs$ringnr)])
  missing_lrs2 <- with(pheno_data_all, id_red[which(!id_red %in% lrs2$ringnr)])
  missing_all <- intersect(missing_lrs, missing_lrs2) # none missing in both

  # Extract hatch year, and first locality
  pheno_data_all$hatch_year <-
    lrs$hatch_year[match(pheno_data_all$id_red, lrs$ringnr)]
  pheno_data_all$hatch_year[is.na(pheno_data_all$hatch_year)] <-
    na.omit(lrs2$hatch_year[match(pheno_data_all$id_red, lrs2$ringnr)])

  pheno_data_all$first_locality <-
    lrs$first_locality[match(pheno_data_all$id_red, lrs$ringnr)]
  pheno_data_all$first_locality[is.na(pheno_data_all$first_locality)] <-
    na.omit(lrs2$first_locality[match(pheno_data_all$id_red, lrs2$ringnr)])


  pheno_data_mean <- pheno_data_all %>%
    group_by(id, sex) %>%
    summarise(co_count = mean(co_count),
              total_coverage = mean(total_coverage),
              hatch_year = mean(hatch_year),
              first_locality = mean(first_locality),
              n = n())

  pheno_data_all$n <-
    pheno_data_mean$n[match(pheno_data_all$id, pheno_data_mean$id)]

  pheno_data <- pheno_data_all

  pheno_data$hatch_year <- as.factor(pheno_data$hatch_year)
  pheno_data$first_locality <- as.factor(pheno_data$first_locality)

  # Make columns for sex-specific crossover rates
  pheno_data$co_count_m <- pheno_data$co_count_f <- pheno_data$co_count
  pheno_data$co_count_m <- ifelse(pheno_data$sex == "M",
                                  pheno_data$co_count_m,
                                  NA)
  pheno_data$co_count_f <- ifelse(pheno_data$sex == "M",
                                  NA,
                                  pheno_data$co_count_f)

  pheno_data <- dplyr::filter(pheno_data, sex == sex_keep)

  # Subset to be able to test models quickly
  # n_obs_subset <- 700
  # set.seed(1)
  # pheno_data <- pheno_data[sort(sample(dim(pheno_data)[1], n_obs_subset)), ]

  # Center/scale these effects (INLA can't handle the huge numbers)
  pheno_data$total_coverage_scaled <- scale(pheno_data$total_coverage)
  # pheno_data$total_coverage2_scaled <- scale(pheno_data$total_coverage2)

  # Numerical ids
  ids_num <- match(pheno_data$id, unique(pheno_data$id))
  # Numerical ids, with only one entry for each individual
  ids_num_unique <- match(unique(pheno_data$id), pheno_data$id)

  pheno_data$ringnr <- pheno_data$id # just an alternate name

  # Numerical id columns needed for random effects in INLA
  pheno_data$id1 <- # For genetic values
    pheno_data$id2 <- # For ID effect
    pheno_data$id3 <- # For meas. error
    ids_num # numerical ids

  pheno_data
}

make_gp_data_adult <- function(pheno_data,
                               lrs_path,
                               lrs_path2,
                               nestling_path,
                               ped_path,
                               fam_path,
                               sex_num,
                               sex_keep,
                               froh_file) {

  geno_inds <- fread(file = fam_path, select = 2)$V2
  geno_inds_red <- gsub(x = geno_inds, pattern = "_.+", "")
  dupes <- duplicated(geno_inds_red)

  # Fitness data (the inds. we potentially want to predict for)
  lrs <- fread(file = lrs_path)
  # remove last loc. outside of main islands
  lrs <- lrs[lrs$last_locality %in%
               c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332),
             c("ringnr", "sex", "hatch_year", "first_locality")]
  # Only need a single row per ind at the moment
  lrs <- lrs[!duplicated(lrs$ringnr), ]
  # Remove non-genotyped inds
  lrs <- lrs[lrs$ringnr %in% geno_inds_red, ]
  # Remove inds with missing sex
  lrs %<>% dplyr::filter(!is.na(sex))
  # Sex filtering
  if (sex_num != "all") {
    lrs %<>%
      dplyr::filter(sex != 1.5) %>%
      mutate(sex = round(sex)) %>%
      filter(sex %in% sex_num)
  }
  # For duplicated genotypes:
  lrs$id_red <- lrs$ringnr
  lrs$ringnr[which(!lrs$ringnr %in% geno_inds)] <-
    sapply(which(!lrs$ringnr %in% geno_inds),
           function(ind) {
             geno_inds[match(lrs$ringnr[ind], geno_inds_red)]
           })
  lrs$id <- lrs$ringnr
  # remove inds for which co_count is measured
  lrs <- lrs[!lrs$ringnr %in% pheno_data$id, ]
  # Recasting
  lrs$sex <- ifelse(lrs$sex > 1.5, "F", "M")
  lrs$hatch_year <- as.factor(lrs$hatch_year)
  lrs$id1 <- lrs$id2 <- lrs$id3 <- seq(from = max(pheno_data$id1) + 1,
                                       length = nrow(lrs),
                                       by = 1)
  # Merge
  dat <- plyr::rbind.fill(pheno_data, lrs)

  # Add inbreeding info
  froh <- fread(file = froh_file)
  dat$froh <- froh$FROH2.5[match(dat$id_red, froh$FID)]

  dat
}

# Sex-specific GP on inds with offspring with fitness measures
make_gp_data_parent <- function(pheno_data,
                                lrs_path,
                                lrs_path2,
                                nestling_path,
                                fam_path,
                                ped_path,
                                sex_num,
                                sex_keep,
                                froh_file) {

  geno_inds <- fread(file = fam_path, select = 2)$V2
  geno_inds_red <- gsub(x = geno_inds, pattern = "_.+", "")

  pedigree <- read.table(file = ped_path, header = TRUE)
  pedigree$id_red <- gsub(x = pedigree$id, pattern = "_.+", "")
  pedigree$dam_red <- gsub(x = pedigree$dam, pattern = "_.+", "")
  pedigree$sire_red <- gsub(x = pedigree$sire, pattern = "_.+", "")

  lrs <- fread(file = lrs_path)
  # remove last loc. outside of main islands
  lrs <- lrs[lrs$last_locality %in%
               c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332),
             c("ringnr", "sex", "hatch_year", "first_locality")]
  # Only need a single row per ind now
  lrs <- lrs[!duplicated(lrs$ringnr), ]

  lrs2 <- fread(file = lrs_path2)
  lrs2 <- lrs2[!duplicated(lrs2$ringnr), ]
  lrs2 <- lrs2[lrs2$last_locality %in%
                 c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332),
               c("ringnr", "sex", "hatch_year", "first_locality")]

  # Keep only adults with fitness data
  pedigree %<>% dplyr::filter(id_red %in% lrs$ringnr)
  # Inds we want to do GP on (genotyped, and have child with fitness data)
  if (sex_keep == "F") {
    gp_inds <- unique(pedigree$dam[pedigree$dam %in% geno_inds])
  } else if (sex_keep == "M") {
    gp_inds <- unique(pedigree$sire[pedigree$sire %in% geno_inds])
  } else {
    stop("sex error")
  }
  # Don't need to do GP for inds already phenotyped
  gp_inds <- gp_inds[!gp_inds %in% pheno_data$id]
  gp_inds_red <- gsub(x = gp_inds, pattern = "_.+", "")

  # Data frame to add to pheno_data
  gp_inds_df <- lrs[lrs$ringnr %in% gp_inds_red, ]
  # Add inds missing from lrs, but present in lrs2
  gp_inds_df <- rbind(gp_inds_df,
                      lrs2[(!lrs2$ringnr %in% gp_inds_df$ringnr) &
                             (lrs2$ringnr %in% gp_inds_red), ])
  # For duplicated genotypes:
  gp_inds_df$id_red <- gp_inds_df$ringnr
  gp_inds_df$ringnr[which(!gp_inds_df$ringnr %in% geno_inds)] <-
    sapply(which(!gp_inds_df$ringnr %in% geno_inds),
           function(ind) {
             geno_inds[match(gp_inds_df$ringnr[ind], geno_inds_red)]
           })
  gp_inds_df$id <- gp_inds_df$ringnr
  # Recasting
  gp_inds_df %<>% dplyr::filter(!is.na(sex))
  gp_inds_df$sex <- ifelse(gp_inds_df$sex > 1.5, "F", "M")
  gp_inds_df$hatch_year <- as.factor(gp_inds_df$hatch_year)
  gp_inds_df$id1 <- gp_inds_df$id2 <- gp_inds_df$id3 <-
    seq(from = max(pheno_data$id1) + 1,  length = nrow(gp_inds_df), by = 1)

  # Merge
  dat <- plyr::rbind.fill(pheno_data, gp_inds_df)

  # Add inbreeding info
  froh <- fread(file = froh_file)
  dat$froh <- froh$FROH2.5[match(dat$id_red, froh$FID)]

  dat
}

# Sex-specific GP on inds with offspring with fitness measures
make_gp_data_nest <- function(pheno_data,
                              lrs_path,
                              lrs_path2,
                              nestling_path,
                              fam_path,
                              ped_path,
                              sex_num,
                              sex_keep,
                              froh_file) {

  geno_inds <- fread(file = fam_path, select = 2)$V2
  geno_inds_red <- gsub(x = geno_inds, pattern = "_.+", "")

  pedigree <- read.table(file = ped_path, header = TRUE)
  pedigree$id_red <- gsub(x = pedigree$id, pattern = "_.+", "")
  pedigree$dam_red <- gsub(x = pedigree$dam, pattern = "_.+", "")
  pedigree$sire_red <- gsub(x = pedigree$sire, pattern = "_.+", "")

  lrs <- fread(file = lrs_path)
  # remove last loc. outside of main islands
  lrs <- lrs[lrs$last_locality %in%
               c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332),
             c("ringnr", "sex", "hatch_year", "first_locality")]
  # Only need a single row per ind now
  lrs <- lrs[!duplicated(lrs$ringnr), ]

  lrs2 <- fread(file = lrs_path2)
  lrs2 <- lrs2[!duplicated(lrs2$ringnr), ]
  lrs2 <- lrs2[lrs2$last_locality %in%
                 c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332),
               c("ringnr", "sex", "hatch_year", "first_locality")]

  nest <- fread(file = nestling_path)

  # Inds we want to do GP on (genotyped, and have child with fitness data)
  if (sex_keep == "F") {
    # Keep on nestlings of correct sex
    nest %<>% dplyr::filter(genetic_sex == tolower(sex_keep))
    # Keep only nestlings with fitness data
    pedigree %<>% dplyr::filter(id_red %in% nest$ringnr)
    gp_inds <- unique(pedigree$dam[pedigree$dam %in% geno_inds])
  } else if (sex_keep == "M") {
    # Keep on nestlings of correct sex
    nest %<>% dplyr::filter(genetic_sex == tolower(sex_keep))
    # Keep only nestlings with fitness data
    pedigree %<>% dplyr::filter(id_red %in% nest$ringnr)
    gp_inds <- unique(pedigree$sire[pedigree$sire %in% geno_inds])
  } else {
    stop("sex error")
  }
  # Don't need to do GP for inds already phenotyped
  gp_inds <- gp_inds[!gp_inds %in% pheno_data$id]
  gp_inds_red <- gsub(x = gp_inds, pattern = "_.+", "")

  # 1 male is missing from both lrs and lrs2, remove it
  gp_inds_red <- gp_inds_red[(gp_inds_red %in% lrs$ringnr |
                                gp_inds_red %in% lrs2$ringnr)]
  # Data frame to add to pheno_data
  gp_inds_df <- lrs[lrs$ringnr %in% gp_inds_red, ]
  # Add inds missing from lrs, but present in lrs2
  gp_inds_df <- rbind(gp_inds_df,
                      lrs2[(!lrs2$ringnr %in% gp_inds_df$ringnr) &
                             (lrs2$ringnr %in% gp_inds_red), ])
  # For duplicated genotypes:
  gp_inds_df$id_red <- gp_inds_df$ringnr
  gp_inds_df$ringnr[which(!gp_inds_df$ringnr %in% geno_inds)] <-
    sapply(which(!gp_inds_df$ringnr %in% geno_inds),
           function(ind) {
             geno_inds[match(gp_inds_df$ringnr[ind], geno_inds_red)]
           })
  gp_inds_df$id <- gp_inds_df$ringnr
  # Recasting
  gp_inds_df %<>% dplyr::filter(!is.na(sex))
  gp_inds_df$sex <- ifelse(gp_inds_df$sex > 1.5, "F", "M")
  gp_inds_df$hatch_year <- as.factor(gp_inds_df$hatch_year)
  gp_inds_df$id1 <- gp_inds_df$id2 <- gp_inds_df$id3 <-
    seq(from = max(pheno_data$id1) + 1,  length = nrow(gp_inds_df), by = 1)
  # Merge
  dat <- plyr::rbind.fill(pheno_data, gp_inds_df)

  # Add inbreeding info
  froh <- fread(file = froh_file)
  dat$froh <- froh$FROH2.5[match(dat$id_red, froh$FID)]

  dat
}

# Sex-specific GP on inds with offspring with fitness measures
make_gp_data_n2 <- function(pheno_data,
                            lrs_path,
                            lrs_path2,
                            nestling_path,
                            fam_path,
                            ped_path,
                            sex_num,
                            sex_keep,
                            froh_file) {

  geno_inds <- fread(file = fam_path, select = 2)$V2
  geno_inds_red <- gsub(x = geno_inds, pattern = "_.+", "")

  nest <- fread(file = nestling_path)

  # Inds we want to do GP on (genotyped, and have fitness data)
  nest %<>% dplyr::filter(genetic_sex == tolower(sex_keep))
  # Do GP on inds. with nestling fitness data
  gp_inds <- nest$ringnr
  # ... that are genotyped
  gp_inds <- gp_inds[gp_inds %in% geno_inds_red]

  # Don't need to do GP for inds already phenotyped
  gp_inds <- gp_inds[!gp_inds %in% pheno_data$id_red]

  # Data frame to add to pheno_data
  gp_inds_df <- nest[nest$ringnr %in% gp_inds, ]

  # For duplicated genotypes:
  gp_inds_df$id_red <- gp_inds_df$ringnr
  gp_inds_df$ringnr[which(!gp_inds_df$ringnr %in% geno_inds)] <-
    sapply(which(!gp_inds_df$ringnr %in% geno_inds),
           function(ind) {
             geno_inds[match(gp_inds_df$ringnr[ind], geno_inds_red)]
           })
  gp_inds_df$id <- gp_inds_df$ringnr
  # Recasting
  gp_inds_df$sex <- toupper(gp_inds_df$genetic_sex)
  gp_inds_df$hatch_year <- as.factor(gp_inds_df$hatch_year)
  gp_inds_df$first_locality <- as.factor(gp_inds_df$hatch_island)
  gp_inds_df$id1 <- gp_inds_df$id2 <- gp_inds_df$id3 <-
    seq(from = max(pheno_data$id1) + 1,  length = nrow(gp_inds_df), by = 1)
  # Merge
  dat <- plyr::rbind.fill(pheno_data, gp_inds_df)

  # Add inbreeding info
  froh <- fread(file = froh_file)
  dat$froh <- froh$FROH2.5[match(dat$id_red, froh$FID)]

  dat
}

make_data_adult <- function(gp_data,
                            gp_model,
                            lrs_data_path,
                            froh_file,
                            sex_num,
                            ped_path = NULL) {

  lrs <- fread(file = lrs_data_path)
  lrs <- lrs[lrs$last_locality %in%
               c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332)]
  lrs <- lrs[lrs$ringnr %in% gp_data$id_red]

  # add predicted phenotypes and genetic values from GP model to data
  gp_data$pred_pheno <- gp_model$summary.fitted.values$mean
  gp_data$bv_mean <- gp_model$summary.random$id1$mean[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]
  gp_data$bv_sd <- gp_model$summary.random$id1$sd[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]

  # Remove inds with missing sex
  lrs %<>% dplyr::filter(!is.na(sex))
  # Sex filtering
  if (sex_num != "all") {
    lrs %<>%
      dplyr::filter(sex != 1.5) %>%
      mutate(sex = round(sex)) %>%
      filter(sex %in% sex_num)
  }

  lrs$bv_mean <- gp_data$bv_mean[match(lrs$ringnr, gp_data$id_red)]
  lrs$bv_sd <- gp_data$bv_sd[match(lrs$ringnr, gp_data$id_red)]
  lrs$age <- lrs$year - lrs$hatch_year

  lrs$ringnr_num <- match(lrs$ringnr, unique(lrs$ringnr))
  lrs$ll_num <- match(lrs$last_locality, unique(lrs$last_locality))
  lrs$y_num <- match(lrs$year, unique(lrs$year))
  lrs$hy_num <- match(lrs$hatch_year, unique(lrs$hatch_year))

  # Add inbreeding info
  froh <- fread(file = froh_file)
  lrs$froh <- froh$FROH2.5[match(lrs$ringnr, froh$FID)]

  # Number of crossover measurements
  lrs$co_n <- gp_data$n[match(lrs$ringnr, gp_data$id_red)]
  lrs %<>% mutate(co_n = ifelse(is.na(co_n), 0, co_n))
  lrs$co_meas <- (lrs$co_n > 0)

  age_poly <- poly(lrs$age, degree = 2)
  lrs <- cbind(lrs, age_q1 = age_poly[, 1], age_q2 = age_poly[, 2])

  lrs$idx <- seq_len(nrow(lrs))

  lrs
}

remake_comeas_adult <- function(dat) {
  dat %<>% dplyr::filter(co_meas)

  dat$ringnr_num <- match(dat$ringnr, unique(dat$ringnr))
  dat$ll_num <- match(dat$last_locality, unique(dat$last_locality))
  dat$y_num <- match(dat$year, unique(dat$year))
  dat$hy_num <- match(dat$hatch_year, unique(dat$hatch_year))

  age_poly <- poly(dat$age, degree = 2)
  dat <- cbind(dat, age_q1 = age_poly[, 1], age_q2 = age_poly[, 2])

  dat$idx <- seq_len(nrow(dat))

  dat
}

make_data_parent <- function(gp_data,
                             gp_model,
                             lrs_data_path,
                             froh_file,
                             sex_num,
                             ped_path) {

  lrs <- fread(file = lrs_data_path)
  lrs <- lrs[lrs$last_locality %in%
               c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332)]

  pedigree <- read.table(file = ped_path, header = TRUE)
  pedigree$id_red <- gsub(x = pedigree$id, pattern = "_.+", "")
  pedigree$dam_red <- gsub(x = pedigree$dam, pattern = "_.+", "")
  pedigree$sire_red <- gsub(x = pedigree$sire, pattern = "_.+", "")

  # add predicted phenotypes and genetic values from GP model to data
  gp_data$pred_pheno <- gp_model$summary.fitted.values$mean
  gp_data$bv_mean <- gp_model$summary.random$id1$mean[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]
  gp_data$bv_sd <- gp_model$summary.random$id1$sd[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]

  # Remove inds with missing sex
  lrs %<>% dplyr::filter(!is.na(sex))
  # Sex filtering
  if (sex_num != "all") {
    lrs %<>%
      dplyr::filter(sex != 1.5) %>%
      mutate(sex = round(sex)) %>%
      filter(sex %in% sex_num)
  }

  # Keep lrs entries where gp_data ringnrs are in pedigree
  if (sex_num == 2) {
    pedigree %<>% dplyr::filter(dam %in% gp_data$id_red)
  } else if (sex_num == 1) {
    pedigree %<>% dplyr::filter(sire %in% gp_data$id_red)
  } else {
    stop("sex mistake")
  }
  lrs %<>% dplyr::filter(ringnr %in% pedigree$id_red)

  # Add parental information
  lrs$dam <- pedigree$dam[match(lrs$ringnr, pedigree$id_red)]
  lrs$dam_red <- pedigree$dam_red[match(lrs$ringnr, pedigree$id_red)]
  lrs$sire <- pedigree$sire[match(lrs$ringnr, pedigree$id_red)]
  lrs$sire_red <- pedigree$sire_red[match(lrs$ringnr, pedigree$id_red)]
  # add same-sex parent's BV stats
  if (sex_num == 2) {
    lrs$parent <- lrs$dam_red
  } else if (sex_num == 1) {
    lrs$parent <- lrs$sire_red
  }
  lrs$bv_mean <- gp_data$bv_mean[match(lrs$parent, gp_data$id_red)]
  lrs$bv_sd <- gp_data$bv_sd[match(lrs$parent, gp_data$id_red)]

  # Add age
  lrs$age <- lrs$year - lrs$hatch_year

  # Make numerical groups for random effect coding
  lrs$ringnr_num <- match(lrs$ringnr, unique(lrs$ringnr))
  lrs$parent_num <- match(lrs$parent, unique(lrs$parent))
  lrs$dam_num <- match(lrs$dam, unique(lrs$dam))
  lrs$sire_num <- match(lrs$sire, unique(lrs$sire))
  lrs$ll_num <- match(lrs$last_locality, unique(lrs$last_locality))
  lrs$y_num <- match(lrs$year, unique(lrs$year))
  lrs$hy_num <- match(lrs$hatch_year, unique(lrs$hatch_year))

  # Add inbreeding info
  froh <- fread(file = froh_file)
  lrs$froh <- froh$FROH2.5[match(lrs$ringnr, froh$FID)]

  # # Number of crossover measurements
  lrs$co_n <- gp_data$n[match(lrs$parent, gp_data$id_red)]
  lrs %<>% mutate(co_n = ifelse(is.na(co_n), 0, co_n))
  lrs$co_meas <- (lrs$co_n > 0)

  age_poly <- poly(lrs$age, degree = 2)
  lrs <- cbind(lrs, age_q1 = age_poly[, 1], age_q2 = age_poly[, 2])

  lrs$idx <- seq_len(nrow(lrs))
  lrs
}

remake_comeas_parent <- function(dat) {
  dat %<>% dplyr::filter(co_meas)

  dat$ringnr_num <- match(dat$ringnr, unique(dat$ringnr))
  dat$parent_num <- match(dat$parent, unique(dat$parent))
  dat$dam_num <- match(dat$dam, unique(dat$dam))
  dat$sire_num <- match(dat$sire, unique(dat$sire))
  dat$ll_num <- match(dat$last_locality, unique(dat$last_locality))
  dat$y_num <- match(dat$year, unique(dat$year))
  dat$hy_num <- match(dat$hatch_year, unique(dat$hatch_year))

  age_poly <- poly(dat$age, degree = 2)
  dat <- cbind(dat, age_q1 = age_poly[, 1], age_q2 = age_poly[, 2])

  dat$idx <- seq_len(nrow(dat))

  dat
}

make_data_parent_dir <- function(lrs_data_path,
                                 froh_file,
                                 sex_num,
                                 sex_lc,
                                 co_dat_path) {

  lrs <- fread(file = lrs_data_path)
  lrs <- lrs[lrs$last_locality %in%
               c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332)]

  co_dat <- fread(file = co_dat_path, data.table = FALSE)
  # TODO: should we include missex, HET, etc, for both parents and offspring?
  co_dat$offspring_red <- gsub(x = co_dat$offspring, pattern = "_.+", "")
  co_dat$parent_red <- gsub(x = co_dat$parent, pattern = "_.+", "")
  co_dat_f <- dplyr::filter(co_dat, sex == "F")
  co_dat_m <- dplyr::filter(co_dat, sex == "M")

  # Remove inds with missing sex
  lrs %<>% dplyr::filter(!is.na(sex))
  # Sex filtering
  if (sex_num != "all") {
    lrs %<>%
      dplyr::filter(sex != 1.5) %>%
      mutate(sex = round(sex)) %>%
      filter(sex %in% sex_num)
  }

  # Keep lrs entries where ringnrs are in co_dat
  lrs %<>% dplyr::filter(ringnr %in% co_dat$offspring_red)

  # Add parental information
  lrs$dam <- co_dat$parent[match(lrs$ringnr, co_dat_f$offspring_red)]
  lrs$sire <- co_dat$parent[match(lrs$ringnr, co_dat_m$offspring_red)]
  lrs$dam_red <- co_dat$parent_red[match(lrs$ringnr, co_dat_f$offspring_red)]
  lrs$sire_red <- co_dat$parent_red[match(lrs$ringnr, co_dat_m$offspring_red)]
  lrs$co_count_dam <- co_dat$co_count[match(lrs$ringnr, co_dat_f$offspring_red)]
  lrs$co_count_dam_scale <- scale(lrs$co_count_dam)
  lrs$co_count_sire <- co_dat$co_count[match(lrs$ringnr, co_dat_m$offspring_red)]
  lrs$co_count_sire_scale <- scale(lrs$co_count_sire)
  lrs$co_count_parsum <- lrs$co_count_sire + lrs$co_count_dam
  lrs$co_count_parsum_scale <- scale(lrs$co_count_parsum)

  # Remove missing co_counts
  lrs %<>% dplyr::filter(!is.na(co_count_dam) & !is.na(co_count_sire))

  # Add age
  lrs$age <- lrs$year - lrs$hatch_year

  # Make numerical groups for random effect coding
  lrs$ringnr_num <- match(lrs$ringnr, unique(lrs$ringnr))
  lrs$dam_num <- match(lrs$dam, unique(lrs$dam))
  lrs$dam_num[is.na(lrs$dam)] <- NA
  lrs$sire_num <- match(lrs$sire, unique(lrs$sire))
  lrs$sire_num[is.na(lrs$sire)] <- NA
  lrs$ll_num <- match(lrs$last_locality, unique(lrs$last_locality))
  lrs$y_num <- match(lrs$year, unique(lrs$year))
  lrs$hy_num <- match(lrs$hatch_year, unique(lrs$hatch_year))

  # Add inbreeding info
  froh <- fread(file = froh_file)
  lrs$froh <- froh$FROH2.5[match(lrs$ringnr, froh$FID)]
  lrs$froh_scale <- scale(lrs$froh)

  age_poly <- poly(lrs$age, degree = 2)
  lrs <- cbind(lrs, age_q1 = age_poly[, 1], age_q2 = age_poly[, 2])
  lrs$age_q1_scale <- scale(lrs$age_q1)
  lrs$age_q2_scale <- scale(lrs$age_q2)

  lrs$idx <- seq_len(nrow(lrs))
  lrs
}

make_data_nest <- function(gp_data,
                           gp_model,
                           nestling_data_path,
                           froh_file,
                           sex_num,
                           ped_path) {

  nest <- fread(file = nestling_data_path)

  pedigree <- read.table(file = ped_path, header = TRUE)
  pedigree$id_red <- gsub(x = pedigree$id, pattern = "_.+", "")
  pedigree$dam_red <- gsub(x = pedigree$dam, pattern = "_.+", "")
  pedigree$sire_red <- gsub(x = pedigree$sire, pattern = "_.+", "")

  # add predicted phenotypes and genetic values from GP model to data
  gp_data$pred_pheno <- gp_model$summary.fitted.values$mean
  gp_data$bv_mean <- gp_model$summary.random$id1$mean[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]
  gp_data$bv_sd <- gp_model$summary.random$id1$sd[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]

  # Keep nest entries where gp_data ringnrs are correct sex, and in pedigree
  if (sex_num == 2) {
    nest %<>% dplyr::filter(genetic_sex == "f")
    pedigree %<>% dplyr::filter(dam %in% gp_data$id_red)
  } else if (sex_num == 1) {
    nest %<>% dplyr::filter(genetic_sex == "m")
    pedigree %<>% dplyr::filter(sire %in% gp_data$id_red)
  } else {
    stop("sex mistake")
  }
  nest %<>% dplyr::filter(ringnr %in% pedigree$id_red)

  # Add parental information
  nest$dam <- pedigree$dam[match(nest$ringnr, pedigree$id_red)]
  nest %<>% dplyr::filter(!is.na(dam))
  nest$dam_red <- pedigree$dam_red[match(nest$ringnr, pedigree$id_red)]
  nest$sire <- pedigree$sire[match(nest$ringnr, pedigree$id_red)]
  nest %<>% dplyr::filter(!is.na(sire))
  nest$sire_red <- pedigree$sire_red[match(nest$ringnr, pedigree$id_red)]
  # add same-sex parent's BV stats
  if (sex_num == 2) {
    nest$parent <- nest$dam_red
  } else if (sex_num == 1) {
    nest$parent <- nest$sire_red
  }
  nest$bv_mean <- gp_data$bv_mean[match(nest$parent, gp_data$id_red)]
  nest$bv_sd <- gp_data$bv_sd[match(nest$parent, gp_data$id_red)]

  # Make numerical groups for random effect coding
  nest$ringnr_num <- match(nest$ringnr, unique(nest$ringnr))
  nest$parent_num <- match(nest$parent, unique(nest$parent))
  nest$dam_num <- match(nest$dam, unique(nest$dam))
  nest$sire_num <- match(nest$sire, unique(nest$sire))
  nest$hi_num <- match(nest$hatch_island, unique(nest$hatch_island))
  nest$hy_num <- match(nest$hatch_year, unique(nest$hatch_year))
  nest$clutch_ID_num <- match(nest$clutch_ID, unique(nest$clutch_ID))

  # Add inbreeding info
  froh <- fread(file = froh_file)
  nest$froh <- froh$FROH2.5[match(nest$ringnr, froh$FID)]

  # # Number of crossover measurements
  nest$co_n <- gp_data$n[match(nest$parent, gp_data$id_red)]
  nest %<>% mutate(co_n = ifelse(is.na(co_n), 0, co_n))
  nest$co_meas <- (nest$co_n > 0)

  # Add index
  nest$idx <- seq_len(nrow(nest))

  # Add date info
  nest$first_dna_age <- nest$chick_age <- nest$age_at_ringing
  nest$age_at_ringing <- NULL # remove old col
  # And standardized versions
  nest$hatch_doy_scale <- scale(nest$hatch_doy)
  nest$chick_age_scale <- scale(nest$chick_age)
  nest$first_dna_age_scale <- scale(nest$first_dna_age)

  nest
}

remake_comeas_nest <- function(dat) {
  dat %<>% dplyr::filter(co_meas)

  dat$ringnr_num <- match(dat$ringnr, unique(dat$ringnr))
  dat$parent_num <- match(dat$parent, unique(dat$parent))
  dat$dam_num <- match(dat$dam, unique(dat$dam))
  dat$sire_num <- match(dat$sire, unique(dat$sire))
  dat$hi_num <- match(dat$hatch_island, unique(dat$hatch_island))
  dat$hy_num <- match(dat$hatch_year, unique(dat$hatch_year))
  dat$clutch_ID_num <- match(dat$clutch_ID, unique(dat$clutch_ID))

  dat$idx <- seq_len(nrow(dat))

  dat
}

make_data_n2 <- function(gp_data,
                         gp_model,
                         nestling_data_path,
                         froh_file,
                         sex_num,
                         ped_path) {

  nest <- fread(file = nestling_data_path)

  pedigree <- read.table(file = ped_path, header = TRUE)
  pedigree$id_red <- gsub(x = pedigree$id, pattern = "_.+", "")
  pedigree$dam_red <- gsub(x = pedigree$dam, pattern = "_.+", "")
  pedigree$sire_red <- gsub(x = pedigree$sire, pattern = "_.+", "")

  # add predicted phenotypes and genetic values from GP model to data
  gp_data$pred_pheno <- gp_model$summary.fitted.values$mean
  gp_data$bv_mean <- gp_model$summary.random$id1$mean[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]
  gp_data$bv_sd <- gp_model$summary.random$id1$sd[
    order(gp_model$summary.random$id1$ID)][gp_data$id1]

  # Keep nest entries where gp_data ringnrs are correct sex, and in pedigree
  if (sex_num == 2) {
    nest %<>% dplyr::filter(genetic_sex == "f")
  } else if (sex_num == 1) {
    nest %<>% dplyr::filter(genetic_sex == "m")
  } else {
    stop("sex mistake")
  }

  # Add parental information
  nest$dam <- pedigree$dam[match(nest$ringnr, pedigree$id_red)]
  nest %<>% dplyr::filter(!is.na(dam))
  nest$dam_red <- pedigree$dam_red[match(nest$ringnr, pedigree$id_red)]
  nest$sire <- pedigree$sire[match(nest$ringnr, pedigree$id_red)]
  nest %<>% dplyr::filter(!is.na(sire))
  nest$sire_red <- pedigree$sire_red[match(nest$ringnr, pedigree$id_red)]

  nest$bv_mean <- gp_data$bv_mean[match(nest$ringnr, gp_data$id_red)]
  nest$bv_sd <- gp_data$bv_sd[match(nest$ringnr, gp_data$id_red)]

  # Remove inds that were not genotyped
  nest %<>% dplyr::filter(!is.na(bv_mean))

  # Make numerical groups for random effect coding
  nest$ringnr_num <- match(nest$ringnr, unique(nest$ringnr))
  nest$parent_num <- match(nest$parent, unique(nest$parent))
  nest$dam_num <- match(nest$dam, unique(nest$dam))
  nest$sire_num <- match(nest$sire, unique(nest$sire))
  nest$hi_num <- match(nest$hatch_island, unique(nest$hatch_island))
  nest$hy_num <- match(nest$hatch_year, unique(nest$hatch_year))
  nest$clutch_ID_num <- match(nest$clutch_ID, unique(nest$clutch_ID))

  # Add inbreeding info
  froh <- fread(file = froh_file)
  nest$froh <- froh$FROH2.5[match(nest$ringnr, froh$FID)]

  # # Number of crossover measurements
  nest$co_n <- gp_data$n[match(nest$ringnr, gp_data$id_red)]
  nest %<>% mutate(co_n = ifelse(is.na(co_n), 0, co_n))
  nest$co_meas <- (nest$co_n > 0)

  # Add index
  nest$idx <- seq_len(nrow(nest))

  # Add date info
  nest$first_dna_age <- nest$chick_age <- nest$age_at_ringing
  nest$age_at_ringing <- NULL # remove old col
  # And standardized versions
  nest$hatch_doy_scale <- scale(nest$hatch_doy)
  nest$chick_age_scale <- scale(nest$chick_age)
  nest$first_dna_age_scale <- scale(nest$first_dna_age)

  nest
}

remake_comeas_n2 <- function(dat) {
  dat %<>% dplyr::filter(co_meas)

  dat$ringnr_num <- match(dat$ringnr, unique(dat$ringnr))
  dat$parent_num <- match(dat$parent, unique(dat$parent))
  dat$dam_num <- match(dat$dam, unique(dat$dam))
  dat$sire_num <- match(dat$sire, unique(dat$sire))
  dat$hi_num <- match(dat$hatch_island, unique(dat$hatch_island))
  dat$hy_num <- match(dat$hatch_year, unique(dat$hatch_year))
  dat$clutch_ID_num <- match(dat$clutch_ID, unique(dat$clutch_ID))

  dat$idx <- seq_len(nrow(dat))

  dat
}

make_data_nest_dir <- function(nestling_data_path,
                               froh_file,
                               sex_num,
                               sex_lc,
                               co_dat_path) {

  nest <- fread(file = nestling_data_path)

  co_dat <- fread(file = co_dat_path, data.table = FALSE)
  # TODO: should we include missex, HET, etc, for both parents and offspring?
  co_dat$offspring_red <- gsub(x = co_dat$offspring, pattern = "_.+", "")
  co_dat$parent_red <- gsub(x = co_dat$parent, pattern = "_.+", "")
  co_dat_f <- dplyr::filter(co_dat, sex == "F")
  co_dat_m <- dplyr::filter(co_dat, sex == "M")

  # Keep nest entries where ringnrs are in co_dat
  nest %<>% dplyr::filter(ringnr %in% co_dat$offspring_red)

  # Sex filtering
  if (sex_lc != "all") {
    nest %<>%
      dplyr::filter(genetic_sex == sex_lc)
  }

  # Add parental information
  nest$dam <- co_dat$parent[match(nest$ringnr, co_dat_f$offspring_red)]
  nest %<>% dplyr::filter(!is.na(dam))
  nest$sire <- co_dat$parent[match(nest$ringnr, co_dat_m$offspring_red)]
  nest %<>% dplyr::filter(!is.na(sire))
  nest$dam_red <- co_dat$parent_red[match(nest$ringnr, co_dat_f$offspring_red)]
  nest$sire_red <- co_dat$parent_red[match(nest$ringnr, co_dat_m$offspring_red)]
  nest$co_count_dam <- co_dat$co_count[match(nest$ringnr, co_dat_f$offspring_red)]
  nest$co_count_dam_scale <- scale(nest$co_count_dam)
  nest$co_count_sire <- co_dat$co_count[match(nest$ringnr, co_dat_m$offspring_red)]
  nest$co_count_sire_scale <- scale(nest$co_count_sire)
  nest$co_count_parsum <- nest$co_count_sire + nest$co_count_dam
  nest$co_count_parsum_scale <- scale(nest$co_count_parsum)

  # Remove missing co_counts
  nest %<>% dplyr::filter(!is.na(co_count_dam) & !is.na(co_count_sire))

  # Make numerical groups for random effect coding
  nest$ringnr_num <- match(nest$ringnr, unique(nest$ringnr))
  nest$dam_num <- match(nest$dam, unique(nest$dam))
  nest$dam_num[is.na(nest$dam)] <- NA
  nest$sire_num <- match(nest$sire, unique(nest$sire))
  nest$sire_num[is.na(nest$sire)] <- NA
  nest$hi_num <- match(nest$hatch_island, unique(nest$hatch_island))
  nest$hy_num <- match(nest$hatch_year, unique(nest$hatch_year))
  nest$clutch_ID_num <- match(nest$clutch_ID, unique(nest$clutch_ID))

  # Add inbreeding info
  froh <- fread(file = froh_file)
  nest$froh <- froh$FROH2.5[match(nest$ringnr, froh$FID)]
  nest$froh_scale <- scale(nest$froh)

  # Add index
  nest$idx <- seq_len(nrow(nest))

  # Add date info
  nest$chick_age <- nest$first_dna_age <- nest$age_at_ringing
  nest$age_at_ringing <- NULL # remove old col
  # And standardized versions
  nest$hatch_doy_scale <- scale(nest$hatch_doy)
  nest$chick_age_scale <- scale(nest$chick_age)
  nest$first_dna_age_scale <- scale(nest$first_dna_age)

  nest
}

#### Some functions for genomic prediction
make_grm <- function(analysis_inds,
                     bfile,
                     ncores,
                     mem,
                     plink_path,
                     dir) {

  dir.create(dir, showWarnings = FALSE)

  # Create a file listing which individuals to make GRM for
  write.table(data.frame(1, analysis_inds),
              file = paste0(dir, "/keep.txt"),
              quote = FALSE,
              row.names = FALSE,
              col.names = FALSE)

  # Create GRM files
  exit_code <- system2(plink_path,
                       paste0("--bfile ", bfile, " ",
                              "--keep ", dir, "/keep.txt ",
                              "--chr-set 32 ",
                              "--allow-extra-chr ",
                              "--memory ", mem, " ",
                              "--maf 0.001 ",
                              "--freq ",
                              "--make-rel square bin ", # calculate raw GRM
                              "--make-just-bim ", # to know which SNPS were kept
                              "--threads ", ncores, " ",
                              "--out ", dir, "/grm"))

  if (exit_code != 0) {
    stop("Error in plink")
  }

  paste0(dir, "/grm.", c("rel.bin", "rel.id", "frq", "bim"))
}

load_grm <- function(dir,
                     pheno_data) {

  ids <- fread(file = paste0(dir, "/grm.rel.id"),
               select = 2,
               data.table = FALSE,
               header = FALSE)
  n <- dim(ids)[1]

  # Load into R
  grm <- matrix(readBin(paste0(dir, "/grm.rel.bin"),
                        "numeric",
                        size = 8,
                        n ^ 2),
                nrow = n)

  dimnames(grm)[[1]] <- dimnames(grm)[[2]] <-
    pheno_data$id1[match(ids$V2, pheno_data$ringnr)]

  # Add small value to diagonal to get positive definite matrix
  grm <- grm + diag(1e-2, nrow(grm))

  if (!isSymmetric(grm))
    stop("GRM not symmetric")

  # Check positive definiteness:
  e_vals <- eigen(grm, only.values = TRUE)$values
  if (!all(Im(e_vals) == 0 & Re(e_vals) > 0))
    stop("GRM not positive definite")

  # Return GRM and its inverse
  lst(grm = grm, inv_grm = solve(grm))
}

make_prior <- function(pc_matrix = NULL,
                       va_apriori = NULL,
                       pc_prec_upper_var,
                       var_init,
                       tau = 0.05) {

  rr_effect_var <- NULL
  if (!is.null(pc_matrix) && !is.null(va_apriori)) {
    # Assume each PC-"marker" has N(0, var), where var is the
    # PC-equivalent of va / 2sum(p(1-p))
    # See Aspheim et al. (2024)
    rr_effect_var <- list(
      prec = list(fixed = FALSE, # TRUE: we estimate the numerator
                  initial = log(1 / (va_apriori / sum(diag(var(pc_matrix))))))
    )
  }

  # PC priors for random effects
  hyperpar_var <- list(
    prec = list(initial = log(1 / var_init),
                prior = "pc.prec",
                param = c(sqrt(pc_prec_upper_var), tau),
                fixed = FALSE))

  lst(hyperpar_var, rr_effect_var)
}

run_gp <- function(pheno_data,
                   inverse_relatedness_matrix,
                   effects_vec,
                   y,
                   pc_matrix = NULL,
                   va_apriori = NULL,
                   comp_conf = FALSE) {

  pheno_data$y <- pheno_data[, y]

  # Use PC-priors for random effect variances,
  # and default (wide Gaussian) for fixed effects
  prior <- make_prior(pc_matrix,
                      va_apriori,
                      pc_prec_upper_var = var(pheno_data$y, na.rm = TRUE) / 2,
                      var_init = var(pheno_data$y, na.rm = TRUE) / 3,
                      tau = 0.05)

  inla_formula <- reformulate(effects_vec, response = "y")

  # Run model
  inla(inla_formula,
       family = "gaussian",
       data = pheno_data,
       verbose  = TRUE,
       control.compute = list(config = comp_conf),
       control.family = list(hyper = prior$hyperpar_var)) %>%
    inla.rerun()
}

run_gp_cv <- function(pheno_data,
                      inverse_relatedness_matrix,
                      effects_vec,
                      y,
                      comp_conf,
                      test_set) {
  pheno_data %>%
    dplyr::filter(!is.na(n)) %>%
    cbind(., y_cv = ifelse(.$id_red %in% test_set,
                           NA, #masking test sets
                           getElement(., y))) ->
    pheno_data

  inverse_relatedness_matrix %>%
    `[`(colnames(inverse_relatedness_matrix) %in% pheno_data$id1,
        colnames(inverse_relatedness_matrix) %in% pheno_data$id1) -> grm

  run_gp(pheno_data = pheno_data,
         inverse_relatedness_matrix = grm,
         effects_vec = effects_vec,
         y = "y_cv",
         comp_conf = comp_conf)
}

inla_posterior_variances <- function(prec_marginal) {
  sigma_marg <- inla.tmarginal(function(x) 1 / x, prec_marginal)
  inla.zmarginal(sigma_marg, silent = TRUE)
}

run_gp_pois <- function(pheno_data,
                        inverse_relatedness_matrix,
                        effects_vec,
                        y,
                        E = 1,
                        pc_matrix = NULL,
                        va_apriori = NULL) {

  pheno_data$y <- pheno_data[, y]

  # Use PC-priors for random effect variances,
  # and default (wide Gaussian) for fixed effects
  prior <- make_prior(pc_matrix,
                      va_apriori,
                      pc_prec_upper_var =
                        var(log(pheno_data$y), na.rm = TRUE) / 2,
                      var_init = var(log(pheno_data$y), na.rm = TRUE) / 3,
                      tau = 0.05)

  inla_formula <- reformulate(effects_vec, response = "y")

  inla(inla_formula,
       data = pheno_data,
       verbose  = TRUE,
       # control.compute = list(config = TRUE),
       family = "poisson",
       E = E) %>%
    inla.rerun()
}

inla_cv <- function(model,
                    pheno_data) {
  ########### Leave-individual-out CV
  # INLA can do this without refitting the model
  groups <- lapply(pheno_data$id,
                   FUN = function(id) {
                     which(pheno_data$id == id)
                   })

  cvs <- inla.group.cv(result = model, groups = groups)

  data.frame(
    cv_mean = cvs$mean, # Prediction phenotype when left out
    cv_ls = log(cvs$cv) # Log-score (goodness of fit) for each obs
  )
}

inla_post_var <- function(prec_marg) {
  inla.tmarginal(function(x) 1 / x, prec_marg) %>%
    inla.zmarginal(., silent = TRUE) %>%
    as.data.frame()
}

get_10fcv_acc <- function(model, data, y_str) {
  bv <- model$summary.random$id1$mean[order(model$summary.random$id1$ID)]
  bv_rep <- bv[data$id1]

  y <- data[, y_str]

  bv_acc_unscaled <- cor.test(bv_rep[data$test], y[data$test])
  va_est <- 1 / model$summary.hyperpar["Precision for id1", "mean"]
  bv_acc <- bv_acc_unscaled$estimate / sqrt(va_est / var(y))
  bv_acc_lower <- bv_acc_unscaled$conf.int[1] / sqrt(va_est / var(y))
  bv_acc_upper <- bv_acc_unscaled$conf.int[2] / sqrt(va_est / var(y))

  data.frame(bv_acc, bv_acc_lower, bv_acc_upper)
}

pc_rate <- function(U, a = 0.05) {
  -log(a) / U
}

get_samps <- function(model, pars) {
  # Extract posterior samples
  samps <- rstan::extract(model, pars = pars)

  samp_params <- get_sampler_params(model, inc_warmup = FALSE)
  samps$energy <- unlist(lapply(samp_params, function(x) x[, "energy__"]))
  samps$divergent <- unlist(lapply(samp_params, function(x) x[, "divergent__"]))

  samps
}

get_bfmi <- function(model) {
  samp_params <- get_sampler_params(model, inc_warmup = FALSE)

  sapply(samp_params, function(x) {
    E <- x[, "energy__"]
    sum((diff(E))^2) / sum((E - mean(E))^2)
  })
}

make_sim_ars_adult <- function(data,
                               stan_data,
                               pars) {

  bv <- rmvnorm(1, stan_data$bv_mean, stan_data$bv_covmat)[1, ]
  data$bv_true <- bv[stan_data$id_idx]

  ye <- rnorm(n = max(data$y_num), 0, sd = pars$sigma_ye)
  ll <- rnorm(n = max(data$ll_num), 0, sd = pars$sigma_ll)
  id <- rnorm(n = max(data$ringnr_num), 0, sd = pars$sigma_id)
  idx <- rnorm(n = max(data$idx), 0, sd = pars$sigma_res)

  ye_full <- ye[data$y_num]
  ll_full <- ll[data$ll_num]
  id_full <- id[data$ringnr_num]
  idx_full <- idx[data$idx]

  eta <- pars$alpha +
    pars$beta_bv * data$bv_true +
    pars$beta_bv2 * (data$bv_true)^2 +
    pars$beta_age_q1 * data$age_q1 +
    pars$beta_age_q2 * data$age_q2 +
    pars$beta_f * data$froh +
    ye_full +
    ll_full +
    id_full +
    idx_full

  pois <- rpois(n = nrow(data), lambda = exp(eta))
  zeros <- rbinom(n = nrow(data), size = 1, prob = plogis(pars$alpha_zi))
  data$sum_recruit_orig <- data$sum_recruit
  data$sum_recruit <- pois * (1 - zeros)
  data
}

make_sim_surv_adult <- function(data,
                                stan_data,
                                pars) {

  bv <- rmvnorm(1, stan_data$bv_mean, stan_data$bv_covmat)[1, ]
  data$bv_true <- bv[stan_data$id_idx]

  ye <- rnorm(n = max(data$y_num), 0, pars$sigma_ye)
  ll <- rnorm(n = max(data$ll_num), 0, pars$sigma_ll)
  id <- rnorm(n = max(data$ringnr_num), 0, pars$sigma_id)
  idx <- rnorm(n = max(data$idx), 0, pars$sigma_res)

  ye_full <- ye[data$y_num]
  ll_full <- ll[data$ll_num]
  id_full <- id[data$ringnr_num]
  idx_full <- idx[data$idx]

  eta <- pars$alpha +
    pars$beta_bv * data$bv_true +
    pars$beta_bv2 * (data$bv_true)^2 +
    pars$beta_age_q1 * data$age_q1 +
    pars$beta_age_q2 * data$age_q2 +
    pars$beta_f * data$froh +
    ye_full +
    ll_full +
    id_full +
    idx_full

  data$survival_orig <- data$survival
  data$survival <- rbinom(n = nrow(data), size = 1, prob = plogis(eta))
  data
}

make_sim_ars_parent <- function(data,
                                stan_data,
                                pars) {

  bv <- rmvnorm(1, stan_data$bv_mean, stan_data$bv_covmat)[1, ]
  data$bv_true <- bv[stan_data$par_idx]

  ye <- rnorm(n = max(data$y_num), 0, pars$sigma_ye)
  ll <- rnorm(n = max(data$ll_num), 0, pars$sigma_ll)
  id <- rnorm(n = max(data$ringnr_num), 0, pars$sigma_id)
  parent <- rnorm(n = max(data$parent_num), 0, pars$sigma_par)
  idx <- rnorm(n = max(data$idx), 0, pars$sigma_res)

  ye_full <- ye[data$y_num]
  ll_full <- ll[data$ll_num]
  id_full <- id[data$ringnr_num]
  parent_full <- parent[data$parent_num]
  idx_full <- idx[data$idx]

  eta <- pars$alpha +
    pars$beta_bv * data$bv_true +
    pars$beta_bv2 * (data$bv_true)^2 +
    pars$beta_age_q1 * data$age_q1 +
    pars$beta_age_q2 * data$age_q2 +
    pars$beta_f * data$froh +
    ye_full +
    ll_full +
    id_full +
    parent_full +
    idx_full

  pois <- rpois(n = nrow(data), lambda = exp(eta))
  zeros <- rbinom(n = nrow(data), size = 1, prob = plogis(pars$alpha_zi))
  data$sum_recruit_orig <- data$sum_recruit
  data$sum_recruit <- pois * (1 - zeros)
  data
}

make_sim_surv_parent <- function(data,
                                 stan_data,
                                 pars) {

  bv <- rmvnorm(1, stan_data$bv_mean, stan_data$bv_covmat)[1, ]
  data$bv_true <- bv[stan_data$par_idx]

  ye <- rnorm(n = max(data$y_num), 0, pars$sigma_ye)
  ll <- rnorm(n = max(data$ll_num), 0, pars$sigma_ll)
  id <- rnorm(n = max(data$ringnr_num), 0, pars$sigma_id)
  parent <- rnorm(n = max(data$parent_num), 0, pars$sigma_par)
  idx <- rnorm(n = max(data$idx), 0, pars$sigma_res)

  ye_full <- ye[data$y_num]
  ll_full <- ll[data$ll_num]
  id_full <- id[data$ringnr_num]
  parent_full <- parent[data$parent_num]
  idx_full <- idx[data$idx]

  eta <- pars$alpha +
    pars$beta_bv * data$bv_true +
    pars$beta_bv2 * (data$bv_true)^2 +
    pars$beta_age_q1 * data$age_q1 +
    pars$beta_age_q2 * data$age_q2 +
    pars$beta_f * data$froh +
    ye_full +
    ll_full +
    id_full +
    parent_full +
    idx_full

  data$survival_orig <- data$survival
  data$survival <- rbinom(n = nrow(data), size = 1, prob = plogis(eta))
  data
}

make_sim_nest <- function(data,
                          stan_data,
                          pars) {

  bv <- rmvnorm(1, stan_data$bv_mean, stan_data$bv_covmat)[1, ]
  data$bv_true <- bv[stan_data$par_idx]

  hy <- rnorm(n = max(data$hy_num), 0, pars$sigma_hy)
  hi <- rnorm(n = max(data$hi_num), 0, pars$sigma_hi)
  parent <- rnorm(n = max(data$parent_num), 0, pars$sigma_par)
  idx <- rnorm(n = max(data$idx), 0, pars$sigma_res)

  hy_full <- hy[data$hy_num]
  hi_full <- hi[data$hi_num]
  parent_full <- parent[data$parent_num]
  idx_full <- idx[data$idx]

  eta <- pars$alpha +
    pars$beta_bv * data$bv_true +
    pars$beta_bv2 * (data$bv_true)^2 +
    pars$beta_f * data$froh +
    hi_full +
    hy_full +
    parent_full +
    idx_full

  data$recruit_orig <- data$recruit
  data$recruit <- rbinom(n = nrow(data), size = 1, prob = plogis(eta))
  data
}

samp_plot_df <- function(x, y, n_samp) {
  y %>%
    as.data.frame() %>%
    mutate(sample = seq_len(n_samp)) %>%
    tidyr::pivot_longer(-sample, names_to = "x_idx", values_to = "y_samp") %>%
    mutate(x = rep(x, n_samp),
           y_mean = rep(apply(y, 2, mean), n_samp),
           y_lower = rep(apply(y, 2, quantile, p = 0.025), n_samp),
           y_upper = rep(apply(y, 2, quantile, p = 0.975), n_samp))
}

plot_lines_posterior <- function(df,
                                 xlab,
                                 ylab,
                                 title,
                                 data = NULL,
                                 n_bins = 25,
                                 bs = 11,
                                 lw = 0.8,
                                 leg.x = 0.9) {

  if (!is.null(data)) {
    # Stats for sample size histogram hist
    breaks <- seq(from = range(data$bv_mean)[1],
                  range(data$bv_mean)[2],
                  length = n_bins)
    bv_int <- findInterval(sort(data$bv_mean), vec = breaks)
    bv_count <- sapply(1:n_bins, function(i) sum(bv_int == i))
    x_int <- findInterval(df$x, vec = breaks)
    scaling <- max(bv_count) / max(df$y_samp)
    df$hist_height <- bv_count[x_int] / scaling
  }

  plot <- ggplot(df, aes(x = x)) +
    # Transparent lines for posterior samples
    geom_line(aes(y = y_samp,
                  group = sample,
                  color = "Posterior samples",
                  linetype = "Posterior samples"),
              alpha = 0.01,
              linewidth = 0.5 * lw) +
    # Posterior mean
    geom_line(aes(y = y_mean,
                  color = "Posterior mean",
                  linetype = "Posterior mean"),
              linewidth = 1 * lw) +
    # Posterior 95% CI
    geom_line(aes(y = y_lower, color = "95% CI", linetype = "95% CI"),
              linewidth = 0.5 * lw) +
    geom_line(aes(y = y_upper, color = "95% CI", linetype = "95% CI"),
              linewidth = 0.5 * lw) +
    # Adding a title and axis labels
    labs(x = xlab,
         y = ylab,
         title = title,
         color = "",
         linetype = "") + # Combine legends
    # Minimal theme for clean appearance
    theme_minimal(base_size = bs) +
    # Customize the color and linetype scales
    scale_color_manual(values = c("Posterior mean" = "dodgerblue2",
                                  "95% CI" = "darkred",
                                  "Posterior samples" = "black")) +
    scale_linetype_manual(values = c("Posterior mean" = "solid",
                                     "95% CI" = "dashed",
                                     "Posterior samples" = "solid")) +
    # Ensure the correct legend appearance
    guides(color = guide_legend(
      override.aes = list(
        # Match transparency for samples, full for others
        alpha = c(1, 1, 0.1),
        # Make legend dashed looked like in plot
        linewidth = lw * c(0.5, 1, 0.5))),
      linetype = guide_legend(override.aes = list(
        # Correct dashing in legend
        linetype = c("dashed", "solid", "solid")))) +
    theme(legend.position = c(leg.x, 0.9),
          panel.grid = element_blank(),
          panel.border = element_rect(fill = NA),
          legend.background = element_blank(),
          legend.box.background = element_rect(colour = "black"),
          legend.spacing.y = unit(0, "mm"),
          legend.title = element_blank(),
          plot.title    = element_blank(),
          plot.subtitle = element_blank(),
          plot.caption  = element_blank()) +
    scale_x_continuous(expand = c(0, 0)) +
    scale_y_continuous(limits = range(c(df$y_upper, df$y_mean, df$y_lower)),
                       # 10% padding each side (default is 0.05):
                       expand = expansion(mult = 0.10),
                       oob = scales::oob_keep)

  if (!is.null(data)) {
    plot <- plot +
      geom_ribbon(aes(ymin = 0, ymax = hist_height),
                  alpha = 0.25,
                  fill = "red") +
      # If using this again: fix that, avoid that this scale_y_continuous
      # overwrites the above
      scale_y_continuous(
        name = ylab,
        # Add a second y-axis
        sec.axis = sec_axis(trans = ~ . * scaling,
                            name = "Number of individuals",
                            labels = function(x) {
                              ifelse(x >= 0, as.character(x), "")
                            })) # +
    # guides(alpha = guide_legend(title = waiver(),
    #                             label = "Number of individuals"))
  }
  plot
}

plot_fixed_eff_coefs <- function(samp_df, subtit) {

  labs <- c(alpha = "Intercept",
            alpha_zi = "gamma[0]",
            beta_bv = "beta[g[i]]",
            beta_bv2 = "beta[g[i]^2]",
            beta_co_count_dam = "beta[dam~ACC[i]]",
            beta_co_count_dam2 = "beta[dam~ACC[i]^2]",
            beta_co_count_sire = "beta[sire~ACC[i]]",
            beta_co_count_sire2 = "beta[sire~ACC[i]^2]",
            beta_co_count_parsum = "beta[PS~ACC[i]]",
            beta_co_count_parsum2 = "beta[PS~ACC[i]^2]",
            beta_age_q1 = "beta[age]",
            beta_age_q2 = "beta[age^2]",
            beta_f = "beta['F'['ROH']]",
            beta_hatch_doy = "beta[hatch~date]",
            beta_hatch_doy2 = "beta[hatch~date^2]",
            beta_first_dna_age = "beta[first~dna~age]")

  if (!is.null(samp_df$alpha_zi_smooth)) {
    samp_df$alpha_zi <- samp_df$alpha_zi_smooth
    samp_df$alpha_zi_smooth <- NULL
  }

  color_scheme_set("darkgray")

  mcmc_dens(
    samp_df,
    regex_pars = "^(alph|bet)",
    facet_args = list(ncol = 2,
                      labeller = as_labeller(labs, default = label_parsed))) +
    ggtitle(label = "Intercept and fixed effect coefficients",
            subtitle = subtit) +
    theme(plot.background = element_rect(color = "black",
                                         linewidth = 0.3,
                                         fill = "white"))
}

plot_rand_eff_sd <- function(samp_df, subtit) {

  labels <- list(sigma_ll = bquote(sigma[Last~location]),
                 sigma_ye = bquote(sigma[Year]),
                 sigma_y = bquote(sigma[Year]),
                 sigma_id = bquote(sigma[ID]),
                 sigma_dam = bquote(sigma[Dam]),
                 sigma_sire = bquote(sigma[Sire]),
                 sigma_hi = bquote(sigma[Hatch~island]),
                 sigma_hy = bquote(sigma[Hatch~year]),
                 sigma_clutch_ID = bquote(sigma[Clutch~ID]),
                 sigma_clutch = bquote(sigma[Clutch~ID]),
                 sigma_ringnr = bquote(sigma[ID]))

  color_scheme_set("darkgray")

  mcmc_areas(samp_df,
             regex_pars = "sigma_.+",
             prob_outer = 0.99, # how far the density goes
             prob = 0.95, # how far the shading goes
             area_method = "equal height",
             border_size = 0.6) +
    scale_y_discrete(labels = labels,
                     expand = expansion(add = c(0.1, 0))) +
    ggtitle(label = "Random effect standard deviations",
            subtitle = subtit)
}

plot_levels <- function(samp_df, tit, subtit, dat, samp_colname, num_col, dat_col, isl) {

  if ("recruit" %in% colnames(dat)) {
    samp_colname <- samp_colname[2]
    num_col <- num_col[2]
    dat_col <- dat_col[2]
    tit <- tit[2]
  } else {
    samp_colname <- samp_colname[1]
    num_col <- num_col[1]
    dat_col <- dat_col[1]
    tit <- tit[1]
  }

  # Lookup match between numerical year indices and actual years
  cols <- grep(paste0("^", samp_colname), colnames(samp_df), value = TRUE)
  idx <- as.integer(sub(paste0("^", samp_colname, ".([0-9]+)"), "\\1", cols))
  rows <- match(idx, getElement(dat, num_col))
  labs <- getElement(dat[rows, ], dat_col)

  # Subset to ye columns only
  samp_ss <- samp_df[, cols]
  rm(samp_df)
  gc()

  if (isl) {
    isl_map <- setNames(c("Nesøy", "Myken", "Træna", "Selvær", "Gjerøy",
                          "Hestmannøy", "Indre Kvarøy", "Lovund", "Sleneset",
                          "Aldra", "Lurøy", "Onøy"),
                        c(20, 22, 23, 24, 26, 27, 28, 34, 35, 38, 331, 332))
    labs <- isl_map[as.character(labs)]
  }

  # Rename columns
  colnames(samp_ss) <- labs

  # Chronological order
  ord <- order(labs)
  samp_ss <- samp_ss[, ord, drop = FALSE]

  color_scheme_set("darkgray")

  mcmc_areas_ridges(samp_ss, prob = 0.95, prob_outer = 0.99) +
    ggtitle(label = tit, subtitle = subtit)
}

ggsave_path <- function(filename,
                        ...) {
  ggsave(filename, ...)
  filename
}

make_stan_data_adult <- function(data, gp_data, covmat) {

  # Make bv stats same order as ringnr, and give one entry per ind.
  bv_mean <- data$bv_mean[order(data$ringnr_num)][
    match(unique(data[order(data$ringnr_num)]$ringnr),
          data[order(data$ringnr_num)]$ringnr)]

  # All the same reordering that was done for bv_mean
  bv_covmat <- covmat[
    gp_data$id1, gp_data$id1][
      match(data$ringnr, gp_data$id_red),
      match(data$ringnr, gp_data$id_red)][
        order(data$ringnr_num), order(data$ringnr_num)][
          match(unique(data[order(data$ringnr_num)]$ringnr),
                data[order(data$ringnr_num)]$ringnr),
          match(unique(data[order(data$ringnr_num)]$ringnr),
                data[order(data$ringnr_num)]$ringnr)]

  # sample, and add repeats
  bv_std_vec <- rmvnorm(1e4, bv_mean, bv_covmat)[, data$ringnr_num]

  list(N = nrow(data),
       sex = data$sex,
       N_ll = max(data$ll_num),
       N_ye = max(data$y_num),
       N_id = max(data$ringnr_num),
       ye_idx = data$y_num,
       ll_idx = data$ll_num,
       id_idx = data$ringnr_num,
       bv_mean = bv_mean,
       bv_covmat = bv_covmat,
       bv_covmat_chol = t(chol(bv_covmat)), # pre-multiply this with z-vec
       sum_recruit = data$sum_recruit,
       sum_recruit_log_mean = log(mean(data$sum_recruit)),
       survival = data$survival,
       age = data$age,
       age_q1 = poly(data$age, degree = 2)[, 1],
       age_q2 = poly(data$age, degree = 2)[, 2],
       f = data$froh,
       bv_mean_std = mean(apply(bv_std_vec, 2, mean)),
       bv_sd_std = mean(apply(bv_std_vec, 2, sd)),
       co_n = data$co_n,
       co_meas = data$co_meas,
       beta_prior_sd_ars = 0.2,
       exp_rate_ars = 1 / 0.2,
       beta_prior_sd_surv = 0.5,
       exp_rate_surv = 1 / 0.5,
       beta_zi_prior_sd = 1.25,
       alpha_zi_prior_mean = 0,
       # Intercept mean prior is logit of mean annual survival rate
       alpha_prior_mean_surv = qlogis(mean(data$survival)),
       # Intercept mean prior is log-mean of non-zero counts
       alpha_prior_mean_ars = log(mean(data$sum_recruit[data$sum_recruit != 0]))
  )
}

make_stan_data_parent <- function(data, gp_data, covmat) {

  # Make bv stats same order as ringnr, and give one entry per parent
  bv_mean <- data$bv_mean[order(data$parent_num)][
    match(unique(data[order(data$parent_num)]$parent),
          data[order(data$parent_num)]$parent)]

  # All the same reordering that was done for bv_mean
  bv_covmat <- covmat[
    gp_data$id1, gp_data$id1][
      match(data$parent, gp_data$id_red),
      match(data$parent, gp_data$id_red)][
        order(data$parent_num), order(data$parent_num)][
          match(unique(data[order(data$parent_num)]$parent),
                data[order(data$parent_num)]$parent),
          match(unique(data[order(data$parent_num)]$parent),
                data[order(data$parent_num)]$parent)]

  # sample, and add repeats
  bv_std_vec <- rmvnorm(1e4, bv_mean, bv_covmat)[, data$parent_num]

  list(N = nrow(data),
       sex = data$sex,
       N_ll = max(data$ll_num),
       N_ye = max(data$y_num),
       N_id = max(data$ringnr_num),
       N_par = max(data$parent_num),
       N_dam = max(data$dam_num),
       N_sire = max(data$sire_num),
       ye_idx = data$y_num,
       ll_idx = data$ll_num,
       id_idx = data$ringnr_num,
       par_idx = data$parent_num,
       dam_idx = data$dam_num,
       sire_idx = data$sire_num,
       id_to_par_idx = data$parent_num[match(seq_len(max(data$ringnr_num)),
                                             data$ringnr_num)],
       bv_mean = bv_mean,
       bv_covmat = bv_covmat,
       bv_covmat_chol = t(chol(bv_covmat)), # pre-multiply this with z-vec
       sum_recruit = data$sum_recruit,
       sum_recruit_log_mean = log(mean(data$sum_recruit)),
       survival = data$survival,
       survival_logit_mean = log(1 / (1 / mean(data$survival) - 1)),
       age = data$age,
       age_q1 = poly(data$age, degree = 2)[, 1],
       age_q2 = poly(data$age, degree = 2)[, 2],
       f = data$froh,
       bv_mean_std = mean(apply(bv_std_vec, 2, mean)),
       bv_sd_std = mean(apply(bv_std_vec, 2, sd)),
       co_n = data$co_n,
       co_meas = data$co_meas,
       beta_prior_sd_ars = 0.2,
       exp_rate_ars = 1 / 0.2,
       beta_prior_sd_surv = 0.5,
       exp_rate_surv = 1 / 0.5,
       beta_zi_prior_sd = 1.25,
       alpha_zi_prior_mean = 0,
       # Intercept mean prior is logit of mean annual survival rate
       alpha_prior_mean_surv = qlogis(mean(data$survival)),
       # Intercept mean prior is log-mean of non-zero counts
       alpha_prior_mean_ars = log(mean(data$sum_recruit[data$sum_recruit != 0])))
}

make_stan_data_nest <- function(data, gp_data, covmat) {

  # Make bv stats same order as ringnr, and give one entry per parent
  bv_mean <- data$bv_mean[order(data$parent_num)][
    match(unique(data[order(data$parent_num)]$parent),
          data[order(data$parent_num)]$parent)]

  # All the same reordering that was done for bv_mean
  bv_covmat <- covmat[
    gp_data$id1, gp_data$id1][
      match(data$parent, gp_data$id_red),
      match(data$parent, gp_data$id_red)][
        order(data$parent_num), order(data$parent_num)][
          match(unique(data[order(data$parent_num)]$parent),
                data[order(data$parent_num)]$parent),
          match(unique(data[order(data$parent_num)]$parent),
                data[order(data$parent_num)]$parent)]

  # sample, and add repeats
  bv_std_vec <- rmvnorm(1e4, bv_mean, bv_covmat)[, data$parent_num]

  list(N = nrow(data),
       N_hi = max(data$hi_num),
       N_hy = max(data$hy_num),
       N_id = max(data$ringnr_num),
       N_par = max(data$parent_num),
       N_dam = max(data$dam_num),
       N_sire = max(data$sire_num),
       N_clutch = max(data$clutch_ID_num),
       hi_idx = data$hi_num,
       hy_idx = data$hy_num,
       id_idx = data$ringnr_num,
       par_idx = data$parent_num,
       dam_idx = data$dam_num,
       sire_idx = data$sire_num,
       clutch_idx = data$clutch_ID_num,
       bv_mean = bv_mean,
       bv_covmat = bv_covmat,
       bv_covmat_chol = t(chol(bv_covmat)), # pre-multiply this with z-vec
       recruit = data$recruit,
       # Intercept mean prior is logit of mean recruit rate
       alpha_prior_mean_nestling = qlogis(mean(data$recruit)),
       f = data$froh,
       bv_mean_std = mean(apply(bv_std_vec, 2, mean)),
       bv_sd_std = mean(apply(bv_std_vec, 2, sd)),
       co_n = data$co_n,
       hatch_doy = data$hatch_doy,
       chick_age = data$chick_age,
       first_dna_age = data$first_dna_age,
       co_meas = data$co_meas,
       beta_prior_sd_ars = 0.2,
       exp_rate_ars = 1 / 0.2,
       beta_prior_sd_surv = 0.5,
       exp_rate_surv = 1 / 0.5)
}

make_stan_data_n2 <- function(data, gp_data, covmat) {

  # Make bv stats same order as ringnr, and give one entry per ind.
  bv_mean <- data$bv_mean[order(data$ringnr_num)][
    match(unique(data[order(data$ringnr_num)]$ringnr),
          data[order(data$ringnr_num)]$ringnr)]

  # All the same reordering that was done for bv_mean
  bv_covmat <- covmat[
    gp_data$id1, gp_data$id1][
      match(data$ringnr, gp_data$id_red),
      match(data$ringnr, gp_data$id_red)][
        order(data$ringnr_num), order(data$ringnr_num)][
          match(unique(data[order(data$ringnr_num)]$ringnr),
                data[order(data$ringnr_num)]$ringnr),
          match(unique(data[order(data$ringnr_num)]$ringnr),
                data[order(data$ringnr_num)]$ringnr)]

  # sample, and add repeats
  bv_std_vec <- rmvnorm(1e4, bv_mean, bv_covmat)[, data$ringnr_num]

  list(N = nrow(data),
       N_hi = max(data$hi_num),
       N_hy = max(data$hy_num),
       N_id = max(data$ringnr_num),
       N_dam = max(data$dam_num),
       N_sire = max(data$sire_num),
       N_clutch = max(data$clutch_ID_num),
       hi_idx = data$hi_num,
       hy_idx = data$hy_num,
       id_idx = data$ringnr_num,
       dam_idx = data$dam_num,
       sire_idx = data$sire_num,
       clutch_idx = data$clutch_ID_num,
       bv_mean = bv_mean,
       bv_covmat = bv_covmat,
       bv_covmat_chol = t(chol(bv_covmat)), # pre-multiply this with z-vec
       recruit = data$recruit,
       # Intercept mean prior is logit of mean recruit rate
       alpha_prior_mean_nestling = qlogis(mean(data$recruit)),
       f = data$froh,
       bv_mean_std = mean(apply(bv_std_vec, 2, mean)),
       bv_sd_std = mean(apply(bv_std_vec, 2, sd)),
       co_n = data$co_n,
       hatch_doy = data$hatch_doy,
       chick_age = data$chick_age,
       first_dna_age = data$first_dna_age,
       co_meas = data$co_meas,
       beta_prior_sd_ars = 0.2,
       exp_rate_ars = 1 / 0.2,
       beta_prior_sd_surv = 0.5,
       exp_rate_surv = 1 / 0.5)
}

permute_data <- function(dat) {

  n <- length(dat$bv_mean)
  scram <- sample(n)

  dat$bv_mean <- dat$bv_mean[scram]
  dat$bv_covmat <- dat$bv_covmat[scram, scram]
  dat$bv_covmat_chol = t(chol(dat$bv_covmat))

  dat
}

stat_disp <- function(y) {
  (var(y) * (length(y) - 1) / length(y)) / mean(y)
}

stat_disp_nz <- function(y) {
  y_nz <- y[y != 0]
  if (length(y_nz) < 2) return(NA_real_)
  (var(y_nz) * (length(y_nz) - 1) / length(y_nz)) / mean(y_nz)
}

p_two_sided <- function(y, yrep, stat_func) {
  s_obs <- stat_func(y)
  s_rep <- apply(yrep, 1, stat_func)
  s_center <- mean(s_rep, na.rm = TRUE)
  mean(abs(s_rep - s_center) >= abs(s_obs - s_center))
}

ppc_ars <- function(dat, samp) {

  y <- dat$sum_recruit
  ll_i <- dat$ll_num
  ye_i <- dat$ye_num
  id_i <- dat$ringnr_num
  yrep <- samp$y_rep

  list(mean = ppc_stat(y, yrep),
       sd = ppc_stat(y, yrep, stat = "sd"),
       overdisp = ppc_stat(y, yrep, stat = stat_disp),
       overdisp_nonzero = ppc_stat(y, yrep, stat = stat_disp_nz),
       # zeros = ppc_stat(y, yrep, stat = function(y) mean(y == 0)),
       # ones = ppc_stat(y, yrep, stat = function(y) mean(y == 1)),
       # twos = ppc_stat(y, yrep, stat = function(y) mean(y == 2)),
       # threes = ppc_stat(y, yrep, stat = function(y) mean(y == 3)),
       # fours = ppc_stat(y, yrep, stat = function(y) mean(y == 4)),
       # fives = ppc_stat(y, yrep, stat = function(y) mean(y == 5)),
       # sixes = ppc_stat(y, yrep, stat = function(y) mean(y == 6)),
       # sevens = ppc_stat(y, yrep, stat = function(y) mean(y == 7)),
       # eights = ppc_stat(y, yrep, stat = function(y) mean(y == 8)),
       bar = ppc_bars(y, yrep),
       rootogram = ppc_rootogram(y, yrep, style = "discrete"),
       # Tail checks
       max_stat  = ppc_stat(y, yrep, stat = max),
       q95_stat  = ppc_stat(y, yrep, stat = function(y) quantile(y, 0.95)),
       prop_gt5 = ppc_stat(y, yrep, stat = function(y) mean(y > 5)),
       # ll checks
       zeros_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 0)),
       ones_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 1)),
       twos_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 2)),
       threes_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 3)),
       fours_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 4)),
       fives_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 5)),
       sixes_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 6)),
       sevens_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 7)),
       eights_ll = ppc_stat_grouped(y, yrep, ll_i, stat = function(y) mean(y == 8)),
       sd_ll = ppc_stat_grouped(y, yrep, ll_i, stat = "sd"),
       disp_ll = ppc_stat_grouped(y, yrep, ll_i, stat = stat_disp),
       # ye checks
       zeros_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 0)),
       ones_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 1)),
       twos_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 2)),
       threes_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 3)),
       fours_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 4)),
       fives_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 5)),
       sixes_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 6)),
       sevens_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 7)),
       eights_ye = ppc_stat_grouped(y, yrep, ye_i, stat = function(y) mean(y == 8)),
       sd_ye = ppc_stat_grouped(y, yrep, ye_i, stat = "sd"),
       disp_ye = ppc_stat_grouped(y, yrep, ye_i, stat = stat_disp),
       # Manual computation of Bayesian p-values
       p_mean = p_two_sided(y, yrep, stat_func = mean),
       p_sd = p_two_sided(y, yrep, stat_func = sd),
       p_zeros = p_two_sided(y, yrep, stat_func = function(y) mean(y == 0)),
       p_disp = p_two_sided(y, yrep, stat_func = stat_disp),
       p_disp_nz = p_two_sided(y, yrep, stat_func = stat_disp_nz),
       p_max = p_two_sided(y, yrep, stat_func = max))
}

ppc_surv <- function(dat, samp) {

  y <- dat$survival
  yrep <- samp$y_rep
  ll_i <- dat$ll_num
  ye_i <- dat$y_num
  id_i <- dat$ringnr_num

  list(bar = ppc_bars(y, yrep),
       bar_ll = ppc_bars_grouped(y, yrep, group = ll_i),
       bar_ye = ppc_bars_grouped(y, yrep, group = ye_i),
       bar_longlife = ppc_bars_grouped(
         # an ind with long lifespan
         y, yrep, group = factor(tapply(y, factor(id_i), length)[id_i] > 2)),
       # Don't need sd, as it is linked directly to mean
       mean = ppc_stat(y, yrep, stat = mean),
       mean_ll = ppc_stat_grouped(y, yrep, group = ll_i, stat = mean),
       mean_ye = ppc_stat_grouped(y, yrep, group = ye_i, stat = mean),
       p_mean = p_two_sided(y, yrep, stat_func = mean))
}

ppc_nest <- function(dat, samp) {

  y <- dat$recruit
  yrep <- samp$y_rep
  hi_i <- dat$hi_num
  hy_i <- dat$hy_num

  list(bar = ppc_bars(y, yrep),
       bar_hi = ppc_bars_grouped(y, yrep, group = hi_i),
       bar_hy = ppc_bars_grouped(y, yrep, group = hy_i),
       # Don't need sd, as it is linked directly to mean
       mean = ppc_stat(y, yrep, stat = mean),
       mean_hi = ppc_stat_grouped(y, yrep, group = hi_i, stat = mean),
       mean_hy = ppc_stat_grouped(y, yrep, group = hy_i, stat = mean),
       p_mean = p_two_sided(y, yrep, stat_func = mean))
}

inla_bv_covmat <- function(model, n_samp = 1e4, ncores) {

  covmat <- INLA::inla.posterior.sample(n = n_samp,
                                        result = model,
                                        add.names = FALSE,
                                        num.threads = ncores) %>%
    INLA::inla.posterior.sample.eval(fun = function() id1) %>%
    t() %>%
    cov()
  # Same order as pheno_data
  covmat[order(model$summary.random$id1$ID),
         order(model$summary.random$id1$ID)]
}

test_mvnorm <- function(model, n_samp = 5e3, ncores = 8) {

  INLA::inla.posterior.sample(n = n_samp,
                              result = model,
                              add.names = FALSE,
                              num.threads = ncores) %>%
    INLA::inla.posterior.sample.eval(fun = function() id1) %>%
    t() -> samps

  # Any linear combination is normal iff mult. var. norm.
  n_test <- 1e2
  test_res <- list()
  for (i in seq_len(n_test)) {
    a <- rnorm(n = ncol(samps)) # lin. comb. weights
    (samps %*% a) %>% as.numeric() %>% shapiro.test() -> res
    test_res <- c(test_res, res)
  }
  test_res
}

make_sim_bv_plot <- function(summ,
                             sim_data) {

  y <- summ %>%
    `[`(grepl(x = rownames(.), pattern = "bv_lat"), "mean")

  if ("parent" %in% colnames(sim_data[[1]])) {
    x <- sim_data %>%
      (function(dat) {
        dat <- dat[[1]]
        dat %>%
          `$`("bv_true") %>%
          `[`(order(dat$parent_num)) %>%
          `[`(match(unique(dat[order(dat$parent_num)]$parent),
                    dat[order(dat$parent_num)]$parent))
      })
  } else {
    x <- sim_data %>%
      (function(dat) {
        dat <- dat[[1]]
        dat %>%
          `$`("bv_true") %>%
          `[`(order(dat$ringnr_num)) %>%
          `[`(match(unique(dat[order(dat$ringnr_num)]$ringnr),
                    dat[order(dat$ringnr_num)]$ringnr))
      })
  }

  ggplot(mapping = aes(x = x, y = y)) +
    geom_point(pch = 16) +
    xlab("true bv") +
    ylab ("posterior mean bv") +
    stat_smooth(formula = y ~ x, method = "lm") +
    geom_abline(slope = 1, intercept = 0) +
    theme_minimal() +
    coord_fixed(ratio = 1) +
    scale_x_continuous(limits = range(x, y)) +
    scale_y_continuous(limits = range(x, y)) +
    theme(panel.border = element_rect(fill = NA),
          panel.grid.minor = element_blank())
}

x_axis_fun_co_count_parsum <- function(dat, np) {
  seq(min(dat$co_count_parsum, na.rm = TRUE),
      max(dat$co_count_parsum, na.rm = TRUE),
      len = np)
}
x_axis_fun_co_count_sire <- function(dat, np) {
  seq(min(dat$co_count_sire, na.rm = TRUE),
      max(dat$co_count_sire, na.rm = TRUE),
      len = np)
}
x_axis_fun_co_count_dam <- function(dat, np) {
  seq(min(dat$co_count_dam, na.rm = TRUE),
      max(dat$co_count_dam, na.rm = TRUE),
      len = np)
}
x_axis_fun_bv <- function(dat, np) {
  seq(min(dat$bv_mean), max(dat$bv_mean), len = np)
}
x_axis_fun_age <- function(dat, np) {
  if (is.null(dat$age))
    return(rep(0, np))
  seq(min(dat$age), max(dat$age), len = np)
}
x_axis_fun_f <- function(dat, np) seq(min(dat$froh), max(dat$froh), len = np)
x_axis_fun_hatch_doy <- function(dat, np) {
  if (is.null(dat$hatch_doy))
    return(rep(0, np))
  seq(min(dat$hatch_doy), max(dat$hatch_doy), len = np)
}
x_axis_fun_first_dna_age <- function(dat, np) {
  if (is.null(dat$first_dna_age))
    return(rep(0, np))
  seq(min(dat$first_dna_age), max(dat$first_dna_age), len = np)
}
x_axis_fun_co_n <- function(dat, np) seq(min(dat$co_n), max(dat$co_n), len = np)

marg_eff_fun_co_count_parsum <- function(x, dat, samp, ns) {
  samp$beta_co_count_parsum + 2 * samp$beta_co_count_parsum2 * x
}
marg_eff_fun_co_count_sire <- function(x, dat, samp, ns) {
  samp$beta_co_count_sire + 2 * samp$beta_co_count_sire2 * x
}
marg_eff_fun_co_count_dam <- function(x, dat, samp, ns) {
  samp$beta_co_count_dam + 2 * samp$beta_co_count_dam2 * x
}
marg_eff_fun_bv <- function(x, dat, samp, ns) {
  samp$beta_bv + 2 * samp$beta_bv2 * x
}
marg_eff_fun_age <- function(x, dat, samp, ns) {
  if (is.null(dat$age))
    return(rep(0, ns))
  poly(dat$age, degree = 2) %>% attr("coef") -> cc
  alpha <- cc$alpha
  norm2 <- cc$norm2
  samp$beta_age_q1 / sqrt(norm2[3]) +
    (2 * x - (alpha[1] + alpha[2])) / sqrt(norm2[4]) * samp$beta_age_q2
}
marg_eff_fun_f <- function(x, dat, samp, ns) samp$beta_f
marg_eff_fun_hatch_doy <- function(x, dat, samp, ns) {
  if (is.null(dat$hatch_doy))
    return(rep(0, ns))
  samp$beta_hatch_doy + 2 * samp$beta_hatch_doy2 * x
}
marg_eff_fun_first_dna_age <- function(x, dat, samp, ns) {
  if (is.null(dat$first_dna_age))
    return(rep(0, ns))
  samp$beta_first_dna_age
}
marg_eff_fun_co_n <- function(x, dat, samp, ns) samp$beta_co_n

avg_fun_alpha <- function(dat, np) rep(1, np)
avg_fun_co_count_parsum <- function(dat, np) {
  rep(mean(dat$co_count_parsum, na.rm = TRUE), np)
}
avg_fun_co_count_parsum2 <- function(dat, np) {
  rep(mean(dat$co_count_parsum, na.rm = TRUE), np)^2
}
avg_fun_co_count_sire <- function(dat, np) {
  rep(mean(dat$co_count_sire, na.rm = TRUE), np)
}
avg_fun_co_count_sire2 <- function(dat, np) {
  rep(mean(dat$co_count_sire, na.rm = TRUE), np)^2
}
avg_fun_co_count_dam <- function(dat, np) {
  rep(mean(dat$co_count_dam, na.rm = TRUE), np)
}
avg_fun_co_count_dam2 <- function(dat, np) {
  rep(mean(dat$co_count_dam, na.rm = TRUE), np)^2
}
avg_fun_bv <- function(dat, np) rep(mean(dat$bv_mean), np)
avg_fun_bv2 <- function(dat, np) rep(mean(dat$bv_mean), np)^2
avg_fun_age_q1 <- function(dat, np) {
  if (is.null(dat$age))
    return(rep(0, np))
  predict(poly(dat$age, degree = 2), newdata = mean(dat$age))[, 1] %>% rep(np)
}
avg_fun_age_q2 <- function(dat, np) {
  if (is.null(dat$age))
    return(rep(0, np))
  predict(poly(dat$age, degree = 2), newdata = mean(dat$age))[, 2] %>% rep(np)
}
avg_fun_f <- function(dat, np) rep(mean(dat$froh), np)
avg_fun_hatch_doy <- function(dat, np) {
  if (is.null(dat$hatch_doy))
    return(rep(0, np))
  rep(mean(dat$hatch_doy), np)
}
avg_fun_hatch_doy2 <- function(dat, np) {
  if (is.null(dat$hatch_doy))
    return(rep(0, np))
  rep(mean(dat$hatch_doy), np)^2
}
avg_fun_first_dna_age <- function(dat, np) {
  if (is.null(dat$first_dna_age))
    return(rep(0, np))
  rep(mean(dat$first_dna_age), np)
}
avg_fun_co_n <- function(dat, np) rep(mean(dat$co_n), np)

pred_fun_co_count_parsum <- function(dat, np) {
  seq(min(dat$co_count_parsum, na.rm = TRUE),
      max(dat$co_count_parsum, na.rm = TRUE),
      length.out = np)
}
pred_fun_co_count_parsum2 <- function(dat, np) {
  seq(min(dat$co_count_parsum, na.rm = TRUE),
      max(dat$co_count_parsum, na.rm = TRUE),
      length.out = np)^2
}
pred_fun_co_count_sire <- function(dat, np) {
  seq(min(dat$co_count_sire, na.rm = TRUE),
      max(dat$co_count_sire, na.rm = TRUE),
      length.out = np)
}
pred_fun_co_count_sire2 <- function(dat, np) {
  seq(min(dat$co_count_sire, na.rm = TRUE),
      max(dat$co_count_sire, na.rm = TRUE),
      length.out = np)^2
}
pred_fun_co_count_dam <- function(dat, np) {
  seq(min(dat$co_count_dam, na.rm = TRUE),
      max(dat$co_count_dam, na.rm = TRUE),
      length.out = np)
}
pred_fun_co_count_dam2 <- function(dat, np) {
  seq(min(dat$co_count_dam, na.rm = TRUE),
      max(dat$co_count_dam, na.rm = TRUE),
      length.out = np)^2
}
pred_fun_bv <- function(dat, np) {
  seq(min(dat$bv_mean), max(dat$bv_mean), length.out = np)
}
pred_fun_bv2 <- function(dat, np) {
  seq(min(dat$bv_mean), max(dat$bv_mean), length.out = np)^2
}
pred_fun_age_q1 <- function(dat, np) {
  if (is.null(dat$age))
    return(rep(0, np))
  seq(min(dat$age), max(dat$age), length.out = np) %>%
    predict(poly(dat$age, degree = 2), newdata = .) %>%
    `[`(, 1)
}
pred_fun_age_q2 <- function(dat, np) {
  if (is.null(dat$age))
    return(rep(0, np))
  seq(min(dat$age), max(dat$age), length.out = np) %>%
    predict(poly(dat$age, degree = 2), newdata = .) %>%
    `[`(, 2)
}
pred_fun_f <- function(dat, np) seq(min(dat$froh), max(dat$froh), len = np)
pred_fun_hatch_doy <- function(dat, np) {
  if (is.null(dat$hatch_doy))
    return(rep(0, np))
  seq(min(dat$hatch_doy), max(dat$hatch_doy), len = np)
}
pred_fun_hatch_doy2 <- function(dat, np) {
  if (is.null(dat$hatch_doy))
    return(rep(0, np))
  seq(min(dat$hatch_doy), max(dat$hatch_doy), len = np)^2
}
pred_fun_first_dna_age <- function(dat, np) {
  if (is.null(dat$first_dna_age))
    return(rep(0, np))
  seq(min(dat$first_dna_age), max(dat$first_dna_age), len = np)
}
pred_fun_co_n <- function(dat, np) seq(min(dat$co_n), max(dat$co_n), len = np)


make_zip_preds_and_marg <- function(data,
                                    samp,
                                    pred_info,
                                    n_plot = 200) {

  n_samp <- length(samp[[1]])

  pred_val <- lapply(pred_info$action, function(fun) {
    fun(dat = data, np = n_plot)
  })
  x_ax <- (pred_info$x_axis_fun)(dat = data, np = n_plot)

  pred <- zinf_pred <- array(0, dim = c(n_samp, n_plot))

  if (is.null(data$hatch_doy))
    samp["beta_hatch_doy"] <- samp["beta_hatch_doy2"] <- list(rep(0, n_samp))
  if (is.null(data$first_dna_age))
    samp["beta_first_dna_age"] <- list(rep(0, n_samp))

  for (i in seq_len(n_samp)) {
    for (j in seq_len(n_plot)) {
      for (k in seq_along(pred_info$coef_name)) {
        pred[i, j] <- pred[i, j] +
          samp[pred_info$coef_name[k]][[1]][i] *
          pred_val[[k]][j]
      }
      # Inverse logit to get probability
      zinf_pred[i, j] <- plogis(samp$alpha_zi[i])
    }
  }
  count_pred <- exp(pred)
  y_pred <- count_pred * (1 - zinf_pred)

  df_count <- samp_plot_df(y = count_pred, x = x_ax, n_samp = n_samp)
  df_zinf <- samp_plot_df(y = zinf_pred, x = x_ax, n_samp = n_samp)
  df_pred <- samp_plot_df(y = y_pred, x = x_ax, n_samp = n_samp)

  marg_count <- sapply(x_ax,
                       pred_info$marg_eff_fun,
                       dat = data,
                       samp = samp,
                       ns = n_samp) *
    count_pred
  marg_zinf <- matrix(0, nrow = n_samp, ncol = n_plot)
  marg_pred <- marg_count * (1 - zinf_pred)

  df_marg_count <- samp_plot_df(y = marg_count, x = x_ax, n_samp = n_samp)
  df_marg_zinf <- samp_plot_df(y = marg_zinf, x = x_ax, n_samp = n_samp)
  df_marg <- samp_plot_df(y = marg_pred, x = x_ax, n_samp = n_samp)

  lst(df_count, df_zinf, df_pred, df_marg_count, df_marg_zinf, df_marg)
}

make_logit_preds_and_marg <- function(data,
                                      samp,
                                      pred_info,
                                      n_plot = 200) {
  n_samp <- length(samp[[1]])
  pred_val <- lapply(pred_info$action, function(fun) {
    fun(dat = data, np = n_plot)
  })
  x_ax <- (pred_info$x_axis_fun)(dat = data, np = n_plot)
  predictor_samples <- array(0, dim = c(n_samp, n_plot))
  if (is.null(data$age))
    samp["beta_age_q1"] <- samp["beta_age_q2"] <- list(rep(0, n_samp))
  if (is.null(data$hatch_doy))
    samp["beta_hatch_doy"] <- samp["beta_hatch_doy2"] <- list(rep(0, n_samp))
  if (is.null(data$first_dna_age))
    samp["beta_first_dna_age"] <- list(rep(0, n_samp))

  for (i in seq_len(n_samp)) {
    for (j in seq_len(n_plot)) {
      for (k in seq_along(pred_info$coef_name)) {
        predictor_samples[i, j] <- predictor_samples[i, j] +
          samp[pred_info$coef_name[k]][[1]][i] *
          pred_val[[k]][j]
      }
    }
  }

  # Inverse logit to get probability
  pred_prob_samples <- plogis(predictor_samples)
  df_pred <- samp_plot_df(y = pred_prob_samples, x = x_ax, n_samp = n_samp)

  marg_effect <-
    sapply(x_ax, pred_info$marg_eff_fun, dat = data, samp = samp, ns = n_samp) *
    pred_prob_samples *
    (1 - pred_prob_samples)

  df_marg <- samp_plot_df(y = marg_effect, x = x_ax, n_samp = n_samp)

  lst(df_pred, df_marg)
}

plot_bv_out_vs_in <- function(stats, dat, idx_col = "id_idx") {
  bv_in <- dat$bv_mean
  bv_in_sd <- dat$bv_sd
  bv_stats <- stats[grepl(x = rownames(stats), pattern = "bv_lat"), ]
  bv_out <- bv_stats[, "mean"]
  bv_out_sd <- bv_stats[, "sd"]

  if ("par_idx" %in% names(dat)) {
    idx_col <- "par_idx"
  }

  co_meas <- dat$co_meas[!duplicated(dat[[idx_col]])]

  ggplot(mapping = aes(x = bv_in, y = bv_out, color = !co_meas)) +
    geom_point(size = 1, alpha = 0.6, stroke = 0) +
    # stat_smooth(formula = y ~ x, method = "lm", linewidth = 0.3) +
    geom_abline(slope = 1, intercept = 0, linewidth = 0.3) +
    theme_minimal() +
    # coord_fixed(ratio = 1) +
    xlab("Prior mean gACC") +
    ylab("Posterior mean gACC") +
    scale_x_continuous(limits = range(bv_in, bv_out)) +
    scale_y_continuous(limits = range(bv_in, bv_out)) +
    scale_colour_manual(name = "Imputed",
                        values = c("TRUE" = "#8C8C8C",
                                   "FALSE" = "#009E73")) +
    theme(panel.border = element_rect(fill = NA),
          panel.grid.minor = element_blank(),
          panel.grid.major = element_blank()) # +
  # geom_errorbar(mapping = aes(ymin = bv_out - bv_out_sd,
  #                             ymax = bv_out + bv_out_sd))
  # geom_errorbarh(mapping = aes(xmin = bv_in - bv_in_sd,
  #                              xmax = bv_in + bv_in_sd))
}

make_cv_test_sets <- function(analysis_inds,
                              num_folds = 10) {
  n <- length(analysis_inds)

  # Split individuals into n folds
  scrambled <- sample(n)
  folds <- cut(seq_len(n), num_folds)
  levels(folds) <- seq_len(num_folds)

  # Create list of test individuals in each fold
  lapply(1:num_folds, function(fo) {
    x <- analysis_inds[sort(scrambled[folds == fo])]
    attributes(x) <- list(fo = fo)
    x
  })
}

cv_acc_fun <- function(model, pheno_data, test_set, y) {

  pred_bv <- model$summary.random$id1$mean[order(model$summary.random$id1$ID)]
  # GP accuracy, with repeated genetic values
  pheno_data$pred_bv_rep <- pred_bv[pheno_data$id1]

  pheno_data %>%
    dplyr::filter(id_red %in% test_set) %>%
    with(cor(get(y), pred_bv_rep)) -> acc_unscaled

  # Assume va is similar in overall sample and just in test set
  INLA::inla.tmarginal(function(x) 1 / x,
                       model$marginals.hyperpar$`Precision for id1`) %>%
    INLA::inla.mmarginal() ->
    va

  lambda <- sqrt(va / var(getElement(pheno_data, y)))

  c("acc_unscaled" = acc_unscaled, "acc" = acc_unscaled / lambda)
}

dirfit_func_ars <- function(data) {
  hyperpar_var <- list(
    prec = list(initial = log(1),
                prior = "pc.prec",
                # sd, prob larger than sd
                param = c(0.6, 0.05),
                fixed = FALSE))

  effects_vec <- c("1",
                   "co_count_sire_scale",
                   "I(co_count_sire_scale^2)",
                   "co_count_dam_scale",
                   "I(co_count_dam_scale^2)",
                   "age_q1_scale",
                   "age_q2_scale",
                   "froh_scale",
                   "f(y_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ll_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ringnr_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(sire_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(dam_num, model = \"iid\", hyper = hyperpar_var)")

  inla_formula <- reformulate(effects_vec, response = "sum_recruit")

  # Prior mean for intercept is log-mean of non-zero counts
  intercept_mean_prior <- data %>%
    dplyr::filter(sum_recruit != 0) %>%
    dplyr::pull(sum_recruit) %>%
    mean() %>%
    log()

  inla(inla_formula,
       family = "zeroinflatedpoisson1",
       control.compute = list(config = TRUE),
       # Zero inf. intercept has N(0, 1.25^2) prior:
       control.family = list(hyper = list(theta = list(param = c(0, 1.25^(-2))))),
       control.fixed = control.fixed(
         mean.intercept = intercept_mean_prior,
         prec = list(default = 0.2^(-2),
                     `I(co_count_sire_scale^2)` = (0.2 / sqrt(2))^(-2),
                     `I(co_count_dam_scale^2)` = (0.2 / sqrt(2))^(-2)),
         prec.intercept = 0.2^(-2)),
       data = data, verbose = TRUE) %>%
    INLA::inla.rerun()
}

dirfit_func_as <- function(data) {
  hyperpar_var <- list(
    prec = list(initial = log(1),
                prior = "pc.prec",
                # sd, prob larger than sd
                param = c(1.5, 0.05),
                fixed = FALSE))

  effects_vec <- c("1",
                   "co_count_sire_scale",
                   "I(co_count_sire_scale^2)",
                   "co_count_dam_scale",
                   "I(co_count_dam_scale^2)",
                   "age_q1_scale",
                   "age_q2_scale",
                   "froh_scale",
                   "f(y_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ll_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ringnr_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(sire_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(dam_num, model = \"iid\", hyper = hyperpar_var)")

  inla_formula <- reformulate(effects_vec, response = "survival")

  # Prior mean for intercept is logit of annual survival rate
  intercept_mean_prior <- mean(data$survival) %>% qlogis()

  inla(inla_formula,
       family = "binomial",
       control.compute = list(config = TRUE),
       control.family = list(link = "logit"),
       control.fixed = control.fixed(
         mean.intercept = intercept_mean_prior,
         prec = list(default = 0.5^(-2),
                     `I(co_count_sire_scale^2)` = (0.5 / sqrt(2))^(-2),
                     `I(co_count_dam_scale^2)` = (0.5 / sqrt(2))^(-2)),
         prec.intercept = 0.5^(-2)),
       data = data,
       verbose = TRUE) %>%
    INLA::inla.rerun()
}

eval_func_ars <- function(..., ccs_mean, ccs_sd, ccd_mean, ccd_sd, aq1_mean,
                          aq1_sd, aq2_mean, aq2_sd, f_mean, f_sd) {
  c(alpha = Intercept -
      co_count_sire_scale * (ccs_mean / ccs_sd) +
      `I(co_count_sire_scale^2)` * (ccs_mean / ccs_sd)^2 -
      co_count_dam_scale * (ccd_mean / ccd_sd) +
      `I(co_count_dam_scale^2)` * (ccd_mean / ccd_sd)^2 -
      age_q1_scale * aq1_mean / aq1_sd -
      age_q2_scale * aq2_mean / aq2_sd -
      froh_scale * f_mean / f_sd,
    alpha_std = Intercept,
    beta_co_count_sire = co_count_sire_scale / ccs_sd -
      `I(co_count_sire_scale^2)` * 2 * ccs_mean / ccs_sd^2,
    beta_co_count_sire_std = co_count_sire_scale,
    beta_co_count_sire2 = `I(co_count_sire_scale^2)` / ccs_sd^2,
    beta_co_count_sire2_std = `I(co_count_sire_scale^2)`,
    beta_co_count_dam = co_count_dam_scale / ccd_sd -
      `I(co_count_dam_scale^2)` * 2 * ccd_mean / ccd_sd^2,
    beta_co_count_dam_std = co_count_dam_scale,
    beta_co_count_dam2 = `I(co_count_dam_scale^2)` / ccd_sd^2,
    beta_co_count_dam2_std = `I(co_count_dam_scale^2)`,
    beta_age_q1 = age_q1_scale / aq1_sd,
    beta_age_q1_std = age_q1_scale,
    beta_age_q2 = age_q2_scale / aq2_sd,
    beta_age_q2_std = age_q2_scale,
    beta_f = froh_scale / f_sd,
    beta_f_std = froh_scale,
    alpha_zi = qlogis(theta[1]), # THIS THETA IS THE PROBABILITY SINCE INTERN != TRUE
    ye. = y_num,
    ll. = ll_num)
}

eval_func_as <- function(..., ccs_mean, ccs_sd, ccd_mean, ccd_sd, aq1_mean,
                         aq1_sd, aq2_mean, aq2_sd, f_mean, f_sd) {
  c(alpha = Intercept -
      co_count_sire_scale * (ccs_mean / ccs_sd) +
      `I(co_count_sire_scale^2)` * (ccs_mean / ccs_sd)^2 -
      co_count_dam_scale * (ccd_mean / ccd_sd) +
      `I(co_count_dam_scale^2)` * (ccd_mean / ccd_sd)^2 -
      age_q1_scale * aq1_mean / aq1_sd -
      age_q2_scale * aq2_mean / aq2_sd -
      froh_scale * f_mean / f_sd,
    alpha_std = Intercept,
    beta_co_count_sire = co_count_sire_scale / ccs_sd -
      `I(co_count_sire_scale^2)` * 2 * ccs_mean / ccs_sd^2,
    beta_co_count_sire_std = co_count_sire_scale,
    beta_co_count_sire2 = `I(co_count_sire_scale^2)` / ccs_sd^2,
    beta_co_count_sire2_std = `I(co_count_sire_scale^2)`,
    beta_co_count_dam = co_count_dam_scale / ccd_sd -
      `I(co_count_dam_scale^2)` * 2 * ccd_mean / ccd_sd^2,
    beta_co_count_dam_std = co_count_dam_scale,
    beta_co_count_dam2 = `I(co_count_dam_scale^2)` / ccd_sd^2,
    beta_co_count_dam2_std = `I(co_count_dam_scale^2)`,
    beta_age_q1 = age_q1_scale / aq1_sd,
    beta_age_q1_std = age_q1_scale,
    beta_age_q2 = age_q2_scale / aq2_sd,
    beta_age_q2_std = age_q2_scale,
    beta_f = froh_scale / f_sd,
    beta_f_std = froh_scale,
    ye. = y_num,
    ll. = ll_num)
}

get_dirfit_samps_ars_as <- function(model, eval_func, data, n_samp = 4000) {

  inla_samps <- INLA::inla.posterior.sample(result = model,
                                            n = n_samp,
                                            add.names = FALSE)

  inla_samps_eval <-
    INLA::inla.posterior.sample.eval(
      samples = inla_samps,
      fun = eval_func,
      ccs_mean = attr(data$co_count_sire_scale, "scaled:center"),
      ccs_sd = attr(data$co_count_sire_scale, "scaled:scale"),
      ccd_mean = attr(data$co_count_dam_scale, "scaled:center"),
      ccd_sd = attr(data$co_count_dam_scale, "scaled:scale"),
      aq1_mean = attr(data$age_q1_scale, "scaled:center"),
      aq1_sd = attr(data$age_q1_scale, "scaled:scale"),
      aq2_mean = attr(data$age_q2_scale, "scaled:center"),
      aq2_sd = attr(data$age_q2_scale, "scaled:scale"),
      f_mean = attr(data$froh_scale, "scaled:center"),
      f_sd = attr(data$froh_scale, "scaled:scale"))

  # Convert larent-field samples to same format as stan samples
  lf_samps <- apply(inla_samps_eval, 1, function(x) x, simplify = FALSE)

  # Hyperparameter samples
  hyperpar_samps <- inla.hyperpar.sample(n = n_samp,
                                         result = model,
                                         improve.marginals = TRUE) %>%
    apply(MARGIN = 2, FUN = identity, simplify = FALSE)

  for (name in names(hyperpar_samps)) {
    if (grepl("^Pre", name)) {
      hyperpar_samps[[name]] <- hyperpar_samps[[name]]^(-1/2)
      new_name <- gsub("Precision for ([A-Za-z]+)_num", "sigma_\\1", x = name)
    } else {
      # zero-inflation PROBABILITY
      hyperpar_samps[[name]] <- qlogis(hyperpar_samps[[name]])
      new_name <- "alpha_zi_smooth"
    }
    names(hyperpar_samps)[names(hyperpar_samps) == name] <- new_name
  }

  c(lf_samps, hyperpar_samps)
}

dirfit_func_ns <- function(data) {
  hyperpar_var <- list(
    prec = list(initial = log(1),
                prior = "pc.prec",
                # sd, prob larger than sd
                param = c(1.5, 0.05),
                fixed = FALSE))

  effects_vec <- c("1",
                   "co_count_sire_scale",
                   "I(co_count_sire_scale^2)",
                   "co_count_dam_scale",
                   "I(co_count_dam_scale^2)",
                   "froh_scale",
                   "hatch_doy_scale",
                   "I(hatch_doy_scale^2)",
                   "first_dna_age_scale",
                   "f(hy_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(hi_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(clutch_ID_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(sire_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(dam_num, model = \"iid\", hyper = hyperpar_var)")

  inla_formula <- reformulate(effects_vec, response = "recruit")

  # Prior mean for intercept is logit of recruitment rate
  intercept_mean_prior <- mean(data$recruit) %>% qlogis()

  inla(inla_formula,
       family = "binomial",
       control.compute = list(config = TRUE),
       control.family = list(link = "logit"),
       control.fixed = control.fixed(
         mean.intercept = intercept_mean_prior,
         prec = list(default = 0.5^(-2),
                     `I(co_count_sire_scale^2)` = (0.5 / sqrt(2))^(-2),
                     `I(co_count_dam_scale^2)` = (0.5 / sqrt(2))^(-2),
                     `I(hatch_doy_scale^2)` = (0.5 / sqrt(2))^(-2)),
         prec.intercept = 0.5^(-2)),
       data = data,
       verbose = TRUE) %>%
    INLA::inla.rerun()
}

eval_func_ns <- function(..., ccs_mean, ccs_sd, ccd_mean, ccd_sd, f_mean, f_sd,
                         hd_mean, hd_sd, fda_mean, fda_sd) {
  c(alpha = Intercept -
      co_count_sire_scale * (ccs_mean / ccs_sd) +
      `I(co_count_sire_scale^2)` * (ccs_mean / ccs_sd)^2 -
      co_count_dam_scale * (ccd_mean / ccd_sd) +
      `I(co_count_dam_scale^2)` * (ccd_mean / ccd_sd)^2 -
      hatch_doy_scale * (hd_mean / hd_sd) +
      `I(hatch_doy_scale^2)` * (hd_mean / hd_sd)^2 -
      froh_scale * f_mean / f_sd -
      first_dna_age_scale * fda_mean / fda_sd,
    alpha_std = Intercept,
    beta_co_count_sire = co_count_sire_scale / ccs_sd -
      `I(co_count_sire_scale^2)` * 2 * ccs_mean / ccs_sd^2,
    beta_co_count_sire_std = co_count_sire_scale,
    beta_co_count_sire2 = `I(co_count_sire_scale^2)` / ccs_sd^2,
    beta_co_count_sire2_std = `I(co_count_sire_scale^2)`,
    beta_co_count_dam = co_count_dam_scale / ccd_sd -
      `I(co_count_dam_scale^2)` * 2 * ccd_mean / ccd_sd^2,
    beta_co_count_dam_std = co_count_dam_scale,
    beta_co_count_dam2 = `I(co_count_dam_scale^2)` / ccd_sd^2,
    beta_co_count_dam2_std = `I(co_count_dam_scale^2)`,
    beta_f = froh_scale / f_sd,
    beta_f_std = froh_scale,
    beta_hatch_doy = hatch_doy_scale / hd_sd -
      `I(hatch_doy_scale^2)` * 2 * hd_mean / hd_sd^2,
    beta_hatch_doy_std = hatch_doy_scale,
    beta_hatch_doy2 = `I(hatch_doy_scale^2)` / hd_sd^2,
    beta_hatch_doy2_std = `I(hatch_doy_scale^2)`,
    beta_first_dna_age = first_dna_age_scale / fda_sd,
    beta_first_dna_age_std = first_dna_age_scale,
    hy. = hy_num,
    hi. = hi_num)
}

get_dirfit_samps_ns <- function(model, eval_func, data, n_samp = 4000) {

  inla_samps <- INLA::inla.posterior.sample(result = model,
                                            n = n_samp,
                                            add.names = FALSE)
  inla_samps_eval <-
    INLA::inla.posterior.sample.eval(
      samples = inla_samps,
      fun = eval_func,
      ccs_mean = attr(data$co_count_sire_scale, "scaled:center"),
      ccs_sd = attr(data$co_count_sire_scale, "scaled:scale"),
      ccd_mean = attr(data$co_count_dam_scale, "scaled:center"),
      ccd_sd = attr(data$co_count_dam_scale, "scaled:scale"),
      f_mean = attr(data$froh_scale, "scaled:center"),
      f_sd = attr(data$froh_scale, "scaled:scale"),
      hd_mean = attr(data$hatch_doy_scale, "scaled:center"),
      hd_sd = attr(data$hatch_doy_scale, "scaled:scale"),
      fda_mean = attr(data$first_dna_age_scale, "scaled:center"),
      fda_sd = attr(data$first_dna_age_scale, "scaled:scale"))

  # Convert to same format as stan samples
  lf_samps <- apply(inla_samps_eval, 1, function(x) x, simplify = FALSE)

  # Hyperparameter samples
  hyperpar_samps <- inla.hyperpar.sample(n = n_samp,
                                         result = model,
                                         improve.marginals = TRUE) %>%
    apply(MARGIN = 2, FUN = identity, simplify = FALSE)

  for (name in names(hyperpar_samps)) {
    hyperpar_samps[[name]] <- hyperpar_samps[[name]]^(-1/2)
    names(hyperpar_samps)[names(hyperpar_samps) == name] <-
      gsub("Precision for ([A-Za-z_]+)_num", "sigma_\\1", x = name)
  }

  c(lf_samps, hyperpar_samps)
}

dirfit_func_parsum_ars <- function(data) {
  hyperpar_var <- list(
    prec = list(initial = log(1),
                prior = "pc.prec",
                # sd, prob larger than sd
                param = c(0.6, 0.05),
                fixed = FALSE))

  effects_vec <- c("1",
                   "co_count_parsum_scale",
                   "I(co_count_parsum_scale^2)",
                   "age_q1_scale",
                   "age_q2_scale",
                   "froh_scale",
                   "f(y_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ll_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ringnr_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(sire_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(dam_num, model = \"iid\", hyper = hyperpar_var)")

  inla_formula <- reformulate(effects_vec, response = "sum_recruit")

  # Prior mean for intercept is log-mean of non-zero counts
  intercept_mean_prior <- data %>%
    dplyr::filter(sum_recruit != 0) %>%
    dplyr::pull(sum_recruit) %>%
    mean() %>%
    log()

  inla(inla_formula,
       family = "zeroinflatedpoisson1",
       control.compute = list(config = TRUE),
       control.family = list(hyper = list(theta = list(param = c(0, 1.25^(-2))))),
       control.fixed = control.fixed(
         mean.intercept = intercept_mean_prior,
         prec = list(default = 0.2^(-2),
                     `I(co_count_parsum_scale^2)` = (0.2 / sqrt(2))^(-2)),
         prec.intercept = 0.2^(-2)),
       data = data, verbose = TRUE) %>%
    INLA::inla.rerun()
}

dirfit_func_parsum_as <- function(data) {
  hyperpar_var <- list(
    prec = list(initial = log(1),
                prior = "pc.prec",
                # sd, prob larger than sd
                param = c(1.5, 0.05),
                fixed = FALSE))

  effects_vec <- c("1",
                   "co_count_parsum_scale",
                   "I(co_count_parsum_scale^2)",
                   "age_q1_scale",
                   "age_q2_scale",
                   "froh_scale",
                   "f(y_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ll_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(ringnr_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(sire_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(dam_num, model = \"iid\", hyper = hyperpar_var)")

  inla_formula <- reformulate(effects_vec, response = "survival")

  # Prior mean for intercept is logit of annual survival rate
  intercept_mean_prior <- mean(data$survival) %>% qlogis()

  inla(inla_formula,
       family = "binomial",
       control.compute = list(config = TRUE),
       control.family = list(link = "logit"),
       control.fixed = control.fixed(
         mean.intercept = intercept_mean_prior,
         prec = list(default = 0.5^(-2),
                     `I(co_count_parsum_scale^2)` = (0.5 / sqrt(2))^(-2)),
         prec.intercept = 0.5^(-2)),
       data = data,
       verbose = TRUE) %>%
    INLA::inla.rerun()
}

eval_func_parsum_ars <- function(..., ccps_mean, ccps_sd, aq1_mean, aq1_sd,
                                 aq2_mean, aq2_sd, f_mean, f_sd) {
  c(alpha = Intercept -
      co_count_parsum_scale * (ccps_mean / ccps_sd) +
      `I(co_count_parsum_scale^2)` * (ccps_mean / ccps_sd)^2 -
      age_q1_scale * aq1_mean / aq1_sd -
      age_q2_scale * aq2_mean / aq2_sd -
      froh_scale * f_mean / f_sd,
    alpha_std = Intercept,
    beta_co_count_parsum = co_count_parsum_scale / ccps_sd -
      `I(co_count_parsum_scale^2)` * 2 * ccps_mean / ccps_sd^2,
    beta_co_count_parsum_std = co_count_parsum_scale,
    beta_co_count_parsum2 = `I(co_count_parsum_scale^2)` / ccps_sd^2,
    beta_co_count_parsum2_std = `I(co_count_parsum_scale^2)`,
    beta_age_q1 = age_q1_scale / aq1_sd,
    beta_age_q1_std = age_q1_scale,
    beta_age_q2 = age_q2_scale / aq2_sd,
    beta_age_q2_std = age_q2_scale,
    beta_f = froh_scale / f_sd,
    beta_f_std = froh_scale,
    alpha_zi = qlogis(theta[1]), # THIS THETA IS THE PROBABILITY SINCE INTERN != TRUE
    ye. = y_num,
    ll. = ll_num)
}

eval_func_parsum_as <- function(..., ccps_mean, ccps_sd, aq1_mean, aq1_sd,
                                aq2_mean, aq2_sd, f_mean, f_sd) {
  c(alpha = Intercept -
      co_count_parsum_scale * (ccps_mean / ccps_sd) +
      `I(co_count_parsum_scale^2)` * (ccps_mean / ccps_sd)^2 -
      age_q1_scale * aq1_mean / aq1_sd -
      age_q2_scale * aq2_mean / aq2_sd -
      froh_scale * f_mean / f_sd,
    alpha_std = Intercept,
    beta_co_count_parsum = co_count_parsum_scale / ccps_sd -
      `I(co_count_parsum_scale^2)` * 2 * ccps_mean / ccps_sd^2,
    beta_co_count_parsum_std = co_count_parsum_scale,
    beta_co_count_parsum2 = `I(co_count_parsum_scale^2)` / ccps_sd^2,
    beta_co_count_parsum2_std = `I(co_count_parsum_scale^2)`,
    beta_age_q1 = age_q1_scale / aq1_sd,
    beta_age_q1_std = age_q1_scale,
    beta_age_q2 = age_q2_scale / aq2_sd,
    beta_age_q2_std = age_q2_scale,
    beta_f = froh_scale / f_sd,
    beta_f_std = froh_scale,
    ye. = y_num,
    ll. = ll_num)
}

get_dirfit_samps_parsum_ars_as <- function(model, eval_func, data, n_samp = 4000) {

  inla_samps <- INLA::inla.posterior.sample(result = model,
                                            n = n_samp,
                                            add.names = FALSE)
  inla_samps_eval <-
    INLA::inla.posterior.sample.eval(
      samples = inla_samps,
      fun = eval_func,
      ccps_mean = attr(data$co_count_parsum_scale, "scaled:center"),
      ccps_sd = attr(data$co_count_parsum_scale, "scaled:scale"),
      aq1_mean = attr(data$age_q1_scale, "scaled:center"),
      aq1_sd = attr(data$age_q1_scale, "scaled:scale"),
      aq2_mean = attr(data$age_q2_scale, "scaled:center"),
      aq2_sd = attr(data$age_q2_scale, "scaled:scale"),
      f_mean = attr(data$froh_scale, "scaled:center"),
      f_sd = attr(data$froh_scale, "scaled:scale"))

  # Convert to same format as stan samples
  lf_samps <- apply(inla_samps_eval, 1, function(x) x, simplify = FALSE)

  # Hyperparameter samples
  hyperpar_samps <- inla.hyperpar.sample(n = n_samp,
                                         result = model,
                                         improve.marginals = TRUE) %>%
    apply(MARGIN = 2, FUN = identity, simplify = FALSE)

  for (name in names(hyperpar_samps)) {
    if (grepl("^Pre", name)) {
      hyperpar_samps[[name]] <- hyperpar_samps[[name]]^(-1/2)
      new_name <- gsub("Precision for ([A-Za-z]+)_num", "sigma_\\1", x = name)
    } else {
      # zero-inflation PROBABILITY
      hyperpar_samps[[name]] <- qlogis(hyperpar_samps[[name]])
      new_name <- "alpha_zi_smooth"
    }
    names(hyperpar_samps)[names(hyperpar_samps) == name] <- new_name
  }

  c(lf_samps, hyperpar_samps)
}

dirfit_func_parsum_ns <- function(data) {
  hyperpar_var <- list(
    prec = list(initial = log(1),
                prior = "pc.prec",
                # sd, prob larger than sd
                param = c(1.5, 0.05),
                fixed = FALSE))

  effects_vec <- c("1",
                   "co_count_parsum_scale",
                   "I(co_count_parsum_scale^2)",
                   "froh_scale",
                   "hatch_doy_scale",
                   "I(hatch_doy_scale^2)",
                   "first_dna_age_scale",
                   "f(hy_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(hi_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(sire_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(dam_num, model = \"iid\", hyper = hyperpar_var)",
                   "f(clutch_ID_num, model = \"iid\", hyper = hyperpar_var)")

  inla_formula <- reformulate(effects_vec, response = "recruit")

  # Prior mean for intercept is logit of recruitment rate
  intercept_mean_prior <- mean(data$recruit) %>% qlogis()

  inla(inla_formula,
       family = "binomial",
       control.compute = list(config = TRUE),
       control.family = list(link = "logit"),
       control.fixed = control.fixed(
         mean.intercept = intercept_mean_prior,
         prec = list(default = 0.5^(-2),
                     `I(co_count_parsum_scale^2)` = (0.5 / sqrt(2))^(-2),
                     `I(hatch_doy_scale^2)` = (0.5 / sqrt(2))^(-2)),
         prec.intercept = 0.5^(-2)),
       data = data,
       verbose = TRUE) %>%
    INLA::inla.rerun()
}

eval_func_parsum_ns <- function(..., ccps_mean, ccps_sd, f_mean, f_sd, hd_mean,
                                hd_sd, fda_mean, fda_sd) {
  c(alpha = Intercept -
      co_count_parsum_scale * (ccps_mean / ccps_sd) +
      `I(co_count_parsum_scale^2)` * (ccps_mean / ccps_sd)^2 -
      hatch_doy_scale * (hd_mean / hd_sd) +
      `I(hatch_doy_scale^2)` * (hd_mean / hd_sd)^2 -
      froh_scale * f_mean / f_sd -
      first_dna_age_scale * fda_mean / fda_sd,
    alpha_std = Intercept,
    beta_co_count_parsum = co_count_parsum_scale / ccps_sd -
      `I(co_count_parsum_scale^2)` * 2 * ccps_mean / ccps_sd^2,
    beta_co_count_parsum_std = co_count_parsum_scale,
    beta_co_count_parsum2 = `I(co_count_parsum_scale^2)` / ccps_sd^2,
    beta_co_count_parsum2_std = `I(co_count_parsum_scale^2)`,
    beta_f = froh_scale / f_sd,
    beta_f_std = froh_scale,
    beta_hatch_doy = hatch_doy_scale / hd_sd -
      `I(hatch_doy_scale^2)` * 2 * hd_mean / hd_sd^2,
    beta_hatch_doy_std = hatch_doy_scale,
    beta_hatch_doy2 = `I(hatch_doy_scale^2)` / hd_sd^2,
    beta_hatch_doy2_std = `I(hatch_doy_scale^2)`,
    beta_first_dna_age = first_dna_age_scale / fda_sd,
    beta_first_dna_age_std = first_dna_age_scale,
    hy. = hy_num,
    hi. = hi_num)
}

get_dirfit_samps_parsum_ns <- function(model, eval_func, data, n_samp = 4000) {

  inla_samps <- INLA::inla.posterior.sample(result = model,
                                            n = n_samp,
                                            add.names = FALSE)
  inla_samps_eval <-
    INLA::inla.posterior.sample.eval(
      samples = inla_samps,
      fun = eval_func,
      ccps_mean = attr(data$co_count_parsum_scale, "scaled:center"),
      ccps_sd = attr(data$co_count_parsum_scale, "scaled:scale"),
      f_mean = attr(data$froh_scale, "scaled:center"),
      f_sd = attr(data$froh_scale, "scaled:scale"),
      hd_mean = attr(data$hatch_doy_scale, "scaled:center"),
      hd_sd = attr(data$hatch_doy_scale, "scaled:scale"),
      fda_mean = attr(data$first_dna_age_scale, "scaled:center"),
      fda_sd = attr(data$first_dna_age_scale, "scaled:scale"),
      hy. = hy_num,
      hi. = hi_num)

  # Convert to same format as stan samples
  lf_samps <- apply(inla_samps_eval, 1, function(x) x, simplify = FALSE)

  # Hyperparameter samples
  hyperpar_samps <- inla.hyperpar.sample(n = n_samp,
                                         result = model,
                                         improve.marginals = TRUE) %>%
    apply(MARGIN = 2, FUN = identity, simplify = FALSE)

  for (name in names(hyperpar_samps)) {
    hyperpar_samps[[name]] <- hyperpar_samps[[name]]^(-1/2)
    names(hyperpar_samps)[names(hyperpar_samps) == name] <-
      gsub("Precision for ([A-Za-z_]+)_num", "sigma_\\1", x = name)
  }

  c(lf_samps, hyperpar_samps)
}

layout_2x2_fig <- function(p1, p2, p3, p4, tit_str,
                           labs = LETTERS[1:4]) {
  wrap_elements(full = textGrob("Female",
                                x = 0.5, y = 0,
                                hjust = 0.5, vjust = 0,
                                gp = gpar(fontsize = 13,
                                          fontface = "bold"))) +
    wrap_elements(full = textGrob("Male",
                                  x = 0.5, y = 0,
                                  hjust = 0.5, vjust = 0,
                                  gp = gpar(fontsize = 13,
                                            fontface = "bold"))) +
    plot_spacer() +
    p1 + p2 + plot_spacer() +
    p3 + p4 + plot_spacer() +
    plot_layout(byrow = TRUE,
                ncol = 3,
                nrow = 4,
                heights = c(0.05, 1, 1), # Small header, equal plot rows
                widths  = c(1, 1, 0.01),
                guides = "collect",
                axis_titles = "collect") +
    plot_annotation(title = tit_str,
                    tag_levels = list(c("", "", labs))) &
    theme(plot.tag.position = c(0.01, 0.94),
          legend.position   = "right",
          plot.tag.location = "panel",
          plot.tag = element_text(size = 10,
                                  face = "bold",
                                  hjust = 0,
                                  vjust = -0.15),
          plot.margin = margin(t = 1, r = 5.5, b = 2, l = 5.5),
          plot.subtitle = element_blank(),
          plot.caption = element_blank(),
          legend.box.margin = margin(l = -5),
          legend.margin = margin(r = 10),
          legend.box.spacing = unit(0, "pt"),
          legend.background = element_rect(color = "black",
                                           linewidth = 0.3,
                                           fill = "white"))
}

layout_3x2_fig <- function(p1, p2, p3, p4, p5, p6, tit_str,
                           labs = LETTERS[1:6]) {
  wrap_elements(full = textGrob("Female",
                                x = 0.5, y = 0,
                                hjust = 0.5, vjust = 0,
                                gp = gpar(fontsize = 13,
                                          fontface = "bold"))) +
    wrap_elements(full = textGrob("Male",
                                  x = 0.5, y = 0,
                                  hjust = 0.5, vjust = 0,
                                  gp = gpar(fontsize = 13,
                                            fontface = "bold"))) +
    plot_spacer() +
    p1 + p2 + plot_spacer() +
    p3 + p4 + plot_spacer() +
    p5 + p6 + plot_spacer() +
    plot_layout(byrow = TRUE,
                ncol = 3,
                nrow = 4,
                heights = c(0.05, 1, 1, 1), # Small header, equal plot rows
                widths  = c(1, 1, 0.01),
                guides = "collect",
                axis_titles = "collect") +
    plot_annotation(title = tit_str,
                    tag_levels = list(c("", "", labs))) &
    theme(plot.tag.position = c(0.01, 0.93),
          legend.position   = "right",
          plot.tag.location = "panel",
          plot.tag = element_text(size = 10,
                                  face = "bold",
                                  hjust = 0,
                                  vjust = -0.15),
          plot.margin = margin(t = 1, r = 5.5, b = 2, l = 5.5),
          plot.subtitle = element_blank(),
          plot.caption = element_blank(),
          legend.box.margin = margin(l = -10),
          legend.margin = margin(r = 10),
          legend.box.spacing = unit(0, "pt"),
          legend.background = element_rect(color = "black",
                                           linewidth = 0.3,
                                           fill = "white"))
}

make_num_co_plot <- function(dat_file) {

  dat <- fread(file = dat_file)

  xlims <- range(dat$total_CO_count)

  p1 <- ggplot(dat, aes(x = total_CO_count, color = factor(sex))) +
    geom_hline(yintercept = 0) +
    geom_freqpoly(linewidth = 1, binwidth = 1) +
    coord_cartesian(xlim = xlims) +
    labs( x = "ACC per gamete", color = "Sex") +
    theme_minimal(base_size = 13) +
    scale_color_manual(labels = c("F" = "Female", "M" = "Male"),
                       values = c("F" = "#998ec3", "M" = "#f1a340")) +
    theme(panel.border = element_rect(fill = NA),
          panel.grid = element_blank())

  dat_mean <- dat %>%
    group_by(id, sex) %>%
    summarise(co_count = mean(co_count), n = n())

  p2 <- ggplot(dat_mean, aes(x = co_count, color = factor(sex))) +
    geom_hline(yintercept = 0) +
    geom_freqpoly(linewidth = 1, binwidth = 1) +
    labs( x = "Mean ACC per individual", color = "Sex") +
    coord_cartesian(xlim = xlims) +
    theme_minimal(base_size = 13) +
    scale_color_manual(labels = c("F" = "Female", "M" = "Male"),
                       values = c("F" = "#998ec3", "M" = "#f1a340")) +
    theme(panel.border = element_rect(fill = NA),
          panel.grid = element_blank())

  p1 + p2 + plot_layout(byrow = TRUE, ncol = 1, nrow = 2, guides = "collect") &
    theme(legend.box.background = element_rect(colour = "black", fill = NA))
}

make_num_co_meas_plot <- function(dat_file) {
  dat <- fread(file = dat_file)
  n_counts <- dat %>%
    group_by(id, sex) %>%
    summarise(co_count = mean(co_count), n = n()) %>%
    ungroup() %>%
    count(sex, n, name = "count") %>%
    tidyr::complete(sex, n = full_seq(n, 1), fill = list(count = 0))

  ggplot(n_counts, aes(x = n, y = count, color = sex)) +
    geom_hline(yintercept = 0) +
    geom_line(linewidth = 0.75) +
    labs(x = "#ACC measurements per phenotyped individual",
         y = "Count",
         color = "Sex") +
    theme_minimal(base_size = 13) +
    scale_color_manual(labels = c("F" = "Female", "M" = "Male"),
                       values = c("F" = "#998ec3", "M" = "#f1a340")) +
    scale_x_continuous(breaks = function(x) seq(1, max(x), by = 5)) +
    theme(panel.border = element_rect(fill = NA),
          panel.grid.major.y = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.grid.minor.x = element_blank(),
          legend.box.background = element_rect(colour = "black", fill = NA))
}

make_fitness_desc_plot <- function(dat_ad_file, dat_n_file) {

  dat_ad <- fread(file = dat_ad_file)
  dat_ad %<>% dplyr::filter(!is.na(sex))

  dat_ad$sex_round <- round(dat_ad$sex)
  dat_ad$sex_round_mf <- ifelse(dat_ad$sex_round == 2, "f", "m")

  p1 <- ggplot(dat_ad, aes(x = sum_recruit, fill = factor(sex_round_mf))) +
    geom_bar(position = "dodge",
             width = 0.7,
             color = "black",
             linewidth = 0.1) +
    scale_x_continuous(breaks = 0:(max(dat_ad$sum_recruit))) +
    labs(x = "Annual reproductive success (ARS)",
         y = "#Individual-years",
         fill = "Sex") +
    scale_fill_manual(labels = c("f" = "Female", "m" = "Male"),
                      values = c("f" = "#998ec3", "m" = "#f1a340")) +
    theme_minimal() +
    theme(panel.border = element_rect(fill = NA),
          panel.grid = element_blank())

  p2 <- ggplot(dat_ad, aes(x = survival, fill = factor(sex_round_mf))) +
    geom_bar(position = "dodge", width = 0.4, color = "black",
             linewidth = 0.1) +
    scale_x_continuous(breaks = 0:1) +
    labs(x = "Annual survival (AS)",
         y = "#Individual-years",
         fill = "Sex") +
    scale_fill_manual(labels = c("f" = "Female", "m" = "Male"),
                      values = c("f" = "#998ec3", "m" = "#f1a340")) +
    theme_minimal() +
    theme(panel.border = element_rect(fill = NA),
          panel.grid = element_blank())

  dat_n <- fread(file = dat_n_file)
  dat_n %<>% dplyr::filter(genetic_sex %in% c("f", "m"))
  p3 <- ggplot(dat_n, aes(x = recruit, fill = factor(genetic_sex))) +
    geom_bar(position = "dodge", width = 0.4, color = "black",
             linewidth = 0.1) +
    scale_x_continuous(breaks = 0:1) +
    labs(x = "Nestling survival (NS)", y = "#Individuals", fill = "Sex") +
    scale_fill_manual(labels = c("f" = "Female", "m" = "Male"),
                      values = c("f" = "#998ec3", "m" = "#f1a340")) +
    theme_minimal() +
    theme(panel.border = element_rect(fill = NA),
          panel.grid = element_blank())

  layout <- "AA
  BC"

  p1 + p2 + p3 + plot_layout(design = layout, guides = "collect") &
    theme(legend.box.background = element_rect(colour = "black",
                                               fill = NA))
}

make_cv_acc_fig <- function(dat) {

  pl <- ggplot(data = dat, aes(y = acc,  x = sex)) +
    geom_boxplot(aes(fill = sex),
                 width = 0.25,
                 outlier.shape = NA) +
    geom_jitter(width = 0.1, size = 1) +
    theme_minimal(base_size = 13) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.border = element_rect(fill = NA)) +
    labs(x = "Sex", y = "GP accuracy") +
    scale_fill_manual(values = c("f" = "#998ec3", "m" = "#f1a340"),
                      guide = "none") +
    scale_x_discrete(labels = c("f" = "Female", "m" = "Male"))
}

make_bv_sd_vs_co_n_plot <- function(dat, n_bin = 7) {
  dd <- dat[!duplicated(dat$ringnr), ]

  ## ---- 1. quantile-based grouping ---------------------------
  q  <- quantile(dd$co_n[dd$co_n > 0],
                 probs = seq(1 / (n_bin - 1),
                             1 - 1 / (n_bin - 1),
                             by = 1 / (n_bin - 1)))
  br <- sort(unique(c(-0.5, 0.5, q, Inf)))
  dd$co_n_grp <- cut(dd$co_n, breaks = br, right = TRUE)

  ## readable labels = integer range actually present in each bin
  lab <- tapply(dd$co_n, dd$co_n_grp, function(v)
    if (min(v) == max(v)) as.character(min(v))
    else paste0(min(v), "-", max(v)))
  dd$co_n_grp <- factor(dd$co_n_grp, labels = lab)

  ## ---- 2. axis labels with group sizes ----------------------------------
  lv    <- levels(dd$co_n_grp)
  n_lab <- as.integer(table(dd$co_n_grp)[lv])

  ax_lab <- setNames(paste0(lv, "\n(n = ", n_lab, ")"), lv)

  ## ---- 3. plot ----------------------------------------------------------
  ggplot(dd, aes(x = co_n_grp, y = bv_sd)) +
    geom_boxplot() +
    scale_x_discrete(labels = ax_lab) +
    theme_minimal(base_size = 13) +
    labs(x = "Number of ACC measurements (binned)",
         y = "Posterior s.d. of gACC from GP") +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.border = element_rect(fill = NA, colour = "grey30"))
}

make_abs_bv_mean_vs_co_n_plot <- function(dat, n_bin = 7) {
  dd <- dat[!duplicated(dat$ringnr), ]

  ## ---- 1. quantile-based grouping ---------------------------
  q  <- quantile(dd$co_n[dd$co_n > 0],
                 probs = seq(1 / (n_bin - 1),
                             1 - 1 / (n_bin - 1),
                             by = 1 / (n_bin - 1)))
  br <- sort(unique(c(-0.5, 0.5, q, Inf)))
  dd$co_n_grp <- cut(dd$co_n, breaks = br, right = TRUE)

  ## readable labels = integer range actually present in each bin
  lab <- tapply(dd$co_n, dd$co_n_grp, function(v)
    if (min(v) == max(v)) as.character(min(v))
    else paste0(min(v), "-", max(v)))
  dd$co_n_grp <- factor(dd$co_n_grp, labels = lab)

  ## ---- 2. axis labels with group sizes ----------------------------------
  lv    <- levels(dd$co_n_grp)
  n_lab <- as.integer(table(dd$co_n_grp)[lv])

  ax_lab <- setNames(paste0(lv, "\n(n = ", n_lab, ")"), lv)

  ## ---- 3. plot ----------------------------------------------------------
  ggplot(dd, aes(x = co_n_grp, y = abs(bv_mean))) +
    geom_boxplot() +
    scale_x_discrete(labels = ax_lab) +
    theme_minimal(base_size = 13) +
    labs(x = "Number of ACC measurements (binned)",
         y = expression("|"*hat(mu)[g]*"|")) +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.border = element_rect(fill = NA, colour = "grey30"))
}

plot_bv_shift_vs_co_n <- function(stats, dat, idx_col = "id_idx", n_bin = 7) {
  bv_in <- dat$bv_mean
  bv_in_sd <- dat$bv_sd
  bv_stats <- stats[grepl(x = rownames(stats), pattern = "bv_lat"), ]
  bv_out <- bv_stats[, "mean"]
  bv_out_sd <- bv_stats[, "sd"]

  if ("par_idx" %in% names(dat)) {
    idx_col <- "par_idx"
  }

  dd <- data.frame(abs_bv_shift = abs(bv_in - bv_out),
                   co_n = dat$co_n[!duplicated(dat[[idx_col]])])

  ## ---- 1. quantile-based grouping ---------------------------
  q  <- quantile(dd$co_n[dd$co_n > 0],
                 probs = seq(1 / (n_bin - 1),
                             1 - 1 / (n_bin - 1),
                             by = 1 / (n_bin - 1)))
  br <- sort(unique(c(-0.5, 0.5, q, Inf)))
  dd$co_n_grp <- cut(dd$co_n, breaks = br, right = TRUE)

  ## readable labels = integer range actually present in each bin
  lab <- tapply(dd$co_n, dd$co_n_grp, function(v)
    if (min(v) == max(v)) as.character(min(v))
    else paste0(min(v), "-", max(v)))
  dd$co_n_grp <- factor(dd$co_n_grp, labels = lab)

  ## ---- 2. axis labels with group sizes ----------------------------------
  lv    <- levels(dd$co_n_grp)
  n_lab <- as.integer(table(dd$co_n_grp)[lv])

  ax_lab <- setNames(paste0(lv, "\n(n = ", n_lab, ")"), lv)

  ## ---- 3. plot ----------------------------------------------------------
  ggplot(dd, aes(x = co_n_grp, y = abs_bv_shift)) +
    geom_boxplot() +
    scale_x_discrete(labels = ax_lab) +
    theme_minimal(base_size = 13) +
    labs(x = "Number of ACC measurements (binned)",
         y = "Absolute prior-posterior mean shift of gACC") +
    theme(panel.grid.major.x = element_blank(),
          panel.grid.minor.y = element_blank(),
          panel.border = element_rect(fill = NA, colour = "grey30"))
}
