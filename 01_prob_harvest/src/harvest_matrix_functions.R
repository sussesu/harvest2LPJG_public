# define breaks in ba and dbh classes
range10 <- function(x, ...) {
  range_out <- range(x, ...)
  range_out[1] <- floor(range_out[1]/10)*10
  range_out[2] <- ceiling(range_out[2]/10)*10
  return(range_out)
}

# find most frequent class
find_frequent <- function(x, tie_class = "uniform", weights = NULL) {
  if(all(is.na(x))) {
    out_class <- NA_character_
  } 
  if (any(!is.na(x)) & is.null(weights)) {
    tbl <- table(x)
    idx_max <- which(tbl == max(tbl, na.rm = TRUE))
    if(length(idx_max) == 1) {
      out_class <- names(tbl)[idx_max]
    } else {
      out_class <- tie_class
    }
  }
  if(!is.null(weights)) {
    freq_table_weights <- data.frame(x = x, weights = weights) %>%
      group_by(x) %>%
      summarise(sum_weights = sum(weights, na.rm=TRUE)) %>%
      mutate(max_sum = max(sum_weights, na.rm=TRUE)) %>%
      filter(sum_weights == max_sum)
    
    if(nrow(freq_table_weights) > 1) {
      out_class <- tie_class
    } else {
      out_class <- freq_table_weights$x
    }
    
  }
  return(out_class)
}


# Clean the harvest matrix by combining cell with too few observations

cleanHarvestMatrix <- function(df_input, thold_cell = 20) {
  baLows <- sort(unique(df_input$ba_lower))
  ba_rows_lst <- list()
  max_group <- 0
  for(i in 1:length(baLows)) {
    BAlow_i <- baLows[i]
    df_i <- df_input %>%
      filter(ba_lower == BAlow_i)
    
    # combine classes when n_obs < thold_cell
    df_i$group <- NA
    group_id <- 1
    for (j in 1:nrow(df_i)) {
      if(j == 1) {
        df_i$group[j] <- 1
        next
      }
      if(is.na(df_i$combine_classes[j]) | !df_i$combine_classes[j] | df_i$combine_classes[j-1] != df_i$combine_classes[j]) {
        # if no need to combine this or previous cell, give own group id to cell
        group_id = group_id + 1
      }
      # otherwise join in with the previous group (= give the same id)
      df_i$group[j] <- group_id
    }
    
    df_new_i <- df_i %>%
      group_by(group) %>%
      summarise(new_n_obs = sum(n_obs)) %>%
      arrange(desc(group)) %>%
      mutate(n_cumsum_2right = cumsum(new_n_obs),
             n_aboveThold_2right = cumsum(new_n_obs > thold_cell)) %>%
      arrange(group) %>%
      mutate(n_cumsum_2left = cumsum(new_n_obs),
             n_aboveThold_2left = cumsum(new_n_obs > thold_cell))
    
    # if group still has n_obs below threshold:
    # - combine to right if cell with obs > thold there
    # - if not, combine to left if cell with obs > thold there
    # - if no cells with obs > thold available, set to NA (to be combined with the previous ba line)
    df_groups2_i <- df_new_i %>%
      mutate(group2 = case_when(
        new_n_obs >= thold_cell ~ group,
        new_n_obs < thold_cell & n_aboveThold_2right > 0 ~ group + 1,
        new_n_obs < thold_cell & n_aboveThold_2right == 0 & n_aboveThold_2left > 0 ~ group - 1,
        TRUE ~ NA
      )) %>%
      select(group, group2)
    
    df_out_i <- df_i %>%
      left_join(df_groups2_i, by = "group") %>% 
      group_by(group2) %>%
      mutate(dbh_lower_group = min(dbh_lower),
             dbh_upper_group = max(dbh_upper),
             ba_lower_group = min(ba_lower),
             ba_upper_group = max(ba_upper)) %>%
      ungroup() %>%
      mutate(group3 = group2 + max_group) # make the group numbering continue from prev. ba line
    
    # update max_group (if all NA, no change)
    max_group <- ifelse(any(!is.na(df_out_i$group3)),
                        max(df_out_i$group3, na.rm = TRUE),
                        max_group)
    
    ba_rows_lst[[i]] <- df_out_i
  }
  
  ba_rows <- do.call(rbind, ba_rows_lst)
  
  
  # # if NA (when no cells with n_obs > thold), put all in same group
  # df_groups2_i$group2 <- ifelse(is.na(df_groups2_i$group2), 1, df_groups2_i$group2)
  
  # add group for NAs (rows where no cells with n_obs > thold)
  ba_maxObs <- ba_rows %>%
    group_by(ba_lower) %>%
    summarise(obs_ba_row = sum(n_obs)) %>%
    mutate(max_ba_obs = max(obs_ba_row)) %>%
    filter(obs_ba_row == max_ba_obs) %>%
    head(n=1) %>%
    pull(ba_lower)
  
  
  ba_rows_NAfix <- ba_rows %>%
    group_by(dbh_lower) %>%
    mutate(max_ba_class = ifelse(any(!is.na(group3)), max(group3, na.rm=TRUE), NA),
           min_ba_class = ifelse(any(!is.na(group3)), min(group3, na.rm=TRUE), NA),
           group3 = case_when(
             all(is.na(min_ba_class)) & all(is.na(max_ba_class)) ~ 1,
             is.na(group3) & ba_lower < ba_maxObs ~ min_ba_class,
             is.na(group3) & ba_lower > ba_maxObs ~ max_ba_class,
             TRUE ~ group3)) %>%
    ungroup() %>%
    select(dbh_classes, ba_classes, group3) %>%
    rename(group = group3) 
  
  return(ba_rows_NAfix)
  
}


# ggplot(ba_rows_NAfix, aes(dbh_classes, ba_classes, fill = factor(group))) +
#   geom_tile(size = 10) +
#   geom_text(aes(dbh_classes, ba_classes,
#                 label = round(n_obs, 2)),
#             col="black") +
#   # ggtitle("Number of plots") +
#   theme_minimal() +
#   # scale_fill_brewer(palette = "BuGn", direction = 1) +
#   theme(legend.position = "bottom",
#         axis.text = element_text(angle=45, hjust=1),
#         strip.text = element_text(size=16),
#         axis.title = element_text(size=14)) +
#   xlab("Tree diameter (q.mean, cm)") + ylab("Basal area (m2/ha)") +
#   coord_fixed()

