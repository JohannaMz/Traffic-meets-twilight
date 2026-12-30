##############
# Setup ######
##############
library(tidyverse)   # dplyr, tidyr, ggplot2, purrr, tibble, readr
library(mgcv)
library(blockCV)
library(suncalc)
library(overlap)
library(vip)
library(ggplot2)

# data_transformed_combined needs to be loaded

#####################################
# Data preparation for analysis #####
#####################################

data_scaled_combined <- data_transformed_combined

data_scaled_combined$julian <- scale(data_scaled_combined$julian)[,1]
data_scaled_combined$gam_prediction <- scale(data_scaled_combined$gam_prediction)[,1]
data_scaled_combined$suntime <- scale(data_scaled_combined$suntime)[,1]


data_scaled_combined$road.cat[data_scaled_combined$road.cat == "A"|
                                data_scaled_combined$road.cat == "Europaveg"] <- "Primary roads"

data_scaled_combined$road.cat[data_scaled_combined$road.cat == "B"|
                                data_scaled_combined$road.cat == "Riksveg"] <- "Secondary roads"


data_scaled_combined$road.cat[data_scaled_combined$road.cat == "L"|
                                data_scaled_combined$road.cat == "Fylkesveg"] <- "Tertiary roads"


data_scaled_combined$study_area <- as.factor(data_scaled_combined$study_area)

data_scaled_combined$road.cat <- as.factor(data_scaled_combined$road.cat)

data_scaled_combined$year <- as.factor(data_scaled_combined$year)


## DWPR weights #####

#NO
data_scaled_comb_NO  <- data_scaled_combined %>% 
  filter(occ == 0 & study_area == "NO") %>%
  slice_sample(n = 372640) %>%  
  rbind(., data_scaled_combined %>% 
          filter(occ == 1 & study_area == "NO"))


p.wt_full <- rep(1e-6, nrow(data_scaled_comb_NO))
p.wt_full[data_scaled_comb_NO$occ == 0] <- 4976 / sum(data_scaled_comb_NO$occ == 0)
z_full <- data_scaled_comb_NO$occ / p.wt_full

data_scaled_comb_NO$p.wt <- p.wt_full
data_scaled_comb_NO$z <- z_full


#DE
data_scaled_comb_DE  <- data_scaled_combined %>% 
  filter(occ == 0 & study_area == "DE") %>%
  slice_sample(n = 1686930) %>% 
  rbind(., data_scaled_combined %>% 
          filter(occ == 1 & study_area == "DE"))


p.wt_full <- rep(1e-6, nrow(data_scaled_comb_DE))
p.wt_full[data_scaled_comb_DE$occ == 0] <- 29406 / sum(data_scaled_comb_DE$occ == 0)
z_full <- data_scaled_comb_DE$occ / p.wt_full

data_scaled_comb_DE$p.wt <- p.wt_full
data_scaled_comb_DE$z <- z_full


data_final_combined <- rbind(data_scaled_comb_NO, data_scaled_comb_DE)
data_final_combined <- data_final_combined %>% 
  dplyr::select(p.wt, z, occ, index, road.cat, ts, month, hour, year, julian, gam_prediction, 
                suntime, study_area)




## Spatially blocked cross validation ####
sb_DE <- cv_spatial(
  x = data_final_combined %>% filter(study_area == "DE"),
  column = "occ",
  size = 50000,
  k = 5,
  selection = "systematic",
  plot = FALSE,
  report = FALSE
)

sb_NO <- cv_spatial(
  x = data_final_combined %>% filter(study_area == "NO"),
  column = "occ",
  size = 50000,
  k = 5,
  selection = "systematic",
  plot = FALSE,
  report = FALSE
)

data_final_combined_DE <- data_final_combined %>% 
  st_drop_geometry() %>% 
  filter(study_area == "DE")
data_final_combined_DE$joint_fold <-  sb_DE$folds_ids


data_final_combined_NO <- data_final_combined %>% 
  st_drop_geometry() %>% 
  filter(study_area == "NO")
data_final_combined_NO$joint_fold <-  sb_NO$folds_ids

data_final_combined <- rbind(data_final_combined_DE, data_final_combined_NO)


########################
# Model selection ######
########################


model_names <- c("m3",
                 "m3_no_int",
                 "m3_suntime",
                 "m3_traffic")


run_spatial_cv <- function(data, model_name, n_folds = 5) {
  
  fold_metrics <- vector("list", n_folds)
  
  for (i in 1:n_folds) {
    
    
    train <- data[data$joint_fold != i, ]
    
    test <- data[data$joint_fold == i, ]
    
    
    if (model_name == "m3") {
      
      fit <- bam(
        z ~ 
          study_area +
          
          s(julian, by = study_area, bs = "cc", k = 20) +
          s(suntime, by = study_area, bs = "cc", k = 23) +
          s(gam_prediction, by = study_area, k = 6) +
          
          ti(gam_prediction, suntime, 
             bs = c("tp","cc"),                         
             k = c(4,4)) + 
          
          ti(julian, suntime, 
             bs = c("cc","cc"),
             k = c(4,4)) + 
          
          road.cat ,
        
        family = poisson(),
        data = train,
        weights = p.wt,
        method = "fREML",
        discrete = TRUE
      )
      
      
    } else if (model_name == "m3_no_int") {
      
      fit <- bam(
        z ~ 
          study_area +
          
          s(julian, by = study_area, bs = "cc", k = 20) +
          s(suntime, by = study_area, bs = "cc", k = 23) +
          s(gam_prediction, by = study_area, k = 6) +
          
          road.cat ,
        
        family = poisson(),
        data = train,
        weights = p.wt,
        method = "fREML",
        discrete = TRUE
      )
      
      
    } else if (model_name == "m3_suntime") {
      
      fit <- bam(
        z ~ 
          study_area +
          
          s(julian, by = study_area, bs = "cc", k = 20) +
          s(suntime, by = study_area, bs = "cc", k = 23) +
          
          road.cat ,
        
        family = poisson(),
        data = train,
        weights = p.wt,
        method = "fREML",
        discrete = TRUE
      )
      
      
    } else if (model_name == "m3_traffic") {
      
      fit <- bam(
        z ~ 
          study_area +
          
          s(julian, by = study_area, bs = "cc", k = 20) +
          s(gam_prediction, by = study_area, k = 6) +
          
          road.cat ,
        
        family = poisson(),
        data = train,
        weights = p.wt,
        method = "fREML",
        discrete = TRUE
      )
    }
    
    
    preds <- predict(
      fit,
      newdata = test,
      type = "response"
    )
    
    
    auc <- as.numeric(
      pROC::auc(
        test$occ,
        preds
      )
    )
    
    rmse <- sqrt(
      mean(
        (test$occ - preds)^2,
        na.rm = TRUE
      )
    )
    
    ll <- sum(
      dpois(
        test$z,
        lambda = preds,
        log = TRUE
      ),
      na.rm = TRUE
    )
    
    
    
    fold_metrics[[i]] <- data.frame(
      fold = i,
      model = model_name,
      auc = auc,
      rmse = rmse,
      logLik = ll
    )
  }
  
  bind_rows(fold_metrics)
}


results <- list()

for (model in model_names) {
  
  cat("\nRunning:", model, "\n")
  
  results[[paste0(model)]] <- run_spatial_cv(
    data = data_final_combined,
    model_name = model,
    n_folds = 5
  ) 
  
}


cv_results <- bind_rows(results)

cv_results %>% 
  group_by(model) %>% 
  summarise(n_folds   = n(),
            auc_mean  = mean(auc),
            auc_sd    = sd(auc),
            auc_se    = sd(auc) / sqrt(n()),
            auc_lo    = auc_mean - qt(0.975, df = n() - 1) * auc_se,
            auc_hi    = auc_mean + qt(0.975, df = n() - 1) * auc_se,
            .groups   = "drop")

# model      n_folds auc_mean  auc_sd  auc_se auc_lo auc_hi
# <chr>        <int>    <dbl>   <dbl>   <dbl>  <dbl>  <dbl>
#   1 m3               5    0.781 0.00729 0.00326  0.772  0.790
# 2 m3_no_int        5    0.779 0.00738 0.00330  0.769  0.788
# 3 m3_suntime       5    0.775 0.00740 0.00331  0.766  0.785
# 4 m3_traffic       5    0.689 0.00728 0.00326  0.680  0.698


########################
# Final model ##########
########################

## FIRM output #####

data_model_vi <- data_final_combined %>%
  slice_sample(n = round(nrow(data_final_combined)*0.2, 0)) 

vi_results <- vi_firm(
  object = m3_no_int, 
  feature_names = c("suntime", "julian", "gam_prediction", "road.cat", "study_area"),
  train = data_model_vi,
  target = "z",
  nsim = 10 
)

vi_results
vip(vi_results, geom = "col", aesthetics = list(fill = "steelblue")) +
  labs(title = "FIRM Variable Importance (Germany)")

ggsave("Analysis/Results/PPM Results/vip_firm_variable_combined.png", width = 5, height = 5)



## Bootstrap final model ####

gam1_bs <- list()
bs_count <- 25

for (i in 1:bs_count){
  
  bg_sample <- data_final_combined %>%
    filter(occ == 0) %>%
    slice_sample(n = sum(data_final_combined$occ == 0), replace = TRUE)
  
  wvc_sample <- data_final_combined %>%
    filter(occ == 1) %>%
    slice_sample(n = sum(data_final_combined$occ == 1), replace = TRUE)
  
  data_model_bs <- bind_rows(wvc_sample, bg_sample)
  
  gam1_bs[[i]] <- bam(
    z ~ 
      study_area +
      
      s(julian, by = study_area, bs = "cc", k = 20) +
      s(suntime, by = study_area, bs = "cc", k = 23) +
      s(gam_prediction, by = study_area, k = 6) +
      
      road.cat ,
    
    family = poisson(),
    data = data_model_bs,
    weights = data_model_bs$p.wt,
    method = "fREML",
    discrete = TRUE
  )
  
  print(i)
}


smooth_list <- map(gam1_bs, ~ summary(.x)$s.table %>% as.data.frame() %>% 
                     tibble::rownames_to_column("term"))

param_list <- map(gam1_bs, ~ summary(.x)$p.table %>% as.data.frame() %>%
                    tibble::rownames_to_column("term"))

param_all <- bind_rows(param_list, .id = "model")

param_pool <- param_all %>%
  group_by(term) %>%
  summarise(
    est = mean(Estimate),
    ubar = mean(`Std. Error`^2),
    b = var(Estimate),
    t = ubar + (1 + 1/n()) * b,
    se = sqrt(t),
    z = est / se,
    p = 2 * (1 - pnorm(abs(z)))
  )

param_pool
# term                       est    ubar        b       t     se      z         p
# <chr>                    <dbl>   <dbl>    <dbl>   <dbl>  <dbl>  <dbl>     <dbl>
#   1 (Intercept)             -1.74  0.00210 0.000252 0.00240 0.0490 -35.6  0        
# 2 road.catSecondary roads  1.13  0.00191 0.000510 0.00252 0.0502  22.5  0        
# 3 road.catTertiary roads   1.26  0.00172 0.000486 0.00230 0.0480  26.2  0        
# 4 study_areaNO            -0.189 0.00119 0.000893 0.00226 0.0476  -3.98 0.0000696



smooth_all <- bind_rows(smooth_list, .id = "model")

smooth_pool <- smooth_all %>%
  group_by(term) %>%
  summarise(
    edf_mean = mean(edf),
    edf_var  = var(edf),
    
    chisq_mean = mean(Chi.sq),
    chisq_var  = var(Chi.sq),
    
    p_mean = mean(`p-value`),
    
    # optional: “consensus significance”
    prop_sig = mean(`p-value` < 0.05)
  )

smooth_pool
# term                           edf_mean edf_var chisq_mean chisq_var p_mean prop_sig
# <chr>                             <dbl>   <dbl>      <dbl>     <dbl>  <dbl>    <dbl>
#   1 s(gam_prediction):study_areaDE     4.94 6.92e-5       841.     1530.      0        1
# 2 s(gam_prediction):study_areaNO     4.60 1.33e-2       228.     1032.      0        1
# 3 s(julian):study_areaDE            16.8  1.47e-2      2532.     4453.      0        1
# 4 s(julian):study_areaNO            10.9  6.80e-1       236.      514.      0        1
# 5 s(suntime):study_areaDE           20.5  3.49e-4     14776.    26259.      0        1
# 6 s(suntime):study_areaNO           14.3  5.42e-1       693.      209.      0        1


## Response plots ####

### Figure S1:S4 #####
feb_day <- yday(as.Date("2022-02-15"))
aug_day <- yday(as.Date("2022-08-15"))

julian_backscaled <- c(feb_day, aug_day)
julian_scaled <- (julian_backscaled - mean(data_transformed_combined$julian)) / sd(data_transformed_combined$julian)

suntime_seq <- seq(0, 2*pi, length.out = 100)
suntime_scaled <- (suntime_seq - mean(data_transformed_combined$suntime))/
  sd(data_transformed_combined$suntime)

gam_prediction_backscaled <- c(0.01,0.02,0.03,0.04,0.05,
                               0.06,0.07,0.08,0.09,0.1)
gam_prediction_scaled <- (gam_prediction_backscaled -
                            mean(data_transformed_combined$gam_prediction)) / sd(data_transformed_combined$gam_prediction)


final <- list()

for (i in levels(as.factor(data_final_combined$road.cat))) {
  
  # Scaled prediction grid
  nd <- expand.grid(
    suntime = suntime_scaled,
    gam_prediction = gam_prediction_scaled,
    julian = julian_scaled
  )
  
  nd$road.cat <- i
  
  # Backscaled grid
  nd_back <- expand.grid(
    suntime = suntime_seq,
    gam_prediction = gam_prediction_backscaled,
    julian = julian_backscaled
  )
  
  for (country in c("NO", "DE")) {
    
    # Add study area
    nd$study_area <- country
    
    # Make sure study_area has the same factor levels as in the model
    nd$study_area <- factor(
      nd$study_area,
      levels = levels(data_final_combined$study_area)
    )
    
    # Predictions from bootstrap models
    preds <- lapply(1:bs_count, function(j) {
      predict(
        gam1_bs[[j]],
        newdata = nd,
        type = "response"
      )
    })
    
    preds_df <- as.data.frame(preds)
    colnames(preds_df) <- paste0("model_", 1:bs_count)
    
    # Mean and confidence intervals
    preds_df$mean <- rowMeans(preds_df)
    preds_df$qu25 <- apply(
      preds_df[, 1:bs_count],
      1,
      quantile,
      probs = 0.025
    )
    preds_df$qu95 <- apply(
      preds_df[, 1:bs_count],
      1,
      quantile,
      probs = 0.975
    )
    
    # Add backscaled covariates
    preds_df$suntime <- nd_back$suntime
    preds_df$gam_prediction <- nd_back$gam_prediction
    preds_df$julian <- nd_back$julian
    
    # Add grouping variables
    preds_df$road.cat <- i
    preds_df$study_area <- country
    
    # Store separately for each road category AND country
    final[[paste(i, country, sep = "_")]] <- preds_df
  }
}


suntime_x_traffic <- bind_rows(final)

suntime_x_traffic$julian <- factor(suntime_x_traffic$julian,
                                   levels = julian_backscaled,
                                   labels = c("February", "August"))

suntime_x_traffic$road.cat <- factor(suntime_x_traffic$road.cat)


suntime_x_traffic_long <- suntime_x_traffic %>%
  pivot_longer(cols = starts_with("model_"),
               names_to = "model",
               values_to = "value")

suntime_x_traffic <- suntime_x_traffic_long %>% 
  mutate(gam_prediction_class = case_when(
    gam_prediction <= 0.03 ~ "Low traffic intensity", 
    gam_prediction <= 0.06 ~ "Moderate traffic intensity", 
    TRUE ~ "High traffic intensity"
  )) %>% 
  group_by(study_area, julian, suntime, gam_prediction_class, road.cat) %>% 
  summarise(
    mean = mean(value),
    qu25 = quantile(value, 0.025),
    qu95 = quantile(value, 0.975),
    .groups = "drop"
  )

suntime_x_traffic$gam_prediction_class <- factor(suntime_x_traffic$gam_prediction_class, 
                                                 levels =c("Low traffic intensity", 
                                                           "Moderate traffic intensity", 
                                                           "High traffic intensity"))
suntime_x_traffic$study_area <- factor(suntime_x_traffic$study_area, 
                                       levels = c("NO", "DE"))

# as jan and july are quite similar, only disply results for july
(plot_traffic_x_time_since_sunset <- ggplot(suntime_x_traffic %>% 
                                              filter(julian == "August"))  +
    
    geom_ribbon(aes(x = suntime, ymin = qu25, ymax = qu95, fill = road.cat),
                alpha = 0.2, colour = NA) +
    
    geom_line(aes(x = suntime, y = mean, col = road.cat),
              linewidth = 1.2) +
    
    scale_color_manual(values = c("lightblue", "palegreen3", "tan2", "darkblue"),
                       name = "Road category") +
    scale_fill_manual(values = c("lightblue", "palegreen3", "tan2", "darkblue"),
                      name = "Road category") +
    
    facet_grid(study_area ~ gam_prediction_class, scales = "free_y") +
    
    scale_x_continuous(
      name = "Time of day (sun time)",
      breaks = c(0, pi/2, pi, 3*pi/2, 2*pi),
      labels = c("Midnight", "Sunrise", "Noon", "Sunset", "Midnight")
    ) +
    
    labs(y = "Predicted number of\nDVC per road km") +
    
    theme_bw() +
    theme(strip.background = element_blank(),
          strip.text.y = element_blank(),
          legend.position = "bottom",
          text = element_text(size = 20),
          axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.minor = element_blank()
    ))


ggsave("Analysis/Results/PPM Results/plot_traffic_time_since_sunset_combined.jpg", 
       plot_traffic_x_time_since_sunset, width = 28, height = 15, units = c("cm"), dpi = 300)


### Figure 2 #####

final <- list()

suntime_seq <- seq(0, 2*pi, length.out = 100)
suntime_scaled <- (suntime_seq - mean(data_transformed_combined$suntime))/
  sd(data_transformed_combined$suntime)

# define representative days (monthly)
# julian_backscaled <- yday(seq.Date(as.Date("2022-01-01"), by = "month", length.out = 12))
julian_backscaled <- seq(1:365)

julian_scaled <- (julian_backscaled - mean(data_transformed_combined$julian)) / sd(data_transformed_combined$julian)

final <- list()

for (i in levels(as.factor(data_final_combined$road.cat))) {
  
  # base grid
  nd <- expand.grid(
    suntime = suntime_scaled,
    julian = julian_scaled
  )
  
  nd$gam_prediction <- (0.04 - mean(data_transformed_combined$gam_prediction))/sd(data_transformed_combined$gam_prediction)
  
  # add categorical variables
  nd$road.cat <- i
  
  # backscaled version for plotting
  nd_back <- expand.grid(
    suntime = suntime_seq,
    julian = julian_backscaled
  )
  
  for (country in c("NO", "DE")) {
    
    nd$study_area <- country
    
    nd$study_area <- factor(
      nd$study_area,
      levels = levels(data_final_combined$study_area)
    )
    
    preds <- lapply(1:bs_count, function(j) {
      predict(
        gam1_bs[[j]],
        newdata = nd,
        type = "response"
      )
    })
    
    preds_df <- as.data.frame(preds)
    colnames(preds_df) <- paste0("model_", 1:bs_count)
    
    # Mean and confidence intervals
    preds_df$mean <- rowMeans(preds_df)
    preds_df$qu25 <- apply(
      preds_df[, 1:bs_count],
      1,
      quantile,
      probs = 0.025
    )
    preds_df$qu95 <- apply(
      preds_df[, 1:bs_count],
      1,
      quantile,
      probs = 0.975
    )
    
    # Add backscaled covariates
    preds_df$suntime <- nd_back$suntime
    preds_df$gam_prediction <- nd_back$gam_prediction
    preds_df$julian <- nd_back$julian
    
    # Add grouping variables
    preds_df$road.cat <- i
    preds_df$study_area <- country
    
    # Store separately for each road category AND country
    final[[paste(i, country, sep = "_")]] <- preds_df
  }
}

julian_time_since_sunset <- bind_rows(final)

julian_time_since_sunset<- julian_time_since_sunset %>% 
  pivot_longer(cols = starts_with("model_"),
               names_to = "model",
               values_to = "value")

julian_time_since_sunset <- julian_time_since_sunset%>% 
  mutate(month = case_when(
    julian < 32 ~ "Jan", 
    julian >= 32 & julian < 60 ~ "Feb", 
    julian >= 60 & julian < 91 ~ "Mar", 
    julian >= 91 & julian < 121 ~ "Apr", 
    julian >= 121 & julian < 152 ~ "May", 
    julian >= 152 & julian < 182 ~ "Jun", 
    julian >= 182 & julian < 213 ~ "Jul", 
    julian >= 213 & julian < 244 ~ "Aug", 
    julian >= 244 & julian < 274 ~ "Sep", 
    julian >= 274 & julian < 305 ~ "Oct", 
    julian >= 305 & julian < 335 ~ "Nov", 
    julian >= 335 ~ "Dec"
  )) %>% 
  group_by(study_area, suntime, month, road.cat) %>% 
  summarise(
    mean = mean(value),
    qu25 = quantile(value, 0.025),
    qu95 = quantile(value, 0.975),
    .groups = "drop"
  )


julian_time_since_sunset$road.cat <- factor(julian_time_since_sunset$road.cat)


julian_time_since_sunset$month <- factor(julian_time_since_sunset$month,
                                         labels = c("Jan","Feb","Mar","Apr","May","Jun",
                                                    "Jul","Aug","Sep","Oct","Nov","Dec"))

julian_time_since_sunset$study_area <- factor(julian_time_since_sunset$study_area, 
                                              levels = c("NO", "DE"))

(plot_suntime <- ggplot(julian_time_since_sunset) +
    
    geom_ribbon(aes(x = suntime, ymin = qu25, ymax = qu95, fill = road.cat),
                alpha = 0.2, colour = NA) +
    
    geom_line(aes(x = suntime, y = mean, col = road.cat),
              linewidth = 1.2) +
    
    scale_color_manual(values = c("lightblue", "palegreen3", "tan2", "darkblue"),
                       name = "Road category") +
    scale_fill_manual(values = c("lightblue", "palegreen3", "tan2", "darkblue"),
                      guide = "none") +
    
    scale_x_continuous(
      name = "Time of day (sun time)",
      breaks = c(0, pi/2, pi, 3*pi/2, 2*pi),
      labels = c("", "Sunrise", "", "Sunset", "")
    ) +
    
    facet_grid(study_area~month, scales = "free") +
    
    labs(y = "Predicted number of DVC per road km") +
    
    theme_bw() +
    theme(strip.background = element_blank(),
          strip.text.y = element_blank(),
          legend.position = "bottom",
          text = element_text(size = 20),
          axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.minor = element_blank()
    ))


ggsave("Analysis/Results/PPM Results/plot_julian_suntime_combined.jpg", plot_suntime, 
       width = 28, height = 28, units = c("cm"), dpi = 300)



### Figure 4 & Figure S1:S5 #####

# Simulated data for traffic and roe deer movement

# adt_predict_df needs to be loaded
adt_predict_df <- adt_predict_df[,-c(1)]

set.seed(123)

# all months

sun_table <- tibble(
  Monat = rep(1:12, times = 2),
  country = rep(c("Baden-Wuerttemberg/Germany", "Viken/Norway"), each = 12),
  
  sunrise = c( 
    8.29,7.91,7.12,7.04,6.08,5.44,5.42,5.96,6.69,7.39,7.18,7.94,
    9.33,8.54,7.29,6.74,5.28,4.15,4.02,4.98,6.22,7.38,7.65,8.87
  ),
  
  sunset = c(
    16.64,17.35,18.12,19.90,20.64,21.31,21.52,21.07,20.14,19.08,17.09,16.52,
    15.39,16.52,17.74,20.00,21.23,22.40,22.71,21.83,20.40,18.88,16.41,15.38
  ))

pred_1_schema <- adt_predict_df %>%
  filter(
    strassen_kat == "B",
    weekday_grouped == "weekday"
  ) %>%
  
  dplyr::select(
    Stunde,
    Monat,
    gam_prediction,
    adt_norway_corrected
  ) %>%
  
  pivot_longer(
    cols = gam_prediction:adt_norway_corrected,
    names_to = "country",
    values_to = "traffic_intensity"
  ) %>%
  
  mutate(
    country = case_when(
      country == "gam_prediction" ~ "Baden-Wuerttemberg/Germany",
      country == "adt_norway_corrected" ~ "Viken/Norway"
    )
  ) %>%
  
  mutate(
    hour_pi = (Stunde * 60)/1440 * 2*pi,
    traffic = (traffic_intensity/max(traffic_intensity))*100
  )



date_table <- tibble(
  Monat = 1:12,
  n_days = c(
    31,28,31,30,31,30,
    31,31,30,31,30,31
  )
)


pred_expanded <- purrr::map_dfr(1:12, function(m){
  
  dat <- pred_1_schema %>%
    filter(Monat == m)
  
  n_days_month <- date_table %>%
    filter(Monat == m) %>%
    pull(n_days)
  
  dates_month <- tibble(
    
    date = seq.Date(
      from = as.Date(
        paste0("2022-", sprintf("%02d", m), "-01")
      ),
      by = "day",
      length.out = n_days_month
    )
    
  )
  
  merge(
    dat,
    dates_month,
    by = NULL
  )
  
})


#predict with norway data 
pred_NO_schema <- pred_expanded %>% 
  filter(country == "Viken/Norway") %>% 
  dplyr::select(Stunde, Monat, traffic_intensity, hour_pi, date) %>% 
  mutate(lon = 10.75225, lat = 59.91387)


data <-getSunlightTimes(data = pred_NO_schema,
                        keep = c("sunrise", "sunset"), tz = "CET") %>%
  dplyr::select(sunrise, sunset)


pred_NO_schema <- cbind(pred_NO_schema, data)

pred_NO_schema <- pred_NO_schema %>% 
  mutate(suntime_backscaled = sunTime(
    hour_pi,
    as.POSIXct(sunrise, tz = "Europe/Berlin"),
    sp::SpatialPoints(matrix(c(10.75225,  59.91387),
                             nrow=1),
                      proj4string=sp::CRS("+proj=longlat +datum=WGS84"))))


pred_NO_schema <- pred_NO_schema %>% 
  mutate(julian_backscaled = yday(date),
         julian = (julian_backscaled - mean(data_transformed_combined$julian)) /
           sd(data_transformed_combined$julian), 
         gam_prediction = (traffic_intensity -
                             mean(data_transformed_combined$gam_prediction)) /
           sd(data_transformed_combined$gam_prediction), 
         suntime = (suntime_backscaled - mean(data_transformed_combined$suntime))/
           sd(data_transformed_combined$suntime), 
         road.cat = "Secondary roads", 
         study_area = "NO") 


# predictions
preds <- lapply(1:bs_count, function(j) {
  predict(gam1_bs[[j]], newdata = pred_NO_schema, type = "response") 
})

preds_df <- as.data.frame(preds)
colnames(preds_df) <- paste0("model_", 1:bs_count)

preds_df$Monat <- pred_NO_schema$Monat
preds_df$Stunde <- pred_NO_schema$Stunde

preds_df <- preds_df %>%
  pivot_longer(cols = starts_with("model_"),
               names_to = "model",
               values_to = "value")

pred_NO_schema <- preds_df %>% 
  group_by(Stunde, Monat) %>% 
  summarise(
    mean = mean(value),
    qu25 = quantile(value, 0.025),
    qu95 = quantile(value, 0.975),
    .groups = "drop"
  )


#scale to relative intensity
pred_NO_schema <- pred_NO_schema %>% 
  mutate(rel.wvc_mean = (mean/max(qu95))*100,
         rel.wvc_q25 = (qu25/max(qu95))*100, 
         rel.wvc_q95 = (qu95/max(qu95))*100)


#germany prediction 
pred_DE_schema <- pred_expanded %>% 
  filter(country == "Baden-Wuerttemberg/Germany") %>% 
  dplyr::select(Stunde, Monat, traffic_intensity, hour_pi, date) %>% 
  mutate(lon = 9.1829, 
         lat = 48.7758)


data <-getSunlightTimes(data = pred_DE_schema,
                        keep = c("sunrise", "sunset"), tz = "CET") %>%
  dplyr::select(sunrise, sunset)


pred_DE_schema <- cbind(pred_DE_schema, data)

pred_DE_schema <- pred_DE_schema %>% 
  mutate(suntime_backscaled = sunTime(
    hour_pi,
    as.POSIXct(sunrise, tz = "Europe/Berlin"),
    sp::SpatialPoints(matrix(c(9.1829,  48.7758),
                             nrow=1),
                      proj4string=sp::CRS("+proj=longlat +datum=WGS84"))))



pred_DE_schema <- pred_DE_schema %>% 
  mutate(julian_backscaled = yday(date),
         julian = (julian_backscaled - mean(data_transformed_combined$julian)) /
           sd(data_transformed_combined$julian), 
         gam_prediction = (traffic_intensity -
                             mean(data_transformed_combined$gam_prediction)) /
           sd(data_transformed_combined$gam_prediction), 
         suntime = (suntime_backscaled - mean(data_transformed_combined$suntime))/
           sd(data_transformed_combined$suntime), 
         road.cat = "Secondary roads", 
         study_area = "DE") 



# predictions
preds <- lapply(1:bs_count, function(j) {
  predict(gam1_bs[[j]], newdata = pred_DE_schema, type = "response")
})

preds_df <- as.data.frame(preds)
colnames(preds_df) <- paste0("model_", 1:bs_count)

preds_df$Monat <- pred_DE_schema$Monat
preds_df$Stunde <- pred_DE_schema$Stunde

preds_df <- preds_df %>%
  pivot_longer(cols = starts_with("model_"),
               names_to = "model",
               values_to = "value")

pred_DE_schema <- preds_df %>% 
  group_by(Stunde, Monat) %>% 
  summarise(
    mean = mean(value),
    qu25 = quantile(value, 0.025),
    qu95 = quantile(value, 0.975),
    .groups = "drop"
  )



#scale to relative intensity
pred_DE_schema <- pred_DE_schema %>% 
  mutate(rel.wvc_mean = (mean/max(qu95))*100,
         rel.wvc_q25 = (qu25/max(qu95))*100, 
         rel.wvc_q95 = (qu95/max(qu95))*100)



pred_schema <- rbind(pred_NO_schema %>% 
                       mutate(country = "Viken/Norway"), 
                     pred_DE_schema %>% 
                       mutate(country = "Baden-Wuerttemberg/Germany"))

pred_schema$country <- factor(pred_schema$country, levels = c("Viken/Norway", 
                                                              "Baden-Wuerttemberg/Germany"))
pred_1_schema$country <- factor(pred_1_schema$country, levels = c("Viken/Norway", 
                                                                  "Baden-Wuerttemberg/Germany"))

sun_table$country <- factor(sun_table$country, levels = c("Viken/Norway", 
                                                          "Baden-Wuerttemberg/Germany"))


ggplot(pred_1_schema, aes(x = Stunde+0.5)) +
  geom_line(aes(y = traffic, color = "Traffic"), size = 1, alpha= 0.3) +
  #geom_line(aes(y = movement, color = "Wildlife movement"), size = 1, linetype = "dashed", alpha= 0.3) +
  # geom_ribbon(aes(ymin = 0, ymax = overlap), 
  #             fill = "orange", alpha = 0.1) +
  
  geom_ribbon(pred_schema, 
              mapping = aes(x = Stunde+0.5, 
                            ymin = rel.wvc_q25, 
                            ymax = rel.wvc_q95, 
                            fill = "darkred"),
              alpha = 0.7, color = NA) +
  geom_line(pred_schema, 
            mapping = aes(x = Stunde+0.5, y = rel.wvc_mean, 
                          color = "Predicted DVC risk"), 
            size = 1.3) + 
  
  geom_vline(
    data = sun_table,
    aes(xintercept = sunrise+0.5),
    linetype = "dashed",
    alpha = 0.8
  ) +
  
  geom_vline(
    data = sun_table,
    aes(xintercept = sunset +0.5),
    linetype = "dashed",
    alpha = 0.8
  ) +
  
  facet_grid(Monat~country) +
  
  scale_x_continuous(n.breaks = 12) +
  scale_color_manual(values = c("Traffic" = "black", 
                                "Predicted DVC risk" = "darkred")) + 
  guides(fill = "none") +
  labs(x = "Hour of the day",
       y = "Relative Intensity",
       color = "") +
  theme_minimal() + 
  theme(legend.position="bottom", 
        text = element_text(size=20), legend.key.width = unit(1, "cm"),
        axis.text.x = element_text(angle = 45, hjust = 1))


ggsave("Analysis/Results/PPM Results/intro_figure_all_months_combined.png",
       width = 28, height = 35, units = c("cm"), dpi = 300)


pred_1_schema <- adt_predict_df %>% 
  filter(strassen_kat == "B" & weekday_grouped == "weekday" & 
           (Monat == 2| Monat == 8)) %>% 
  dplyr::select(Stunde, Monat, gam_prediction, adt_norway_corrected) %>% 
  pivot_longer(cols = gam_prediction:adt_norway_corrected, 
               names_to = "country",
               values_to = "traffic_intensity") %>% 
  mutate(country = case_when(country == "gam_prediction" ~ "Baden-Wuerttemberg/Germany", 
                             country == "adt_norway_corrected" ~ "Viken/Norway"), 
         traffic = (traffic_intensity/max(traffic_intensity))*100, 
         Monat = case_when(Monat == 2 ~ "February", 
                           Monat == 8 ~ "August")) %>% 
  arrange(country, Monat) %>% 
  mutate(movement = c(60, 40, 60, 100, 100, 60, 25, 5, 5, 5, 5, 5, 5, 2, 5, 5, 5, 5, 5, 5, 25, 60, 100, 100, #summer germany
                      15, 20, 25, 25, 25, 40, 60, 100, 60, 25, 5, 5, 2, 5, 5, 25, 60, 100, 60, 40, 25, 25, 25, 20, #winter germany
                      100, 60, 100, 100,60,25,5,5,5,5,5,5,5,2,5,5,5,5,5,5,5,25,60,100,
                      15, 20, 25, 25 , 25, 25, 40,60,100, 60, 25,5,2,5,25,60,100,60, 40, 25,25,25,25,20 #winter norway
  ),
  overlap = pmin(movement, traffic), 
  sunrise = case_when(country == "Baden-Wuerttemberg/Germany" & 
                        Monat == "February" ~ as.POSIXct("2022-02-01 07:53"), 
                      country == "Baden-Wuerttemberg/Germany" & 
                        Monat == "August" ~ as.POSIXct("2022-08-01 05:56"), 
                      country == "Viken/Norway" & 
                        Monat == "February" ~ as.POSIXct("2022-02-01 08:30"), 
                      country == "Viken/Norway" & 
                        Monat == "August" ~ as.POSIXct("2022-08-01 04:58")), 
  sunset = case_when(country == "Baden-Wuerttemberg/Germany" & 
                       Monat == "February" ~ as.POSIXct("2022-02-01 17:20"), 
                     country == "Baden-Wuerttemberg/Germany" & 
                       Monat == "August" ~ as.POSIXct("2022-08-01 21:01"), 
                     country == "Viken/Norway" & 
                       Monat == "February" ~ as.POSIXct("2022-02-01 16:31"), 
                     country == "Viken/Norway" & 
                       Monat == "August" ~ as.POSIXct("2022-08-01 21:47")), 
  hour_pi = (Stunde * 60)/1440*2*pi)


pred_1_schema$country <- factor(pred_1_schema$country, levels = c("Viken/Norway", 
                                                                  "Baden-Wuerttemberg/Germany"))

pred_schema <- pred_schema %>% 
  filter(Monat == 2 | Monat == 8) %>% 
  mutate(Monat = case_when(Monat == 2 ~ "February", 
                           Monat == 8 ~ "August"))

pred_schema$Monat <- factor(pred_schema$Monat, levels = c("February", "August"))
pred_1_schema$Monat <- factor(pred_1_schema$Monat, levels = c("February", "August"))

ggplot(pred_1_schema, aes(x = Stunde+0.5)) +
  geom_line(aes(y = traffic, color = "Traffic"), size = 1, alpha= 0.3) +
  geom_line(aes(y = movement, color = "Wildlife movement"), size = 1, linetype = "dashed", alpha= 0.3) +
  geom_ribbon(aes(ymin = 0, ymax = overlap), 
              fill = "orange", alpha = 0.1) +
  
  geom_ribbon(pred_schema, 
              mapping = aes(x = Stunde+0.5, 
                            ymin = rel.wvc_q25, 
                            ymax = rel.wvc_q95, 
                            fill = "darkred"),
              alpha = 0.7, color = NA) +
  geom_line(pred_schema, 
            mapping = aes(x = Stunde+0.5, y = rel.wvc_mean, 
                          color = "Predicted DVC risk"), 
            size = 1.3) + 
  
  
  
  facet_grid(country~Monat) +
  
  geom_vline(data=filter(pred_schema, Monat == "February" & country == "Baden-Wuerttemberg/Germany"), aes(xintercept= 8.27), linetype = "dashed") +
  geom_vline(data=filter(pred_schema, Monat == "February" & country == "Baden-Wuerttemberg/Germany"), aes(xintercept=16.63), linetype = "dashed") +
  
  geom_vline(data=filter(pred_schema, Monat == "August" & country == "Baden-Wuerttemberg/Germany"), aes(xintercept= 5.37), linetype = "dashed") +
  geom_vline(data=filter(pred_schema, Monat == "August" & country == "Baden-Wuerttemberg/Germany"), aes(xintercept=21.52), linetype = "dashed") +
  
  
  
  geom_vline(data=filter(pred_schema, Monat == "February" & country == "Viken/Norway"), aes(xintercept= 9.3), linetype = "dashed") + 
  geom_vline(data=filter(pred_schema, Monat == "February" & country == "Viken/Norway"), aes(xintercept=15.39), linetype = "dashed") + 
  
  geom_vline(data=filter(pred_schema, Monat == "August" & country == "Viken/Norway"), aes(xintercept= 4), linetype = "dashed") + 
  geom_vline(data=filter(pred_schema, Monat == "August" & country == "Viken/Norway"), aes(xintercept=22.67), linetype = "dashed") + 
  scale_x_continuous(n.breaks = 14) +
  scale_color_manual(values = c("Traffic" = "black", 
                                "Wildlife movement" = "black", 
                                "Predicted DVC risk" = "darkred")) + 
  guides(fill = "none") +
  labs(x = "Hour of the day",
       y = "Relative Intensity",
       color = "") +
  theme_minimal() + 
  theme(legend.position="bottom", 
        text = element_text(size=20), legend.key.width = unit(1, "cm"),
        axis.text.x = element_text(angle = 45, hjust = 1))


ggsave("Analysis/Results/PPM Results/intro_figure_withDVC_combinedanalysis.png",width = 28, height = 20, units = c("cm"), dpi = 300)



########################################
# Detailed twilight analysis ###########
########################################


## Prepare data ####


data_scaled_combined_small <- data_transformed_combined

data_scaled_combined_small$suntime_backscaled <- data_scaled_combined_small$suntime

data_scaled_combined_small$julian <- scale(data_scaled_combined_small$julian)[,1]
data_scaled_combined_small$gam_prediction <- scale(data_scaled_combined_small$gam_prediction)[,1]
data_scaled_combined_small$suntime <- scale(data_scaled_combined_small$suntime)[,1]

data_scaled_combined_small$road.cat[data_scaled_combined_small$road.cat == "A"|
                                      data_scaled_combined_small$road.cat == "Europaveg"] <- "Primary roads"

data_scaled_combined_small$road.cat[data_scaled_combined_small$road.cat == "B"|
                                      data_scaled_combined_small$road.cat == "Riksveg"] <- "Secondary roads"


data_scaled_combined_small$road.cat[data_scaled_combined_small$road.cat == "L"|
                                      data_scaled_combined_small$road.cat == "Fylkesveg"] <- "Tertiary roads"


data_scaled_combined_small$study_area <- as.factor(data_scaled_combined_small$study_area)

data_scaled_combined_small$road.cat <- as.factor(data_scaled_combined_small$road.cat)

summary(data_scaled_combined_small$road.cat)

data_scaled_combined_small$year <- as.factor(data_scaled_combined_small$year)


#traffic rel can differ independently between countries and crep times
data_scaled_combined_small$study_crep <- interaction(
  data_scaled_combined_small$study_area,
  data_scaled_combined_small$crep_time,
  drop = TRUE
)

## DWPR weights #####

# NO
data_scaled_comb_NO  <- data_scaled_combined_small %>% 
  filter(occ == 0 & study_area == "NO") %>%
  slice_sample(n = 372640) %>%  #n_bg[16] from chunk Norway analysis
  rbind(., data_scaled_combined_small %>% 
          filter(occ == 1 & study_area == "NO"))


p.wt_full <- rep(1e-6, nrow(data_scaled_comb_NO))
p.wt_full[data_scaled_comb_NO$occ == 0] <- 4976 / sum(data_scaled_comb_NO$occ == 0)
z_full <- data_scaled_comb_NO$occ / p.wt_full

data_scaled_comb_NO$p.wt <- p.wt_full
data_scaled_comb_NO$z <- z_full

#DE
data_scaled_comb_DE  <- data_scaled_combined_small %>% 
  filter(occ == 0 & study_area == "DE") %>%
  slice_sample(n = 1686930) %>% #n_bg[7] from chunk Germany analysis
  rbind(., data_scaled_combined_small %>% 
          filter(occ == 1 & study_area == "DE"))


p.wt_full <- rep(1e-6, nrow(data_scaled_comb_DE))
p.wt_full[data_scaled_comb_DE$occ == 0] <- 29406 / sum(data_scaled_comb_DE$occ == 0)
z_full <- data_scaled_comb_DE$occ / p.wt_full

data_scaled_comb_DE$p.wt <- p.wt_full
data_scaled_comb_DE$z <- z_full


data_final_small_combined <- rbind(data_scaled_comb_NO, data_scaled_comb_DE)
data_final_small_combined <- data_final_small_combined %>% 
  dplyr::select(p.wt, z, occ, index, road.cat, ts, month, hour, year, julian, gam_prediction, 
                suntime, suntime_backscaled, study_area)

filter <- data_final_small_combined %>% 
  mutate(crep_time = case_when(suntime_backscaled >= pi/2 - pi/6 & 
                                 suntime_backscaled <= pi/2 + pi/6 ~ "dawn", 
                               suntime_backscaled >= 3*pi/2 - pi/6 & 
                                 suntime_backscaled <= 3*pi/2 + pi/6 ~ "dusk")) %>% 
  filter(!is.na(crep_time))

filter$crep_time <- as.factor(filter$crep_time)


## Spatially blocked cross validation####

sb_DE_small <- cv_spatial(
  x = filter %>% filter(study_area == "DE"),
  column = "occ",
  size = 50000,
  k = 5,
  selection = "systematic",
  plot = FALSE,
  report = FALSE
)

sb_NO_small <- cv_spatial(
  x = filter %>% filter(study_area == "NO"),
  column = "occ",
  size = 50000,
  k = 5,
  selection = "systematic",
  plot = FALSE,
  report = FALSE
)


filter_DE <- filter %>% 
  st_drop_geometry() %>% 
  filter(study_area == "DE")
filter_DE$joint_fold <-  sb_DE_small$folds_ids


filter_NO <- filter %>% 
  st_drop_geometry() %>% 
  filter(study_area == "NO")
filter_NO$joint_fold <-  sb_NO_small$folds_ids


data_final_small_combined <- rbind(filter_DE, filter_NO)
data_final_small_combined_save <- data_final_small_combined


#1.5 hours before and after sunrise and sunset

data_final_small_combined <- data_final_small_combined_save %>% 
  filter((suntime_backscaled >= pi/2 - pi/9 & suntime_backscaled <= pi/2 + pi/9)|
           (suntime_backscaled >= 3*pi/2 - pi/9 & suntime_backscaled <= 3*pi/2 + pi/9)) 



########################
# Model selection ######
########################

m1_cv <- list()

for (i in 1:5){
  
  train <- data_final_small_combined[data_final_small_combined$joint_fold != i, ]
  test <- data_final_small_combined[data_final_small_combined$joint_fold == i, ] 
  
  fit <- bam(
    z ~
      study_area +
      s(gam_prediction, by = study_area, k = 3) +
      crep_time +
      road.cat,
    
    family = poisson(),
    data = train,
    weights = p.wt,
    method = "fREML",
    discrete = TRUE
  )
  
  preds <- predict(fit, newdata = test, type = "response")
  
  #metrics
  auc <- pROC::auc(test$occ, preds)
  rmse <- sqrt(mean((test$occ - preds)^2))
  ll <- sum(dpois(test$z, lambda = preds, log = TRUE))
  
  m1_cv[[i]] <- c(auc = auc, rmse = rmse, ll = ll)
}


m1 <- do.call(rbind, m1_cv)

means   <- colMeans(m1)
sds   <- apply(m1, 2, sd)
ses   <- sds / sqrt(nrow(m1))
ci      <- qt(0.975, df = nrow(m1) - 1)

data.frame(
  term   = names(means),
  mean   = means,
  sd     = sds,
  se     = ses,
  lo     = means - ci * ses,
  hi     = means + ci * ses
)

# term          mean           sd           se            lo            hi
# auc   auc  6.348877e-01 2.631212e-02 1.176714e-02  6.022169e-01  6.675585e-01
# rmse rmse  1.502489e+00 9.817578e-02 4.390555e-02  1.380588e+00  1.624391e+00
# ll     ll -2.666450e+10 5.325240e+09 2.381520e+09 -3.327666e+10 -2.005234e+10

m2_cv <- list()

for (i in 1:5){
  
  train <- data_final_small_combined[data_final_small_combined$joint_fold != i, ]
  test <- data_final_small_combined[data_final_small_combined$joint_fold == i, ] 
  
  fit <- bam(
    z ~
      study_area +
      s(gam_prediction, by = study_area, k = 3) +
      crep_time +
      s(gam_prediction, by = crep_time, k = 3) +
      road.cat,
    
    family = poisson(),
    data = train,
    weights = p.wt,
    method = "fREML",
    discrete = TRUE
  )
  
  preds <- predict(fit, newdata = test, type = "response")
  
  #metrics
  auc <- pROC::auc(test$occ, preds)
  rmse <- sqrt(mean((test$occ - preds)^2))
  ll <- sum(dpois(test$z, lambda = preds, log = TRUE))
  
  m2_cv[[i]] <- c(auc = auc, rmse = rmse, ll = ll)
}

m2 <- do.call(rbind, m2_cv)

means   <- colMeans(m2)
sds   <- apply(m2, 2, sd)
ses   <- sds / sqrt(nrow(m2))
ci      <- qt(0.975, df = nrow(m2) - 1)

data.frame(
  term   = names(means),
  mean   = means,
  sd     = sds,
  se     = ses,
  lo     = means - ci * ses,
  hi     = means + ci * ses
)

# term          mean           sd           se            lo            hi
# auc   auc  6.590881e-01 2.204731e-02 9.859858e-03  6.317127e-01  6.864634e-01
# rmse rmse  1.562721e+00 9.788366e-02 4.377490e-02  1.441182e+00  1.684259e+00
# ll     ll -2.659239e+10 5.305792e+09 2.372822e+09 -3.318040e+10 -2.000438e+10


m3_cv <- list()

for (i in 1:5){
  
  train <- data_final_small_combined[data_final_small_combined$joint_fold != i, ]
  test <- data_final_small_combined[data_final_small_combined$joint_fold == i, ] 
  
  fit <- bam(
    z ~
      study_area +
      crep_time +
      s(gam_prediction, by = study_crep, k = 3) +
      road.cat,
    
    family = poisson(),
    data = train,
    weights = p.wt,
    method = "fREML",
    discrete = TRUE
  )
  
  preds <- predict(fit, newdata = test, type = "response")
  
  #metrics
  auc <- pROC::auc(test$occ, preds)
  rmse <- sqrt(mean((test$occ - preds)^2))
  ll <- sum(dpois(test$z, lambda = preds, log = TRUE))
  
  m3_cv[[i]] <- c(auc = auc, rmse = rmse, ll = ll)
}



m3 <- do.call(rbind, m3_cv)

means   <- colMeans(m3)
sds   <- apply(m3, 2, sd)
ses   <- sds / sqrt(nrow(m3))
ci      <- qt(0.975, df = nrow(m3) - 1)

data.frame(
  term   = names(means),
  mean   = means,
  sd     = sds,
  se     = ses,
  lo     = means - ci * ses,
  hi     = means + ci * ses
)

# term          mean           sd           se            lo            hi
# auc   auc  6.598715e-01 2.342196e-02 1.047462e-02  6.307893e-01  6.889537e-01
# rmse rmse  1.568811e+00 9.617799e-02 4.301211e-02  1.449390e+00  1.688232e+00
# ll     ll -2.657762e+10 5.303776e+09 2.371921e+09 -3.316313e+10 -1.999211e+10

############################
# Final twilight model #####
############################

## Bootstrap final model ####


gam2_bs <- list()
bs_count <- 25

for (i in 1:bs_count){
  
  bg_sample <- data_final_small_combined %>%
    filter(occ == 0) %>%
    slice_sample(n = sum(data_final_small_combined$occ == 0), replace = TRUE)
  
  wvc_sample <- data_final_small_combined %>%
    filter(occ == 1) %>%
    slice_sample(n = sum(data_final_small_combined$occ == 1), replace = TRUE)
  
  data_model_bs <- bind_rows(wvc_sample, bg_sample)
  
  gam2_bs[[i]] <- bam(
    z ~
      study_area +
      s(gam_prediction, by = study_area, k = 3) +
      crep_time +
      s(gam_prediction, by = crep_time, k = 3) +
      road.cat,
    
    family = poisson(),
    data = data_model_bs,
    weights = data_model_bs$p.wt,
    method = "fREML",
    discrete = TRUE
  )
  
  print(i)
}

summary(gam2_bs[[1]])


smooth_list <- map(gam2_bs, ~ summary(.x)$s.table %>% as.data.frame() %>% 
                     tibble::rownames_to_column("term"))

param_list <- map(gam2_bs, ~ summary(.x)$p.table %>% as.data.frame() %>%
                    tibble::rownames_to_column("term"))

param_all <- bind_rows(param_list, .id = "model")

param_pool <- param_all %>%
  group_by(term) %>%
  summarise(
    est = mean(Estimate),
    ubar = mean(`Std. Error`^2),
    b = var(Estimate),
    t = ubar + (1 + 1/n()) * b,
    se = sqrt(t),
    z = est / se,
    p = 2 * (1 - pnorm(abs(z)))
  )
param_pool
#   term                       est    ubar        b       t     se     z     p
#   <chr>                    <dbl>   <dbl>    <dbl>   <dbl>  <dbl> <dbl> <dbl>
# 1 (Intercept)             -1.25  0.00756 0.00736  0.0152  0.123  -10.2     0
# 2 crep_timedusk            0.666 0.00179 0.000902 0.00272 0.0522  12.8     0
# 3 road.catSecondary roads  1.22  0.00685 0.00695  0.0141  0.119   10.3     0
# 4 road.catTertiary roads   1.46  0.00629 0.00611  0.0126  0.112   13.0     0
# 5 study_areaNO            -1.06  0.00232 0.00105  0.00342 0.0584 -18.1     0  

smooth_all <- bind_rows(smooth_list, .id = "model")

smooth_pool <- smooth_all %>%
  group_by(term) %>%
  summarise(
    edf_mean = mean(edf),
    edf_var  = var(edf),
    
    chisq_mean = mean(Chi.sq),
    chisq_var  = var(Chi.sq),
    
    p_mean = mean(`p-value`),
    
    # optional: “consensus significance”
    prop_sig = mean(`p-value` < 0.05)
  )

smooth_pool
#  term                            edf_mean  edf_var chisq_mean chisq_var       p_mean prop_sig
#   <chr>                              <dbl>    <dbl>      <dbl>     <dbl>        <dbl>    <dbl>
# 1 s(gam_prediction):crep_timedawn    1.51  0.521         127.      6345. 0.179            0.8 
# 2 s(gam_prediction):crep_timedusk    1.99  0.0105        883.    104244. 0.0400           0.96
# 3 s(gam_prediction):study_areaDE     0.519 0.621          49.1     5619. 0.552            0.36
# 4 s(gam_prediction):study_areaNO     1.98  0.000407      105.      7457. 0.0000000475     1   


## Figure 3 #####


gam_prediction_backscaled <- c(0.01,0.02,0.03,0.04,0.05,
                               0.06,0.07,0.08)

gam_prediction_scaled <- (gam_prediction_backscaled -
                            mean(data_transformed_combined$gam_prediction)) / 
  sd(data_transformed_combined$gam_prediction)


final <- list()

for (i in levels(as.factor(data_final_small_combined$road.cat))) {
  
  # Scaled prediction grid
  nd <- data.frame(gam_prediction = gam_prediction_scaled)
  
  nd$road.cat <- i
  
  # Backscaled grid
  nd_back <- data.frame(gam_prediction = gam_prediction_backscaled)
  
  for (country in c("NO", "DE")) {
    
    # Add study area
    nd$study_area <- country
    
    # Make sure study_area has the same factor levels as in the model
    nd$study_area <- factor(
      nd$study_area,
      levels = levels(data_final_small_combined$study_area)
    )
    
    for (crep in c("dawn", "dusk")) {
      
      # Add crep time
      nd$crep_time <- crep
      
      # Make sure study_area has the same factor levels as in the model
      nd$crep_time <- factor(
        nd$crep_time,
        levels = levels(data_final_small_combined$crep_time)
      )
      # Predictions from bootstrap models
      preds <- lapply(1:bs_count, function(j) {
        predict(
          gam2_bs[[j]],
          newdata = nd,
          type = "response"
        )
      })
      
      preds_df <- as.data.frame(preds)
      colnames(preds_df) <- paste0("model_", 1:bs_count)
      
      # Mean and confidence intervals
      preds_df$mean <- rowMeans(preds_df)
      preds_df$qu25 <- apply(
        preds_df[, 1:bs_count],
        1,
        quantile,
        probs = 0.025
      )
      preds_df$qu95 <- apply(
        preds_df[, 1:bs_count],
        1,
        quantile,
        probs = 0.975
      )
      
      # Add backscaled covariates
      preds_df$gam_prediction <- nd_back$gam_prediction
      
      # Add grouping variables
      preds_df$road.cat <- i
      preds_df$study_area <- country
      preds_df$crep_time <- crep
      
      # Store separately 
      final[[paste(i, country,crep, sep = "_")]] <- preds_df
    }
    
  }
}



suntime_x_traffic <- bind_rows(final)

suntime_x_traffic$road.cat <- factor(suntime_x_traffic$road.cat)



suntime_x_traffic_long <- suntime_x_traffic %>%
  pivot_longer(cols = starts_with("model_"),
               names_to = "model",
               values_to = "value")

suntime_x_traffic <- suntime_x_traffic_long %>% 
  group_by(study_area, crep_time, road.cat, gam_prediction) %>% 
  summarise(
    mean = mean(value),
    qu25 = quantile(value, 0.025),
    qu95 = quantile(value, 0.975),
    .groups = "drop"
  )

suntime_x_traffic$study_area <- factor(suntime_x_traffic$study_area, 
                                       levels = c("NO", "DE"))

(plot_traffic_x_time_since_sunset <- ggplot(suntime_x_traffic %>% filter(study_area == "NO"))  +
    
    geom_ribbon(aes(x = gam_prediction*100, ymin = qu25, 
                    ymax = qu95, fill = road.cat),
                alpha = 0.2, colour = NA) +
    
    geom_line(aes(x = gam_prediction*100, y = mean, col = road.cat),
              linewidth = 1.2) +
    
    scale_color_manual(values = c("lightblue", "palegreen3", "tan2", "darkblue"),
                       name = "Road category") +
    scale_fill_manual(values = c("lightblue", "palegreen3", "tan2", "darkblue"),
                      name = "Road category") +
    
    facet_grid(. ~ crep_time, scales = "free_y") +
    
    scale_x_continuous(
      name = "Relative hourly traffic intensity (in %)"
    ) +
    
    labs(y = "Predicted number of DVC per road km") +
    
    theme_bw() +
    theme(strip.background = element_blank(),
          strip.text.y = element_blank(),
          legend.position = "bottom",
          text = element_text(size = 20),
          axis.text.x = element_text(angle = 45, hjust = 1),
          panel.grid.minor = element_blank()
    ))


ggsave("Analysis/Results/PPM Results/crep_times_traffic_intensity_NO.jpg", 
       plot_traffic_x_time_since_sunset, width = 25, height = 20, 
       units = c("cm"), dpi = 300)
