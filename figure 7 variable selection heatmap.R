library(tidyverse)
library(viridis)

library(readxl)#read excel
library(rcompanion)#check variance
library(car)#anova
library(emmeans)#multiple comparison
library(multcomp)#multiple comparison
library(multcompView)#multiple comparison
library(dplyr)#getting the means and standard error
library(ggthemes) #畫圖
library(ggplot2) #畫圖
library(scales) #畫圖
library(ggbreak)
library(cowplot)#排圖
library(ggpubr) #存圖
library(dplyr)
library(FSA)
library(ggplot2)
library(rstatix)
library(zoo)
library(patchwork)   # for plot_layout / arranging
library(tidyverse)
library(forcats)
library(ggplot2)

aphid_soil_microclimate_data_clean_for_model <- 
  read_excel("C:/Users/hp/Desktop/aphid soil paper/pest_microclimate_data_2024_spring_and_fall.xlsx")

#aphid soil temp
#daily

# use soybean stage as residual
# Make sure soybean stage is a factor

# Residuals - soybean growing stage
aphid_soil_microclimate_data_clean_for_model$new_soybean_stage <- factor(aphid_soil_microclimate_data_clean_for_model$new_soybean_stage, ordered = FALSE)

# Model aphid abundance by growth stage
model_stage <- lm(aphid_abundance_log ~ new_soybean_stage, data = aphid_soil_microclimate_data_clean_for_model)

# Extract residuals
aphid_soil_microclimate_data_clean_for_model$resid_stage <- residuals(model_stage)
#------------------------------------------------------------------------------------------------------------------------------------------------------------------

spring<-c("2024 spring")
fall <- c("2024 fall")

aphid_soil_microclimate_data_clean_for_model_spring <- aphid_soil_microclimate_data_clean_for_model %>%
  filter (`growing season` == spring)

aphid_soil_microclimate_data_clean_for_model_fall <- aphid_soil_microclimate_data_clean_for_model %>%
  filter (`growing season` == fall)

# 2. Calculate previous week aphid abundance
df <- aphid_soil_microclimate_data_clean_for_model %>%
  arrange(`growing season`, week, block, plot) %>%
  group_by(`growing season`, week, block, plot) %>%
  summarise(mean_abundance = mean(aphid_abundance), .groups = "drop") %>%
  mutate(log_mean_abundance = log10(mean_abundance + 1)) %>%
  arrange(`growing season`, week, block, plot) %>%
  group_by(`growing season`, block, plot) %>%
  mutate(prev_week_log_mean_abundance = lag(log_mean_abundance, 1)) %>%
  ungroup() %>%
  replace_na(list(prev_week_log_mean_abundance = 0))

# 3. Prepare soil abiotic data
soil_microclimate_data <- aphid_soil_microclimate_data_clean_for_model %>%
  select(Date, `growing season`, week, block, plot,
         daily_mean_soil_moisture,soil_moisture_lag, three_day_mean_soil_moisture,five_day_mean_soil_moisture, seven_day_mean_soil_moisture,
         daily_mean_soil_conductivity,soil_EC_lag, three_day_mean_soil_conductivity,five_day_mean_soil_conductivity, seven_day_mean_soil_conductivity)

# 4. Merge all data
model_data <- soil_microclimate_data %>%
  left_join(df, by = c("growing season", "week", "block", "plot")) %>%
  mutate(`growing season` = as.character(`growing season`)) %>%
  drop_na(log_mean_abundance)  # remove incomplete cases

# --- Assumes you already ran steps 1–4 and created `model_data` and `folds` ---

# If MAP and Stage exist in the raw table, bring them into model_data

dev_vars <- aphid_soil_microclimate_data_clean_for_model %>%
  select(Date, `growing season`, week, block, plot,
         MAP, week, new_soybean_stage)

model_data <- model_data %>%
  left_join(dev_vars,
            by = c("Date", "growing season", "week", "block", "plot")) %>%
  mutate(across(any_of(c("MAP","week","new_soybean_stage")),
                ~ factor(.x, ordered = FALSE)))



# Utility: evaluate one model spec with optional stepwise
evaluate_cv <- function(data, folds, formula, use_stepwise = TRUE, outcome = "log_mean_abundance") {
  r2s <- rmses <- numeric(length(folds))
  picked <- vector("list", length(folds))
  
  for (i in seq_along(folds)) {
    idx  <- folds[[i]]
    trn  <- data[-idx, , drop = FALSE]
    tst  <- data[ idx, , drop = FALSE]
    
    fm <- as.formula(formula)
    fit <- lm(fm, data = trn)
    if (use_stepwise) fit <- MASS::stepAIC(fit, trace = FALSE)
    
    pred <- predict(fit, newdata = tst)
    y    <- tst[[outcome]]
    
    rmses[i] <- caret::RMSE(pred, y)
    r2s[i]   <- caret::R2(pred, y)
    
    cn <- names(coef(fit))
    picked[[i]] <- if (length(cn) > 1) cn[-1] else character(0)
  }
  
  tibble(
    RMSE = mean(rmses),
    R2   = mean(r2s),
    selected_vars = list(picked)
  )
}

# Utility: residualize INSIDE each fold (prevents leakage)
# control_var is a string: "MAP" or "new_soybean_stage"
evaluate_residualized_cv <- function(data, folds, control_var,
                                     soil_formula_rhs,     # e.g., "(daily_mean_soil_temp + three_day_mean_soil_temp + seven_day_mean_soil_temp) * `growing season` + prev_week_log_mean_abundance"
                                     use_stepwise = TRUE) {
  
  r2s <- rmses <- numeric(length(folds))
  picked <- vector("list", length(folds))
  
  for (i in seq_along(folds)) {
    idx  <- folds[[i]]
    trn  <- data[-idx, , drop = FALSE]
    tst  <- data[ idx, , drop = FALSE]
    
    # 1) Fit development/time model on TRAIN only
    dev_fm <- as.formula(paste("log_mean_abundance ~", control_var))
    dev_fit <- lm(dev_fm, data = trn)
    
    # 2) Compute residuals for train & test using TRAIN coefficients
    trn$yhat_dev <- predict(dev_fit, newdata = trn)
    tst$yhat_dev <- predict(dev_fit, newdata = tst)
    trn$y_resid  <- trn$log_mean_abundance - trn$yhat_dev
    tst$y_resid  <- tst$log_mean_abundance - tst$yhat_dev
    
    # 3) Fit soil model on TRAIN residuals
    soil_fm <- as.formula(paste("y_resid ~", soil_formula_rhs))
    soil_fit <- lm(soil_fm, data = trn)
    if (use_stepwise) soil_fit <- MASS::stepAIC(soil_fit, trace = FALSE)
    
    # 4) Predict residuals on TEST and score vs true residuals
    pred_resid <- predict(soil_fit, newdata = tst)
    rmses[i] <- caret::RMSE(pred_resid, tst$y_resid)
    r2s[i]   <- caret::R2(pred_resid, tst$y_resid)
    
    cn <- names(coef(soil_fit))
    picked[[i]] <- if (length(cn) > 1) cn[-1] else character(0)
  }
  
  tibble(
    RMSE = mean(rmses),
    R2   = mean(r2s),
    selected_vars = list(picked)
  )
}

# -------------------------
# Model sets to compare
# -------------------------

# RHS building blocks
rhs_moisture <- "(daily_mean_soil_moisture + soil_moisture_lag+ three_day_mean_soil_moisture + five_day_mean_soil_moisture +seven_day_mean_soil_moisture) * `growing season`"
rhs_ec       <- "(daily_mean_soil_conductivity + soil_EC_lag + three_day_mean_soil_conductivity + five_day_mean_soil_conductivity + seven_day_mean_soil_conductivity) * `growing season`"
rhs_water    <- paste(rhs_moisture, rhs_ec, sep = " + ")



# Baseline (your current): soil + prev week + season

MAP_specs_predictors <- list(
  Moisture_only    = paste("log_mean_abundance ~ prev_week_log_mean_abundance + MAP *", rhs_moisture),
  EC_only          = paste("log_mean_abundance ~ prev_week_log_mean_abundance + MAP *", rhs_ec),
  
  Water_only       = paste("log_mean_abundance ~ prev_week_log_mean_abundance + MAP *", rhs_water)
)


# set seeds folds
set.seed(123)
folds <- caret::createFolds(model_data$log_mean_abundance, k = 10, returnTrain = FALSE)
length(folds); sapply(folds, length)  # quick check


# Evaluate predictor models


MAP_results_predictors <- purrr::map_dfr(names(MAP_specs_predictors), function(nm) {
  evaluate_cv(model_data, folds, MAP_specs_predictors[[nm]], use_stepwise = TRUE) %>%
    mutate(setting = nm)
})

# Residualized outcomes (no leakage), soil model uses prev_week + soil + season
soil_rhs_moisture_with_prev <- paste("prev_week_log_mean_abundance +", rhs_moisture)

soil_rhs_ec_with_prev <- paste("prev_week_log_mean_abundance +", rhs_ec)

soil_rhs_water_with_prev <- paste("prev_week_log_mean_abundance +", rhs_water)

results_residualized <- bind_rows(
  evaluate_residualized_cv(model_data, folds, control_var = "MAP",
                           soil_formula_rhs = soil_rhs_ec_with_prev, use_stepwise = TRUE) %>%
    mutate(setting = "Residual_by_MAP -> Soil Moisture"),
  evaluate_residualized_cv(model_data, folds, control_var = "MAP",
                           soil_formula_rhs = soil_rhs_ec_with_prev, use_stepwise = TRUE) %>%
    mutate(setting = "Residual_by_MAP -> Soil EC"),
  evaluate_residualized_cv(model_data, folds, control_var = "MAP",
                           soil_formula_rhs = soil_rhs_water_with_prev, use_stepwise = TRUE) %>%
    mutate(setting = "Residual_by_MAP -> Soil Water")
)



# Combine and view
MAP_results <- bind_rows(MAP_results_predictors, results_residualized) %>%
  arrange(desc(R2))

print(MAP_results)




# 10. Save as CSV or prepare Markdown table for report
write_csv(MAP_results, "MAP_results_20251020.csv")

library(dplyr)
library(purrr)
library(tidyr)
library(stringr)
library(ggplot2)
library(forcats)

# 假設 model_data, folds, rhs_moisture, rhs_ec, rhs_water, evaluate_cv 已定義
# 並且 MAP_results_predictors 已經成功執行（從您貼出的代碼看來已執行）

# 建立一個命名向量 (Named Vector) 來定義新的標籤和順序
# 您的設定與數據準備步驟 (無須修改)
setting_labels <- c(
  "Moisture_only" = "Moisture",
  "EC_only"       = "EC",
  "Water_only"    = "Moisture + EC"
)

# 1. 在 MAP_results_predictors 階段就處理 setting 欄位 (無須修改)
MAP_results_processed <- MAP_results_predictors %>%
  # 轉換成 Factor
  mutate(setting = factor(setting, levels = names(setting_labels)))

# 2. 重新執行數據處理（修正計數步驟）
total_folds <- length(folds)

MAP_freq_faceted <- MAP_results_processed %>%
  transmute(setting, picked = selected_vars) %>%
  mutate(fold_terms = map(picked, ~ unlist(.x))) %>%
  select(setting, fold_terms) %>%
  unnest_longer(fold_terms, values_to = "term") %>%
  filter(term != "(Intercept)") %>%
  # 清理名稱（略）
  mutate(
    term = term %>%
      str_replace_all("`growing season`", " ") %>%
      str_replace_all("prev_week_log_mean_abundance", "Prev. aphids ") %>%
      str_replace_all("MAP", "MAP: ") %>%
      str_replace_all("daily_mean_soil_moisture",  "Mois. daily") %>%
      str_replace_all("soil_moisture_lag",  "Mois. 1-day") %>%
      str_replace_all("three_day_mean_soil_moisture","Mois. 3-day") %>%
      str_replace_all("five_day_mean_soil_moisture","Mois. 5-day") %>%
      str_replace_all("seven_day_mean_soil_moisture","Mois. 7-day") %>%
      # 修正：您將五日和三日 EC 都替換成了 EC (3-day)，建議將五日修正為 5-day
      str_replace_all("daily_mean_soil_conductivity","EC daily") %>% 
      str_replace_all("soil_EC_lag","EC 1-day") %>%
      str_replace_all("three_day_mean_soil_conductivity","EC 3-day") %>%
      str_replace_all("five_day_mean_soil_conductivity","EC 5-day") %>% 
      str_replace_all("seven_day_mean_soil_conductivity","EC 7-day")
  ) %>%
  
  # **** 關鍵修正：在計數時保留 setting 欄位 ****
  count(setting, term, sort = TRUE, name = "n_selected") %>%
  
  mutate(freq = n_selected / total_folds)

# 繪圖步驟 (無須修改)
p_freq_faceted <- ggplot(MAP_freq_faceted, aes(x = fct_reorder(term, n_selected), y = n_selected)) +
  geom_col(fill = "#56B4E9") +
  coord_flip() +
  
  # facet_wrap 確保順序和標籤正確
  facet_wrap(~ setting, 
             scales = "free_y", 
             ncol = 3,
             labeller = labeller(setting = setting_labels)) + 
  labs(
    x = NULL, y = "Selection count (times)",
    title = "StepAIC Selection Count by Model Specification (10-fold CV)"
  ) +
  theme_minimal() + 
  theme(
    plot.title = element_text(size = 12, face = "bold", hjust = 0.5),
    strip.text = element_text(size = 11, face = "bold")
  )

# 顯示圖表
p_freq_faceted

ggsave("MAP_variables_selection_2025_10_20.png", 
       plot = p_freq_faceted, width = 27, height = 18, units = "cm", dpi = 300)

# =========================================================================
# 步驟 1：數據準備和自定義排序
# 假設 MAP_freq_faceted 和 MAP_freq_total 已經存在
# =========================================================================

# 1. 計算每個變數的總被選次數 (已執行)
MAP_freq_total <- MAP_freq_faceted %>%
  group_by(term) %>%
  summarise(total_n_selected = sum(n_selected), .groups = "drop")

# 2. 創建排序變數 (term_order_value)
MAP_freq_sorted <- MAP_freq_faceted %>%
  left_join(MAP_freq_total, by = "term") %>%
  mutate(
    # 定義分組邏輯：數值越小越靠上
    group_priority = case_when(
      # 1. Prev. aphids
      str_detect(term, "^Prev\\. aphids") ~ 1,     
      
      # 2. Mois without interaction (Mois. 但沒有 :)
      str_detect(term, "^Mois\\.") & !str_detect(term, ":") ~ 2,
      
      # 3. EC without interaction (EC 但沒有 :)
      str_detect(term, "^EC") & !str_detect(term, ":") ~ 3,
      
      # 4. mois with season, MAP interactions (包含 : 且包含 Mois.)
      str_detect(term, ":") & str_detect(term, "Mois\\.") ~ 4, 
      
      # 5. EC with interactions (包含 : 且包含 EC)
      str_detect(term, ":") & str_detect(term, "EC") ~ 5,
      
      # 6. Others
      TRUE ~ 6      
    ),
    # 計算排序數值：數字越小越靠上
    term_order_value = group_priority * 100 - total_n_selected
  )

# 3. 根據 term_order_value 排序資料框，並設定因子水準 (關鍵修正)
# 我們需要一個包含所有 term 且排序正確的向量來設定因子水準。

# a. 建立排序正確的 term 向量 (只需取唯一值)
term_levels <- MAP_freq_sorted %>%
  select(term, term_order_value) %>%
  distinct() %>%
  # 排序：term_order_value 升序
  arrange(term_order_value) %>% 
  pull(term) # 提取排序後的變數名稱向量

# b. 將 term 轉換為因子，並使用上一步驟建立的正確水準順序
MAP_freq_sorted <- MAP_freq_sorted %>%
  mutate(
    term = factor(term, levels = term_levels)
  )



# =========================================================================
# 假設您已執行以下步驟，計算出 MAP_freq_sorted
# (包含 term, setting, n_selected, total_n_selected, group_priority, term_order_value)
# =========================================================================

# 1. 建立排序正確的 term 向量
term_levels <- MAP_freq_sorted %>%
  select(term, term_order_value) %>%
  distinct() %>%
  # 排序：term_order_value 升序 (數字小者靠前/靠上)
  arrange(term_order_value) %>% 
  pull(term)

# 2. **修正排序方向 (由上到下): 反轉 term_levels**
# 因為 ggplot 預設是從底部往上畫，如果我們希望 Prev. aphids 在最頂部
# 且 group_priority=1 已經確保了 Prev. aphids 排在前面，
# 我們需要反轉這個向量，才能讓 ggplot 從上到下正確顯示。
term_levels_reversed <- rev(term_levels)

# 3. 將 term 轉換為因子，並使用反轉後的正確水準順序
MAP_freq_sorted <- MAP_freq_sorted %>%
  mutate(
    term = factor(term, levels = term_levels_reversed),
    setting = factor(setting, levels = c("Moisture_only", "EC_only", "Water_only"))
  )


# =========================================================================
# 步驟 4：熱圖繪製 (修正顏色)
# =========================================================================

# 定義三種顏色 (例如：藍、綠、橘)
color_moisture <- "#1f77b4" # 藍色系
color_ec       <- "#2ca02c" # 綠色系
color_water    <- "#ff7f0e" # 橘色系

p_heatmap_custom <- ggplot(MAP_freq_sorted, aes(x = setting, y = term)) +
  
  # 繪製矩形：使用 fill 映射 n_selected
  # 注意：我們使用一個 group/facet 的變通方法來實現多色階
  geom_tile(aes(fill = n_selected), color = "white", linewidth = 0.5) +
  
  # 顯示數值
  geom_text(
    aes(label = n_selected),
    color = "black", 
    size = 3.5, 
    fontface = "bold"
  ) +
  
  # 使用 scale_fill_manual 來為每個 setting 應用不同的顏色漸變
  # 這裡使用 facet 結合不同的 scale 實現是比較複雜的。
  # 最簡單的方法是使用 ggh4x 函式庫的 `facet_wrap_with_custom_scales`，
  # 但為了避免引入新的函式庫，我們採用手動分層繪圖的變通方法：
  
  # 1. Moisture_only (藍色漸變)
  new_layer(data = filter(MAP_freq_sorted, setting == "Moisture_only"),
            geom_tile(aes(fill = n_selected), color = "white", linewidth = 0.5)) +
  scale_fill_gradient(
    low  = lighten(color_moisture, 0.7),
    high = color_moisture,
    limits = c(0, 10),
    name   = "Moisture\nSelection"
  ) +
  
  # 2. EC_only (綠色漸變)
  new_layer(data = filter(MAP_freq_sorted, setting == "EC_only"),
            geom_tile(aes(fill = n_selected), color = "white", linewidth = 0.5)) +
  scale_fill_gradient(
    low  = lighten(color_ec, 0.7),
    high = color_ec,
    limits = c(0, 10),
    name   = "EC\nSelection"
  ) +
  
  # 3. Water_only (橘色漸變)
  new_layer(data = filter(MAP_freq_sorted, setting == "Water_only"),
            geom_tile(aes(fill = n_selected), color = "white", linewidth = 0.5)) +
  scale_fill_gradient(
    low  = lighten(color_water, 0.7),
    high = color_water,
    limits = c(0, 10),
    name   = "Water\nSelection"
  ) +
  
  # 重新定義 X 軸順序
  scale_x_discrete(limits = c("Moisture_only", "EC_only", "Water_only")) +
  
  # 座標軸和標籤設定
  labs(
    title = "Variable Selection Count Across Models (Custom Colors)",
    x     = "Model Specification",
    y     = "Variable Term"
  ) +
  
  # 主題設定
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1, face = "bold"),
    axis.text.y = element_text(size = 9.5),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.title.y = element_blank(),
    # 由於有多個 fill scale，這會產生多個圖例，需要手動調整或使用更複雜的工具
    legend.position = "right"
  )

# 顯示熱圖
print(p_heatmap_custom)

# 備註：上述多個 scale_fill_gradient 的寫法在標準 ggplot2 中會報錯 (使用同一個 aes)。
# 這是 ggplot2 的限制：一個美學映射 (e.g., fill) 只能有一個比例尺 (scale)。

# =========================================================================
# 💡 替代方案 (最標準且易於實現): 使用 facet 拆圖並自定義顏色
# =========================================================================

p_heatmap_faceted_colors <- ggplot(MAP_freq_sorted, aes(x = setting, y = term)) +
  geom_tile(aes(fill = n_selected), color = "white", linewidth = 0.5) +
  geom_text(
    aes(label = n_selected),
    color = "black", size = 3.5, fontface = "bold"
  ) +
  
  # 將三個 Model Specifications 放在 X 軸上
  # 確保 term 排序是正確的
  
  # 使用 facet_grid 或 facet_wrap 來分隔 X 軸，並在主題中隱藏 facet 標籤
  
  # 注意：在標準 ggplot2 中，您無法在同一張圖上為不同的 facet 應用不同的 fill scale。
  # 這是 ggplot2 的重大限制。
  
  # 最標準的解決方案仍然是：
  # 1. 保持單一顏色漸變 (如您現在的藍色)。
# 2. 或使用 ggh4x 函式庫來實現多色階。

# 如果必須在**不引入新函式庫**的情況下實現不同顏色，我們必須手動繪製，或放棄熱圖，改成長條圖。

# **若您決定接受單一色階，但希望排序正確，請使用以下代碼：**

p_heatmap_final_sorted <- ggplot(MAP_freq_sorted, aes(x = setting, y = term)) +
  geom_tile(aes(fill = n_selected), color = "white", linewidth = 0.5) +
  geom_text(aes(label = n_selected), color = "black", size = 3.5, fontface = "bold") +
  
  # 保持單一顏色漸變
  scale_fill_gradient(
    low  = "#deebf7", 
    high = "#3182bd", 
    limits = c(0, 10),
    breaks = seq(0, 10, by = 2),
    name   = "Selection\ncount"
  ) +
  
scale_x_discrete(
  # 更改 X 軸顯示名稱 (Labels)
  labels = c(
    "Moisture_only" = "Moisture", 
    "EC_only" = "EC", 
    "Water_only" = "Moisture + EC"
  ),
  # 關鍵修正：將 X 軸標籤和刻度移動到上方 (top)
  position = "top" 
) +
  
  labs(
    title = "", # 建議設定一個標題
    x     = "", # 將 X 軸標題設定為您想要的新名稱
    y     = ""
  ) +
  
  theme_minimal(base_size = 12) +
  theme(
    # -------------------------------------------------------------------
    # 調整 X 軸主題設定
    # -------------------------------------------------------------------
    axis.text.x = element_text(
      angle = 0,               # 角度設為 0 度 (水平)
      hjust = 0.5,             # 居中對齊
      face = "bold",
      size = 11
    ),
    
    # 由於 X 軸已在上方，調整軸標題的邊界，確保與上方圖邊界保持距離
    axis.title.x = element_text(
      size = 12,
      margin = margin(b = 10), # 增加 X 軸標題與圖表區域下方的距離
      face = "bold"
    ),
    
    # 移除 theme() 中不必要的或產生警告的設定
    # 🚨 注意：這裡我們移除了 axis.position.x = "top"
    
    # 調整其他主題設定
    axis.text.y = element_text(size = 10),
    plot.title = element_blank(),
    axis.title.y = element_blank(),
    legend.position = "none"
  )

print(p_heatmap_final_sorted)


ggsave("MAP_variables_selection_2025_11_17.png", 
       plot = p_heatmap_final_sorted, width = 18, height = 24, units = "cm", dpi = 300)
