# server.R
function(input, output, session) {
  
  # 状态提示
  output$status_text <- renderText({
    if (is.null(input$file_upload)) {
      return("请上传数据文件")
    }
    "文件已上传，请选择时期"
  })
  
  # ======================
  # 数据读取和处理
  # ======================
  raw_data <- reactive({
    req(input$file_upload)
    message("=== 读取文件 ===")
    
    file_path <- input$file_upload$datapath
    data <- data.table::fread(file_path, sep = "\t", stringsAsFactors = FALSE, 
                              data.table = FALSE, check.names = FALSE)
    
    clean_data <- data %>%
      filter(is.na(Reverse) | Reverse != "+") %>%
      filter(!grepl("^CON_", `Protein IDs`)) %>%
      mutate(`Master protein IDs` = sub(";.*", "", `Protein IDs`), .after = `Majority protein IDs`)
    
    lfq_cols <- grep("^LFQ intensity", colnames(clean_data), value = TRUE)
    group_names_full <- sub("LFQ intensity ", "", lfq_cols)
    group_base <- sub("-[0-9]+$", "", group_names_full)
    WT_group <- group_base[grepl("WT", group_base)][1]
    treat_groups <- unique(group_base[!grepl("WT", group_base)])
    treat_groups <- treat_groups[order(as.integer(sub("-.*", "", treat_groups)), as.integer(sub(".*-", "", treat_groups)))]
    
    base_col <- paste0("LFQ intensity ", WT_group, "-1")
    base_sum <- sum(as.numeric(clean_data[[base_col]]), na.rm = TRUE)
    
    norm_data <- clean_data
    for (col in lfq_cols) {
      current_sum <- sum(as.numeric(norm_data[[col]]), na.rm = TRUE)
      if (current_sum > 0) {
        norm_data[[paste0("Norm_", col)]] <- as.numeric(norm_data[[col]]) * base_sum / current_sum
      }
    }
    
    unique_col <- grep("^Unique peptides$", colnames(norm_data), value = TRUE)[1]
    filtered_data <- norm_data %>% filter(as.numeric(.data[[unique_col]]) >= 2)
    WT_cols <- grep(paste0("^Norm_LFQ intensity ", WT_group, "-[0-9]+$"), colnames(filtered_data), value = TRUE)
    
    list(
      raw = data,
      clean_data = clean_data,
      norm_data = norm_data,
      filtered_data = filtered_data,
      WT_cols = WT_cols,
      treat_groups = treat_groups,
      unique_col = unique_col,
      WT_group = WT_group
    )
  })
  
  # ======================
  # 差异分析
  # ======================
  analysis_result <- reactive({
    req(raw_data(), input$selected_period)
    
    d <- raw_data()
    fc_up <- input$fc_up
    fc_down <- input$fc_down
    p_cut <- input$p_cut
    selected_group <- input$selected_period
    
    treat_cols <- grep(paste0("^Norm_LFQ intensity ", selected_group, "-[0-9]+$"), 
                       colnames(d$filtered_data), value = TRUE)
    
    data_subset <- d$filtered_data %>%
      select(`Protein IDs`, `Master protein IDs`, 
             all_of(d$unique_col), 
             all_of(treat_cols), all_of(d$WT_cols))
    
    treat_mat <- as.matrix(data_subset[, treat_cols, drop = FALSE])
    wt_mat <- as.matrix(data_subset[, d$WT_cols, drop = FALSE])
    
    treat_mat[treat_mat == 0 | is.na(treat_mat)] <- NA
    wt_mat[wt_mat == 0 | is.na(wt_mat)] <- NA
    
    n_treat <- rowSums(!is.na(treat_mat))
    n_wt <- rowSums(!is.na(wt_mat))
    mean_treat <- rowMeans(treat_mat, na.rm = TRUE)
    mean_wt <- rowMeans(wt_mat, na.rm = TRUE)
    
    FC <- mean_treat / mean_wt
    
    p_values <- sapply(1:nrow(data_subset), function(i) {
      if (n_treat[i] >= 2 && n_wt[i] >= 2) {
        tryCatch({
          t.test(treat_mat[i, !is.na(treat_mat[i,])], 
                 wt_mat[i, !is.na(wt_mat[i,])], 
                 var.equal = TRUE)$p.value
        }, error = function(e) NA_real_)
      } else {
        NA_real_
      }
    })
    
    # 标记调控类型
    regulation <- dplyr::case_when(
      n_treat >= 2 & n_wt == 0 ~ "Increase",
      n_wt >= 2 & n_treat == 0 ~ "Decrease",
      !(is.finite(FC) & FC > 0 & !is.na(p_values)) ~ NA_character_,
      FC > fc_up & p_values < p_cut ~ "Up",
      FC < fc_down & p_values < p_cut ~ "Down",
      TRUE ~ "NS"
    )
    
    # 计算 log2FC 和 log10P
    res <- data_subset %>%
      dplyr::mutate(
        n_treat = n_treat,
        n_WT = n_wt,
        mean_treat = mean_treat,
        mean_WT = mean_wt,
        FC = FC,
        Pvalue = p_values,
        regulation = regulation,
        log2FC = ifelse(is.finite(FC) & FC > 0, log2(FC), NA_real_),
        log10P = ifelse(!is.na(Pvalue) & is.finite(Pvalue), -log10(Pvalue + 1e-10), NA_real_)
      )
    
    # 为 Increase/Decrease 添加位置
    set.seed(123)
    inc_idx <- res$regulation == "Increase" & !is.na(res$regulation)
    dec_idx <- res$regulation == "Decrease" & !is.na(res$regulation)
    
    if(sum(inc_idx, na.rm = TRUE) > 0) {
      res$log2FC[inc_idx] <- 5.3 + runif(sum(inc_idx), -0.3, 0.3)
      res$log10P[inc_idx] <- 2 + runif(sum(inc_idx), 0, 4)
    }
    if(sum(dec_idx, na.rm = TRUE) > 0) {
      res$log2FC[dec_idx] <- -5.3 + runif(sum(dec_idx), -0.3, 0.3)
      res$log10P[dec_idx] <- 2 + runif(sum(dec_idx), 0, 4)
    }
    
    # 过滤掉无效的 regulation
    res <- res %>% filter(!is.na(regulation))
    
    attr(res, "counts") <- list(
      Up = sum(res$regulation == "Up", na.rm = TRUE),
      Down = sum(res$regulation == "Down", na.rm = TRUE),
      Increase = sum(res$regulation == "Increase", na.rm = TRUE),
      Decrease = sum(res$regulation == "Decrease", na.rm = TRUE),
      NS = sum(res$regulation == "NS", na.rm = TRUE)
    )
    
    list(
      group_data = res,
      treat_groups = d$treat_groups,
      fc_up = fc_up,
      fc_down = fc_down,
      p_cut = p_cut
    )
  })
  
  # 生成所有分组结果（用于Excel）
  all_group_data <- reactive({
    req(raw_data())
    d <- raw_data()
    fc_up <- input$fc_up
    fc_down <- input$fc_down
    p_cut <- input$p_cut
    
    group_list <- list()
    for(g in d$treat_groups){
      treat_cols <- grep(paste0("^Norm_LFQ intensity ", g, "-[0-9]+$"), colnames(d$filtered_data), value = TRUE)
      
      data_subset <- d$filtered_data %>%
        select(`Protein IDs`, `Master protein IDs`, all_of(d$unique_col), all_of(treat_cols), all_of(d$WT_cols))
      
      treat_mat <- as.matrix(data_subset[, treat_cols, drop=FALSE])
      wt_mat <- as.matrix(data_subset[, d$WT_cols, drop=FALSE])
      treat_mat[treat_mat==0|is.na(treat_mat)] <- NA
      wt_mat[wt_mat==0|is.na(wt_mat)] <- NA
      
      n_treat <- rowSums(!is.na(treat_mat))
      n_wt <- rowSums(!is.na(wt_mat))
      mean_treat <- rowMeans(treat_mat, na.rm=TRUE)
      mean_wt <- rowMeans(wt_mat, na.rm=TRUE)
      FC <- mean_treat / mean_wt
      
      p_values <- sapply(1:nrow(data_subset), function(i){
        if(n_treat[i]>=2 & n_wt[i]>=2){
          tryCatch(t.test(treat_mat[i,!is.na(treat_mat[i,])], wt_mat[i,!is.na(wt_mat[i,])], var.equal=TRUE)$p.value, error=function(e) NA_real_)
        } else { NA_real_ }
      })
      
      regulation <- case_when(
        n_treat>=2 & n_wt==0 ~ "Increase",
        n_wt>=2 & n_treat==0 ~ "Decrease",
        !(is.finite(FC)&FC>0&!is.na(p_values)) ~ NA_character_,
        FC>fc_up & p_values<p_cut ~ "Up",
        FC<fc_down & p_values<p_cut ~ "Down",
        TRUE ~ "NS"
      )
      
      res <- data_subset %>%
        mutate(n_treat=n_treat, n_WT=n_wt, mean_treat=mean_treat, mean_WT=mean_wt,
               FC=FC, Pvalue=p_values, regulation=regulation,
               log2FC=ifelse(is.finite(FC)&FC>0, log2(FC), NA_real_),
               log10P=ifelse(!is.na(Pvalue)&is.finite(Pvalue), -log10(Pvalue+1e-10), NA_real_)) %>%
        filter(!is.na(regulation))
      
      group_list[[g]] <- res
    }
    
    all_diff <- bind_rows(group_list) %>% filter(regulation != "NS")
    list(g_list = group_list, all_diff = all_diff)
  })
  
  output$select_period <- renderUI({
    tryCatch({
      req(raw_data()$treat_groups)
      selectInput("selected_period", "选择时期", choices = raw_data()$treat_groups)
    }, error = function(e) {
      helpText("请上传正确格式文件")
    })
  })
  
  # ======================
  # 火山图 —— 保留上下调数量显示
  # ======================
  volcano_plot_reactive <- reactive({
    req(analysis_result())
    req(input$selected_period)
    
    res <- analysis_result()
    df <- res$group_data
    req(nrow(df) > 0)
    
    fc_up <- res$fc_up
    fc_down <- res$fc_down
    p_cut <- res$p_cut
    cnt <- attr(df, "counts")
    
    colors <- c(
      "Up" = "#E31A23",
      "Down" = "#1F78B4",
      "Increase" = "#FFB266",
      "Decrease" = "#99CC99",
      "NS" = "#B3B3B3"
    )
    
    p <- ggplot(df, aes(x = log2FC, y = log10P, color = regulation)) +
      geom_point(size = 1.8, alpha = 0.6) +
      scale_color_manual(values = colors) +
      geom_vline(xintercept = log2(c(fc_up, fc_down)), 
                 linetype = "dashed", color = "gray40", alpha = 0.8) +
      geom_hline(yintercept = -log10(p_cut), 
                 linetype = "dashed", color = "gray40", alpha = 0.8) +
      # 白色遮罩
      annotate("rect", xmin = -Inf, xmax = -3, ymin = 6.8, ymax = Inf, fill = "white", alpha = 0.8) +
      annotate("rect", xmin = 3, xmax = Inf, ymin = 6.8, ymax = Inf, fill = "white", alpha = 0.8) +
      # 左侧：Down (Decrease)
      annotate("text", x = -4.5, y = 7.2, label = sprintf("%d", cnt$Down), 
               color = "#1F78B4", fontface = "bold", size = 5, hjust = 1) +
      annotate("text", x = -4.5 + 0.1, y = 7.2, label = sprintf("(%d)", cnt$Decrease), 
               color = "#99CC99", fontface = "bold", size = 5, hjust = 0) +
      # 右侧：Up (Increase)
      annotate("text", x = 4.5, y = 7.2, label = sprintf("%d", cnt$Up), 
               color = "#E31A23", fontface = "bold", size = 5, hjust = 1) +
      annotate("text", x = 4.5 + 0.1, y = 7.2, label = sprintf("(%d)", cnt$Increase), 
               color = "#FFB266", fontface = "bold", size = 5, hjust = 0) +
      coord_cartesian(xlim = c(-6, 6), ylim = c(0, 8)) +
      labs(title = input$selected_period,
           x = expression(Log[2] ~ "Fold Change"),
           y = expression(-Log[10] ~ "P-value")) +
      theme_bw(base_size = 12) +
      theme(
        plot.title = element_text(hjust = 0.5, size = 16, face = "bold"),
        axis.title = element_text(size = 13, face = "bold"),
        axis.text = element_text(size = 10),
        legend.position = "right",
        legend.title = element_blank(),
        legend.text = element_text(size = 10),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        panel.border = element_rect(size = 1.2, color = "black"),
        panel.background = element_rect(fill = "white"),
        plot.background = element_rect(fill = "white")
      ) +
      guides(
        color = guide_legend(
          override.aes = list(size = 4, alpha = 1),
          title = "Regulation Type",
          labels = c(
            "Up" = "Up (FC > cutoff, P < cutoff)",
            "Down" = "Down (FC < cutoff, P < cutoff)",
            "Increase" = "Increase (only in treatment)",
            "Decrease" = "Decrease (only in control)",
            "NS" = "Not Significant"
          )
        )
      )
    
    return(p)
  })
  
  output$volcano_plot <- renderPlot({
    tryCatch({
      volcano_plot_reactive()
    }, error = function(e) {
      plot(0:1, 0:1, type = "n", axes = FALSE, xlab = "", ylab = "")
      text(0.5, 0.5, paste("绘图错误:\n", e$message), cex = 1.2, col = "red", font = 2)
    })
  }, height = 650, width = 800)
  
  # ======================
  # 下载：CSV
  # ======================
  output$download_data <- downloadHandler(
    filename = function() {
      period <- input$selected_period
      paste0("volcano_results_", period, "_", Sys.Date(), ".csv")
    },
    content = function(file) {
      tryCatch({
        res <- analysis_result()
        write.csv(res$group_data, file, row.names = FALSE)
      }, error = function(e) {
        write.csv(data.frame(Error = e$message), file, row.names = FALSE)
      })
    }
  )
  
  # ======================
  # 下载：带格式 Excel
  # ======================
  output$download_excel <- downloadHandler(
    filename = function() {
      paste0("蛋白质组完整分析结果_", Sys.Date(), ".xlsx")
    },
    content = function(file) {
      req(raw_data(), all_group_data())
      d <- raw_data()
      g_data <- all_group_data()
      
      wb <- createWorkbook()
      sheet_names <- c("原始数据","去反库去污染","峰面积归一化","Unique≥2筛选","差异蛋白汇总", d$treat_groups)
      sapply(sheet_names, addWorksheet, wb=wb)
      
      writeData(wb, "原始数据", d$raw)
      writeData(wb, "去反库去污染", d$clean_data)
      writeData(wb, "峰面积归一化", d$norm_data)
      writeData(wb, "Unique≥2筛选", d$filtered_data)
      writeData(wb, "差异蛋白汇总", g_data$all_diff)
      for(g in d$treat_groups) writeData(wb, g, g_data$g_list[[g]])
      
      # 样式
      style_red <- createStyle(fontColour="#C00000", halign="center")
      style_bold <- createStyle(fontColour="black", textDecoration="bold")
      style_up <- createStyle(fontColour="#FF0000")
      style_down <- createStyle(fontColour="#0000FF")
      style_inc <- createStyle(fontColour="#C00000")
      style_dec <- createStyle(fontColour="#0945A5")
      style_ns <- createStyle(fontColour="#7f7e83")
      
      # 上色
      addStyle(wb, "Unique≥2筛选", style_red, rows=1:nrow(d$filtered_data), cols=which(colnames(d$filtered_data)==d$unique_col), gridExpand=T)
      cols_n <- which(colnames(g_data$all_diff) %in% c("n_treat","n_WT"))
      addStyle(wb, "差异蛋白汇总", style_red, rows=1:nrow(g_data$all_diff), cols=cols_n, gridExpand=T)
      
      for(g in d$treat_groups){
        dt <- g_data$g_list[[g]]
        reg_col <- which(colnames(dt)=="regulation")
        n_cols <- which(colnames(dt) %in% c("n_treat","n_WT"))
        
        addStyle(wb, g, style_red, rows=1:nrow(dt), cols=n_cols, gridExpand=T)
        addStyle(wb, g, style_bold, rows=1, cols=reg_col)
        
        rows_up <- which(dt$regulation=="Up")+1
        rows_down <- which(dt$regulation=="Down")+1
        rows_inc <- which(dt$regulation=="Increase")+1
        rows_dec <- which(dt$regulation=="Decrease")+1
        rows_ns <- which(dt$regulation=="NS")+1
        
        if(length(rows_up)>0) addStyle(wb, g, style_up, rows=rows_up, cols=reg_col)
        if(length(rows_down)>0) addStyle(wb, g, style_down, rows=rows_down, cols=reg_col)
        if(length(rows_inc)>0) addStyle(wb, g, style_inc, rows=rows_inc, cols=reg_col)
        if(length(rows_dec)>0) addStyle(wb, g, style_dec, rows=rows_dec, cols=reg_col)
        if(length(rows_ns)>0) addStyle(wb, g, style_ns, rows=rows_ns, cols=reg_col)
      }
      
      # Master protein IDs 标红
      for(sheet in sheet_names){
        df <- switch(sheet,
                     "原始数据"=d$raw, "去反库去污染"=d$clean_data,
                     "峰面积归一化"=d$norm_data, "Unique≥2筛选"=d$filtered_data,
                     "差异蛋白汇总"=g_data$all_diff, g_data$g_list[[sheet]])
        if("Master protein IDs" %in% colnames(df)){
          col_idx <- which(colnames(df)=="Master protein IDs")
          addStyle(wb, sheet, style_red, rows=1:nrow(df), cols=col_idx, gridExpand=T)
        }
      }
      
      saveWorkbook(wb, file, overwrite=TRUE)
    }
  )
  
  # ======================
  # 下载：火山图
  # ======================
  output$download_plot <- downloadHandler(
    filename = function() {
      period <- input$selected_period
      format <- input$plot_format
      paste0("volcano_plot_", period, "_", Sys.Date(), ".", format)
    },
    content = function(file) {
      tryCatch({
        p <- volcano_plot_reactive()
        width_val <- input$plot_width
        height_val <- input$plot_height
        format_val <- input$plot_format
        
        if (format_val == "png") {
          dpi_val <- input$plot_dpi
          ggsave(file, plot = p, width = width_val, height = height_val, dpi = dpi_val)
        } else {
          ggsave(file, plot = p, width = width_val, height = height_val, device = format_val)
        }
      }, error = function(e) {
        format_val <- input$plot_format
        width_val <- input$plot_width
        height_val <- input$plot_height
        
        if (format_val == "png") {
          png(file, width = width_val * 300, height = height_val * 300, res = 300)
        } else if (format_val == "pdf") {
          pdf(file, width = width_val, height = height_val)
        } else {
          svg(file, width = width_val, height = height_val)
        }
        plot(0:1, 0:1, type="n", axes=FALSE, xlab="", ylab="")
        text(0.5, 0.5, paste("错误：", e$message), col="red")
        dev.off()
      })
    }
  )
  
  # 通知
  observeEvent(input$download_data, { showNotification("准备数据...", type="info") })
  observeEvent(input$download_plot, { showNotification("生成图片...", type="info") })
  observeEvent(input$download_excel, { showNotification("生成Excel...", type="info") })
}