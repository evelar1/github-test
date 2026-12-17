# View six research figures in the current R graphics device or export 300 dpi PNGs.
read_study_result <- function(name, ...) read.csv(file.path("results", paste0(name, ".csv")), ...)

build_study_plots <- function() {
  library(ggplot2)
  font <- if (.Platform$OS.type == "windows") "Microsoft YaHei" else "sans"
  paper <- theme_minimal(base_size = 13, base_family = font) +
    theme(panel.grid.minor = element_blank(), legend.position = "top",
          plot.title = element_text(face = "bold"), plot.title.position = "plot",
          strip.text = element_text(face = "bold"), panel.spacing = grid::unit(0.8, "lines"),
          plot.background = element_rect(fill = "white", colour = NA))
  names_zh <- c(SVM = "SVM", Tree = "决策树", Neural = "神经网络")
  palette <- c(SVM = "#236D9A", Tree = "#AA5134", Neural = "#197B69")
  values <- read_study_result("forecast_windows")
  field <- c("RSRP", "RSRQ", "SNR", "CQI", "Speed", "DL_bitrate")
  variables <- c("RSRP（dBm）", "RSRQ（dB）", "SNR（dB）", "CQI", "速度（km/h）", "未来速率（Mbps）")
  raw_files <- list.files("data/5G-production-dataset/Download", "\\.csv$",
                          recursive = TRUE, full.names = TRUE)
  raw <- do.call(rbind, lapply(raw_files, function(f) {
    read.csv(f, na.strings = c("", "-"))[field]
  }))
  raw$DL_bitrate <- raw$DL_bitrate / 1000
  long <- stack(raw)
  levels(long$ind) <- c(variables[1:5], "下行速率（Mbps）")
  distribution <- ggplot(long, aes(values)) +
    geom_histogram(bins = 28, fill = "#478496", colour = "white", linewidth = 0.16, na.rm = TRUE) +
    facet_wrap(~ind, scales = "free_x", ncol = 3) +
    labs(title = "原始文件下载日志中的连续变量", x = NULL, y = "记录数") + paper

  matrix_plot <- function(mat, title, legend, hide_diagonal = FALSE) {
    cells <- as.data.frame(as.table(mat))
    names(cells) <- c("row", "col", "value")
    cells$row <- factor(cells$row, levels = rev(rownames(mat)))
    if (hide_diagonal) cells$value[as.character(cells$row) == as.character(cells$col)] <- NA
    ggplot(cells, aes(col, row, fill = value)) +
      geom_tile(colour = "white", linewidth = .7) +
      geom_text(aes(label = ifelse(is.na(value), "—", sprintf("%.2f", value)),
                    colour = !is.na(value) & abs(value) > 0.64), family = font, size = 4) +
      scale_colour_manual(values = c("FALSE" = "#1E3138", "TRUE" = "white"), guide = "none") +
      scale_fill_gradient2(low = "#205E91", mid = "#FBF8EE", high = "#A14440",
                           limits = c(-1, 1), na.value = "#EDF0F3") +
      coord_equal() + labs(title = title, fill = legend, x = NULL, y = NULL) +
      paper + theme(panel.grid = element_blank())
  }
  cor_mat <- as.matrix(read_study_result("correlation_matrix", row.names = 1))
  dimnames(cor_mat) <- list(variables, variables)
  correlation <- matrix_plot(cor_mat, "Pearson 相关矩阵", "相关系数", TRUE) +
    theme(axis.text.x = element_text(angle = 30, hjust = 1))
  loadings <- matrix_plot(as.matrix(read_study_result("pca_loadings", row.names = 1)),
                          "A  主成分载荷", "载荷")
  variance <- read_study_result("pca_variance")
  component_count <- sum(variance$retained)
  variance_plot <- ggplot(variance, aes(component)) +
    geom_col(aes(y = share), width = .58, fill = "#A2C6CC") +
    geom_hline(yintercept = .85, linetype = 2, colour = "#AB513B") +
    geom_vline(xintercept = component_count, linetype = 3, colour = "#197B69") +
    geom_line(aes(y = cumulative), colour = "#197B69", linewidth = .8) +
    geom_point(aes(y = cumulative), colour = "#197B69", size = 2.7) +
    scale_x_continuous(breaks = variance$component, labels = paste0("PC", variance$component)) +
    scale_y_continuous(labels = scales::label_percent(), limits = c(0, 1.05)) +
    labs(title = "B  方差解释率", subtitle = paste0("柱：单项｜线：累计｜85% 门槛保留 ", component_count, " 项"),
         x = NULL, y = "解释率") + paper

  # Lay out the real fitted rpart tree using the binary node IDs.
  tree <- readRDS("results/decision_tree.rds")
  frame <- tree$frame
  node <- as.integer(rownames(frame))
  leaf <- frame$var == "<leaf>"
  depth <- floor(log2(node))
  xloc <- numeric(nrow(frame))
  xloc[leaf] <- seq_len(sum(leaf))
  for (i in rev(which(!leaf))) xloc[i] <- mean(xloc[match(node[i] * 2 + 0:1, node)])
  node_labels <- labels(tree, pretty = 0, minlength = 0)
  nodes <- data.frame(x = xloc, y = -depth, leaf = leaf,
                      label = sprintf("%s\nn=%d｜低速 %.0f%%",
                                      ifelse(frame$yval == 2, "低速", "正常"),
                                      frame$n, 100 * frame$yval2[, 5]))
  children <- which(node != 1)
  parent <- match(node[children] %/% 2, node)
  edges <- data.frame(x = xloc[parent], y = -depth[parent], xend = xloc[children],
                      yend = -depth[children], rule = node_labels[children])
  tree_plot <- ggplot() +
    geom_segment(data = edges, aes(x, y, xend = xend, yend = yend), colour = "#87939A") +
    geom_label(data = edges, aes((x + xend)/2, (y + yend)/2, label = rule),
               family = font, size = 3, fill = "white", linewidth = 0) +
    geom_label(data = nodes, aes(x, y, label = label, fill = leaf), family = font, size = 3.4,
               linewidth = 0.3, label.padding = grid::unit(0.24, "lines")) +
    scale_fill_manual(values = c("FALSE" = "#E7EFF2", "TRUE" = "#D4EBE4"), guide = "none") +
    scale_x_continuous(expand = expansion(add = 0.59)) +
    scale_y_continuous(expand = expansion(add = 0.32)) +
    labs(title = "决策树的实际分裂规则", subtitle = "节点显示预测类别、训练窗口数和低速比例") +
    paper + theme(axis.text = element_blank(), axis.title = element_blank(), panel.grid = element_blank())

  confusion <- read_study_result("confusion")
  confusion$actual <- factor(confusion$actual, levels = c("Normal", "Low"), labels = c("正常", "低速"))
  confusion$predicted <- factor(confusion$predicted, levels = c("Low", "Normal"), labels = c("低速", "正常"))
  confusion$share <- confusion$count / ave(confusion$count, confusion$model, confusion$actual, FUN = sum)
  cm <- ggplot(confusion, aes(predicted, actual, fill = share)) +
    geom_tile(colour = "white", linewidth = 1) +
    geom_text(aes(label = sprintf("%d\n%.1f%%", count, share*100), colour = share > .6),
              family = font, size = 4.5) +
    scale_colour_manual(values = c("FALSE" = "#173441", "TRUE" = "white"), guide = "none") +
    scale_fill_gradient(low = "#F1F6F7", high = "#176477", labels = scales::label_percent(),
                        limits = c(0, 1)) +
    facet_wrap(~model, nrow = 1, labeller = as_labeller(names_zh)) + coord_equal() +
    labs(title = "测试集混淆矩阵", subtitle = "每格为窗口数及其在该真实类别中的比例",
         x = "预测类别", y = "真实类别", fill = "行内比例") +
    paper + theme(panel.grid = element_blank())

  curves <- read_study_result("curves")
  baseline <- mean(values$truth[values$dataset == "Test"] == "Low")
  curve_style <- list(scale_colour_manual(values = palette, labels = names_zh),
                      scale_x_continuous(labels = scales::label_percent()),
                      scale_y_continuous(labels = scales::label_percent()),
                      coord_cartesian(xlim = c(0,1), ylim = c(0,1)), paper)
  pr <- ggplot(curves, aes(recall, precision, colour = model)) +
    geom_hline(yintercept = baseline, linetype = 2, colour = "grey55") +
    geom_step(direction = "vh", linewidth = .8) + curve_style +
    labs(title = "A  PR 曲线", subtitle = "虚线为测试集低速比例",
         x = "召回率", y = "精确率", colour = NULL)
  roc <- ggplot(curves, aes(fpr, recall, colour = model)) +
    geom_abline(slope = 1, intercept = 0, linetype = 2, colour = "grey55") +
    geom_path(linewidth = .8) + curve_style +
    labs(title = "B  ROC 曲线", x = "假阳性率", y = "真正率", colour = NULL)

  list(distribution = list(list(distribution), 1, 9, 5.3),
       correlation_heatmap = list(list(correlation), 1, 7.8, 6),
       pca_overview = list(list(loadings, variance_plot), 2, 9.2, 4.4),
       decision_tree = list(list(tree_plot), 1, 9.5, 5.7),
       confusion_matrices = list(list(cm), 1, 9.1, 4.4),
       model_curves = list(list(pr, roc), 2, 9.4, 4.6))
}

draw_study_panel <- function(plots, columns) {
  grid::grid.newpage()
  grid::pushViewport(grid::viewport(layout = grid::grid.layout(ceiling(length(plots)/columns), columns)))
  on.exit(grid::popViewport())
  for (i in seq_along(plots)) print(plots[[i]], vp = grid::viewport(
    layout.pos.row = (i-1) %/% columns + 1, layout.pos.col = (i-1) %% columns + 1))
}

show_study_plot <- function(number = 1L) {
  stopifnot(length(number) > 0, all(number %in% 1:6))
  figures <- build_study_plots()
  for (i in number) draw_study_panel(figures[[i]][[1]], figures[[i]][[2]])
  invisible(NULL)
}

export_study_plots <- function() {
  figures <- build_study_plots()
  for (name in names(figures)) {
    figure <- figures[[name]]
    ragg::agg_png(file.path("results", paste0(name, ".png")), width = figure[[3]],
                  height = figure[[4]], units = "in", res = 300, background = "white")
    tryCatch(draw_study_panel(figure[[1]], figure[[2]]), finally = grDevices::dev.off())
  }
  invisible(NULL)
}
