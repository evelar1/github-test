# Run from the project directory with Rscript analysis.R.
root <- "data/5G-production-dataset/Download"
files <- list.files(root, "\\.csv$", recursive = TRUE, full.names = TRUE)
stopifnot(length(files) > 0)# get data
dir.create("results", showWarnings = FALSE)
signals <- c("RSRP", "RSRQ", "SNR", "CQI")
fields <- c(signals, "Speed", "DL_bitrate")
raw_traces <- lapply(files, read.csv, na.strings = c("", "-"))
read_trace <- function(x, file) {
  x$second <- as.numeric(as.POSIXct(x$Timestamp, "%Y.%m.%d_%H.%M.%S", tz = "UTC"))
  x <- subset(x, State == "D" & is.finite(second))
  x <- aggregate(x[fields], list(second = x$second), mean, na.rm = TRUE)
  x$trace <- basename(file)
  x$scenario <- basename(dirname(file))
  x
}
traces <- Map(read_trace, raw_traces, files)
seconds <- do.call(rbind, traces)
write.csv(seconds, "results/download_seconds.csv", row.names = FALSE)

# At second t, use only observations through t. Forecast a five-second
# low-rate window, starting five seconds later. Require all ten sampled
# seconds across the two separate windows and keep real zero rates.
make_windows <- function(x) {
  rate <- x$DL_bitrate
  past <- outer(x$second, -4:0, "+")
  future <- outer(x$second, 5:9, "+")
  idx <- function(times) matrix(match(times, x$second), nrow = nrow(times))
  past_index <- idx(past)
  future_index <- idx(future)
  read_matrix <- function(v, i) matrix(v[i], nrow = nrow(i))
  candidates <- x[c("trace", "scenario", "second")]
  candidates$future_kbps <- rowMeans(read_matrix(rate, future_index))
  for (name in c(signals, "Speed")) {
    candidates[[name]] <- rowMeans(read_matrix(x[[name]], past_index))
  }
  candidates <- candidates[complete.cases(candidates), ]
  candidates
}
windows_by_trace <- lapply(traces, make_windows)
audit <- data.frame(
  trace = basename(files),
  scenario = basename(dirname(files)),
  raw_records = vapply(raw_traces, nrow, integer(1)),
  active_records = vapply(raw_traces, function(x) sum(x$State == "D", na.rm = TRUE), integer(1)),
  active_seconds = lengths(lapply(traces, function(x) x$second)),
  usable_windows = lengths(lapply(windows_by_trace, function(x) x$second))
)
write.csv(audit, "results/trace_audit.csv", row.names = FALSE)
print(aggregate(cbind(active_seconds, usable_windows) ~ scenario, audit, sum))
windows <- do.call(rbind, windows_by_trace)
stopifnot(nrow(windows) > 0)
save_result <- function(x, name, row.names = FALSE) {
  write.csv(x, file.path("results", paste0(name, ".csv")), row.names = row.names)
}
packages <- c("e1071", "rpart", "nnet", "ggplot2", "ragg")
missing <- packages[!vapply(packages, requireNamespace, logical(1), quietly = TRUE)]
if (length(missing)) stop("Install required R packages: ", paste(missing, collapse = ", "))

raw <- do.call(rbind, lapply(raw_traces, function(x) x[c(fields, "NetworkMode")]))
describe <- function(x) {
  c(n = sum(is.finite(x)), missing = sum(!is.finite(x)),
    mean = mean(x, na.rm = TRUE), sd = sd(x, na.rm = TRUE), median = median(x, na.rm = TRUE),
    min = min(x, na.rm = TRUE), max = max(x, na.rm = TRUE),
    q1 = unname(quantile(x, 0.25, na.rm = TRUE)), q3 = unname(quantile(x, 0.75, na.rm = TRUE)))
}
describe_table <- function(x) data.frame(variable = names(x),
                                          t(vapply(x, describe, numeric(9))))
save_result(describe_table(raw[fields]), "raw_statistics")
save_result(as.data.frame(table(mode = raw$NetworkMode, useNA = "ifany")), "raw_network_modes")
windows$Driving <- as.integer(windows$scenario == "Driving")
windows$truth <- factor(ifelse(windows$future_kbps <= 10000, "Low", "Normal"),
                        levels = c("Normal", "Low"))
continuous <- c(signals, "Speed", "future_kbps")
save_result(describe_table(windows[continuous]), "descriptive_statistics")
save_result(cor(windows[continuous]), "correlation_matrix", row.names = TRUE)

set.seed(2026)
groups <- split(windows$trace, windows$scenario)
assignment <- do.call(rbind, lapply(names(groups), function(scenario) {
  ids <- sort(unique(groups[[scenario]]))
  stopifnot(length(ids) >= 2)
  selected <- sample(ids, max(1, floor(length(ids) * 0.2)))
  data.frame(trace = ids, scenario = scenario,
             dataset = ifelse(ids %in% selected, "Test", "Train"))
}))
windows$dataset <- assignment$dataset[match(windows$trace, assignment$trace)]
train <- subset(windows, dataset == "Train")
test <- subset(windows, dataset == "Test")
stopifnot(!anyNA(windows$dataset), !anyDuplicated(assignment$trace),
          length(intersect(train$trace, test$trace)) == 0,
          all(table(train$truth) > 0), all(table(test$truth) > 0))
save_result(assignment, "trace_assignment")
save_result(windows, "forecast_windows")
composition <- do.call(rbind, lapply(c("All", "Train", "Test"), function(group) {
  x <- if (group == "All") windows else subset(windows, dataset == group)
  summarise <- function(v, type) {
    counts <- table(v)
    data.frame(dataset = group, variable = type, category = names(counts),
               count = as.integer(counts), proportion = as.integer(counts) / nrow(x))
  }
  rbind(summarise(x$scenario, "Driving"), summarise(x$truth, "Label"))
}))
save_result(composition, "sample_composition")
if ("--audit" %in% commandArgs(trailingOnly = TRUE)) quit(save = "no")

# One PCA fit on training trajectories. Rotate each axis to a consistent sign.
pca <- prcomp(train[signals], center = TRUE, scale. = TRUE)
direction <- apply(pca$rotation, 2, function(x) if (sum(x) < 0) -1 else 1)
pca$rotation <- sweep(pca$rotation, 2, direction, "*")
eigenvalues <- pca$sdev^2
explained <- eigenvalues / sum(eigenvalues)
keep <- which(cumsum(explained) >= 0.85)[1]
variance <- data.frame(component = seq_along(explained), eigenvalue = eigenvalues,
                       share = explained, cumulative = cumsum(explained),
                       retained = seq_along(explained) <= keep)
save_result(cor(train[signals]), "pca_training_correlation", row.names = TRUE)
save_result(pca$rotation, "pca_eigenvectors", row.names = TRUE)
save_result(sweep(pca$rotation, 2, pca$sdev, "*"), "pca_loadings", row.names = TRUE)
save_result(variance, "pca_variance")
save_result(data.frame(indicator = signals, center = pca$center, scale = pca$scale),
            "pca_standardization")
features <- function(x) {
  pc <- predict(pca, x[signals])[, seq_len(keep), drop = FALSE]
  data.frame(pc, Speed = x$Speed, Driving = x$Driving)
}
train_x <- features(train)
test_x <- features(test)
standard_train <- scale(train_x)
standard_test <- scale(test_x, center = attr(standard_train, "scaled:center"),
                       scale = attr(standard_train, "scaled:scale"))
stopifnot(all(is.finite(standard_test)))
set.seed(2026)
svm <- e1071::svm(standard_train, train$truth, kernel = "radial", cost = 1,
                  scale = FALSE, probability = TRUE)
tree <- rpart::rpart(truth ~ ., data.frame(truth = train$truth, train_x),
                     method = "class", control = rpart::rpart.control(
                       cp = 0.015, maxdepth = 4, minsplit = 80, minbucket = 30, xval = 0))
set.seed(2026)
net <- nnet::nnet(standard_train, as.integer(train$truth == "Low"),
                   size = 5, entropy = TRUE, decay = 0.05, maxit = 500, trace = FALSE)
probabilities <- list(
  SVM = attr(predict(svm, standard_test, probability = TRUE), "probabilities")[, "Low"],
  Tree = predict(tree, test_x, type = "prob")[, "Low"],
  Neural = as.numeric(predict(net, standard_test, type = "raw"))
)
saveRDS(tree, "results/decision_tree.rds")
save_result(data.frame(converged = net$convergence == 0, hidden_units = 5,
                       decay = 0.05, maxit = 500, weights = length(net$wts),
                       tree_leaves = sum(tree$frame$var == "<leaf>")), "model_details")
scores <- do.call(rbind, lapply(names(probabilities), function(name) {
  score <- unname(probabilities[[name]])
  stopifnot(length(score) == nrow(test), all(is.finite(score) & score >= 0 & score <= 1))
  data.frame(test[c("trace", "scenario", "second", "future_kbps", "truth")],
             model = name, score = score, predicted = ifelse(score >= 0.5, "Low", "Normal"))
}))
save_result(scores, "test_predictions")

# Tied scores are processed as a group for both PR and ROC integration.
evaluate <- function(d) {
  positive <- d$truth == "Low"
  alert <- d$predicted == "Low"
  tp <- sum(positive & alert)
  fp <- sum(!positive & alert)
  fn <- sum(positive & !alert)
  tn <- sum(!positive & !alert)
  precision <- if (tp + fp > 0) tp / (tp + fp) else NA_real_
  recall <- tp / (tp + fn)
  o <- order(d$score, decreasing = TRUE)
  ends <- c(which(diff(d$score[o]) != 0), nrow(d))
  cumulative_tp <- cumsum(positive[o])[ends]
  tpr <- c(0, cumulative_tp / sum(positive))
  fpr <- c(0, (ends - cumulative_tp) / sum(!positive))
  pr <- c(1, cumulative_tp / ends)
  list(metrics = data.frame(model = d$model[1], accuracy = (tp + tn) / nrow(d),
                            precision = precision, recall = recall,
                            f1 = 2 * tp / (2 * tp + fp + fn),
                            auc = sum(diff(fpr) * (head(tpr, -1) + tail(tpr, -1)) / 2),
                            ap = sum(diff(tpr) * pr[-1]), tp = tp, fp = fp, fn = fn, tn = tn),
       curves = data.frame(model = d$model[1], recall = tpr, fpr = fpr, precision = pr),
       confusion = data.frame(model = d$model[1], actual = rep(c("Low", "Normal"), each = 2),
                              predicted = rep(c("Low", "Normal"), 2), count = c(tp, fn, fp, tn)))
}
evaluation <- lapply(split(scores, scores$model), evaluate)
for (name in c("metrics", "curves", "confusion")) {
  save_result(do.call(rbind, lapply(evaluation, "[[", name)), name)
}
print(do.call(rbind, lapply(evaluation, "[[", "metrics")))
print(tree)

source("plots.R", encoding = "UTF-8")
export_study_plots()
if (interactive()) show_study_plot(1:6)
