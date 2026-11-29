## ガソリンスタンド（SS）の参入: Berry (1992) による推定と SS過疎地への補助金の反実仮想分析
## 教科書 main_Ch08_02_Berry1992.R の考え方（可変利潤 > 固定費用 なら参入、均衡のSS数を
## シミュレーションで計算する）をそのまま使い、SS用に書き換えたもの。
## 推定は「シミュレーション最尤法」: 教科書と同じく各市町村のSS数を使い、
## 観察されたSS数が起こる確率が最も高くなるパラメタを探す（教科書は平均とのずれの2乗を小さくしていた）。
## 計算を軽くするため、候補地を固定費用の安い順に並べてから均衡のSS数を判定している（答えは教科書の方法と同じ）。
##
## 使い方: このファイルを開き、Session → Set Working Directory → To Source File Location
##         （作業フォルダが ch8/gas になる）→ Ctrl+Shift+Enter で全体を実行
## 推定には10〜20分ほどかかる（出発点を2つ試すため）。途中経過が10回ごとに表示される。
##
## 全体の流れ
# 0. 設定
# 1. データの準備と記述統計
# 2. 推定に使う関数
# 3. 推定
# 4. 推定結果（本当の値との比較）
# 5. モデルの当てはまり
# 6. 反実仮想分析: SS過疎地への補助金
# 7. （任意）ブートストラップによる標準誤差

rm(list = ls())
library(tidyverse)

# 0. 設定 ----
pop_max  <- 50000   # 推定に使う市町村: 人口5万人未満（SS過疎地対策の対象になりやすい小さな市町村）
ns       <- 100     # シミュレーションの回数
h1       <- 0.2     # なめらかにする幅（候補地が黒字かどうか）
h3       <- 0.3     # なめらかにする幅（SS数の確率）
subsidy  <- 0.30    # 補助率（固定費用の30%を補助）
isBootstrap <- FALSE  # TRUE にすると標準誤差を計算（1回あたり推定1回分の時間がかかる）
B        <- 20      # ブートストラップの回数
dir.create("output_gas", showWarnings = FALSE)

zvars <- c("Self", "Major", "Open24h", "Service", "Roadside")
J <- length(zvars)

# 1. データの準備と記述統計 ----

data_raw <- readr::read_csv("data_gas_station_sim.csv", locale = locale(encoding = "UTF-8"))

# 単位の調整と対数変換（教科書と同じ単位: 人口100万人、面積100km2、課税所得1000）
data_cleaned <- data_raw %>%
  dplyr::filter(Population < pop_max) %>%
  dplyr::mutate(LogPop     = log(Population / 10^6),
                LogMenseki = log(Menseki / 100),
                LogIncome  = log(TaxableIncome / 1000)) %>%
  dplyr::arrange(CityCode, StationID)

# 営業しているSSと、営業していない候補地の属性の平均
tbl_desc <- data_cleaned %>%
  dplyr::group_by(Entry) %>%
  dplyr::summarise(dplyr::across(dplyr::all_of(zvars), mean), 候補地数 = dplyr::n(), .groups = "drop")
print(as.data.frame(tbl_desc))
write.csv(tbl_desc, "output_gas/descriptive_stats.csv", row.names = FALSE, fileEncoding = "UTF-8")

# 推定用の配列を作る関数
# 市町村 m（M個）× 候補地 i（最大K個）の形に並べ直す。
# mkey は市町村を区別する番号（ブートストラップで同じ市町村が2回選ばれても区別できるように）
build_data <- function(df, seed) {
  df <- df %>%
    dplyr::arrange(mkey, StationID) %>%
    dplyr::group_by(mkey) %>%
    dplyr::mutate(pos = dplyr::row_number()) %>%
    dplyr::ungroup()
  mkt <- df %>%
    dplyr::group_by(mkey) %>%
    dplyr::summarise(CityCode = dplyr::first(CityCode),
                     LogPop = dplyr::first(LogPop), LogMenseki = dplyr::first(LogMenseki),
                     LogIncome = dplyr::first(LogIncome),
                     NumCand = dplyr::n(), NumEntryObs = sum(Entry), .groups = "drop") %>%
    dplyr::arrange(mkey)
  M <- nrow(mkt); K <- max(mkt$NumCand)
  mid <- match(df$mkey, mkt$mkey)
  Z <- array(0, dim = c(M, K, J))
  for (j in 1:J) Z[cbind(mid, df$pos, j)] <- df[[zvars[j]]]
  valid <- matrix(FALSE, M, K)
  valid[cbind(mid, df$pos)] <- TRUE
  Eobs <- matrix(0, M, K)                     # 観察された営業（1 = 営業）
  Eobs[cbind(mid, df$pos)] <- df$Entry
  set.seed(seed)
  list(M = M, K = K, mkt = mkt,
       X = cbind(1, mkt$LogPop, mkt$LogMenseki, mkt$LogIncome),
       Z = Z, valid = valid, Eobs = Eobs,
       Nobs = mkt$NumEntryObs, NumCand = mkt$NumCand,
       grp = rep(1:(ns * M), times = K),             # 並べ替え用: (シミュレーション, 市町村) の番号
       invalid_idx = which(rep(as.vector(!valid), each = ns)),   # 存在しない候補地の位置
       U0 = matrix(rnorm(ns * M), ns, M),            # 市町村共通のショック u_m
       U1 = array(rnorm(ns * M * K), dim = c(ns, M, K)))  # 候補地ごとのショック u_i
}

dat <- build_data(data_cleaned %>% dplyr::mutate(mkey = CityCode), seed = 1)
cat("市町村数:", dat$M, "  候補地数:", sum(dat$valid), "  営業SS:", sum(dat$Nobs), "\n")
print(table(SS数 = dat$Nobs))

# 2. 推定に使う関数 ----

# パラメタの並び: alpha(5) = 固定費用の係数, beta(4) = 可変利潤の係数（定数, LogPop, LogMenseki, LogIncome）,
#                 delta = 競争の効果, rho（tanh を通して -1〜1 に収める）
param_names <- c(paste0("alpha_", zvars),
                 "beta0(定数)", "beta_LogPop", "beta_LogMenseki", "beta_LogIncome",
                 "delta", "rho")
unpack <- function(theta) {
  list(alpha = theta[1:J], beta = theta[(J + 1):(J + 4)],
       delta = theta[J + 5], rho = tanh(theta[J + 6]))
}

# シミュレーション s、市町村 m ごとの均衡SS数 N* を計算する関数（結果は ns × M の行列）
#  可変利潤(k) = X beta + extra - delta*log(k) + rho*u_m      （k軒が営業しているとき）
#  固定費用(i) = Z alpha - sqrt(1-rho^2)*u_i                   （候補地 i）
#  候補地を固定費用の安い順に並べたとき、k番目の候補地が「k軒いても黒字」なら k軒は成り立つ。
#  成り立つ最大の k が均衡のSS数（教科書 berry_obj の「k軒いるとき黒字の候補地が k 以上」と同じ答え）。
#  smooth = TRUE のときは、0/1 の判定を正規分布の累積分布関数でなめらかにする（推定用）。
simulate_N <- function(theta, dat, extra = rep(0, dat$M), smooth = TRUE) {
  p <- unpack(theta)
  ns <- nrow(dat$U0); M <- dat$M; K <- dat$K
  # 可変利潤: 行 = (シミュレーション, 市町村)、列 = k
  base <- matrix(as.vector(dat$X %*% p$beta) + extra, ns, M, byrow = TRUE) + p$rho * dat$U0
  var_profit <- outer(as.vector(base), p$delta * log(1:K), "-")
  # 固定費用: 並びは (シミュレーション, 市町村, 候補地)
  za <- matrix(0, M, K)
  for (j in 1:J) za <- za + p$alpha[j] * dat$Z[, , j]
  fc <- rep(as.vector(za), each = ns) - sqrt(1 - p$rho^2) * as.vector(dat$U1)
  fc[dat$invalid_idx] <- 1e6                       # 存在しない候補地は営業しない
  # (シミュレーション, 市町村) ごとに固定費用を安い順に並べる
  fc_sorted <- matrix(fc[order(dat$grp, fc)], nrow = ns * M, ncol = K, byrow = TRUE)
  if (smooth) {
    N <- rowSums(pnorm((var_profit - fc_sorted) / h1))
  } else {
    N <- rowSums(var_profit > fc_sorted)
  }
  matrix(N, ns, M)
}

# 目的関数: 対数尤度（の平均）にマイナスをつけたもの
#  各市町村で、観察されたSS数が起こる確率をシミュレーションで計算し、その対数を平均する
berry_obj <- function(theta, dat) {
  N <- simulate_N(theta, dat, smooth = TRUE)
  Nobs_mat <- matrix(dat$Nobs, nrow(N), dat$M, byrow = TRUE)
  prob_N <- colMeans(pnorm((N - Nobs_mat + 0.5) / h3) - pnorm((N - Nobs_mat - 0.5) / h3))
  -mean(log(pmax(prob_N, 1e-6)))
}

# パラメタの動く範囲（ありえない値に飛ばないように）
#  rho は 0 以上（市町村共通のショックの重み）。tanh の中身で 0〜3 → rho は 0〜0.995
lower <- c(rep(-5, J), -50, -5, -5, -5, 0, 0)
upper <- c(rep( 5, J),  50,  5,  5,  5, 10, 3)

# 推定する関数: (1) まず定数だけを動かして全体のSS数を合わせ、(2) そこから全パラメタを推定
estimate_berry <- function(theta_start, dat) {
  f1 <- function(b0) { th <- theta_start; th[J + 1] <- b0; berry_obj(th, dat) }
  theta_start[J + 1] <- optimize(f1, interval = c(-20, 20))$minimum
  optim(theta_start, berry_obj, dat = dat, method = "L-BFGS-B",
        lower = lower, upper = upper,
        control = list(maxit = 500, ndeps = rep(1e-3, length(theta_start)),
                       trace = 1, REPORT = 10))   # 10回ごとに途中経過を表示
}

# 3. 推定 ----

# 出発点を2つ試し、目的関数の値が小さい方を採用する（途中の小さな谷にはまるのを防ぐ）
#  出発点A: 人口の係数0.5、delta = 1（客を分け合うだけ）、rho ≈ 0.29
#  出発点B: 人口の係数1.0、delta = 2、rho = 0
starts <- list(A = c(rep(0, J), 0, 0.5, 0, 0, 1, 0.3),
               B = c(rep(0, J), 0, 1.0, 0, 0, 2, 0.0))

t0 <- Sys.time()
results <- lapply(starts, estimate_berry, dat = dat)
print(Sys.time() - t0)
for (nm in names(results)) {
  cat("出発点", nm, ": 目的関数の値 =", round(results[[nm]]$value, 5),
      " 収束（0なら収束）=", results[[nm]]$convergence, "\n")
}
berry_result <- results[[which.min(sapply(results, function(r) r$value))]]
cat("目的関数の値（本当の値のとき）:", round(berry_obj(c(-0.6, -0.5, -0.3, -0.4, -0.5, 5.089, 1, 0.4, 0.3, 1.6, atanh(0.5)), dat), 5), "\n")

theta_hat <- berry_result$par
est <- unpack(theta_hat)
est_vals <- c(est$alpha, est$beta, est$delta, est$rho)

# 4. 推定結果（本当の値との比較） ----

# 疑似データを作ったときの本当の値（sim_true_parameters.txt と同じ）
true_vals  <- c(-0.6, -0.5, -0.3, -0.4, -0.5, 5.089, 1.0, 0.4, 0.3, 1.6, 0.5)
theta_true <- c(true_vals[1:10], atanh(true_vals[11]))

# 人口換算: 係数を log(人口) の係数で割ったもの。
# 「人口が何倍になるのと同じ効果か」の目安（exp(値) 倍）。誤差の大きさに左右されないので比べやすい。
tbl_est <- tibble::tibble(
  変数 = param_names,
  本当の値 = true_vals,
  推定値 = round(est_vals, 3),
  本当の値_人口換算 = round(c(true_vals[1:10] / true_vals[7], NA), 3),
  推定値_人口換算 = round(c(est_vals[1:10] / est_vals[7], NA), 3)
)
print(as.data.frame(tbl_est))
write.csv(tbl_est, "output_gas/estimates.csv", row.names = FALSE, fileEncoding = "UTF-8")

cat("\n値下げ競争の判定: delta / beta_LogPop =", round(est$delta / est$beta[2], 3),
    "（1 なら客を分け合うだけ、1 を超える分が値下げ競争）\n")
cat("SSを2倍にするのに必要な人口の倍率: 2^(delta/beta_LogPop) =",
    round(2^(est$delta / est$beta[2]), 2), "倍\n")

# 5. モデルの当てはまり ----

# 推定したパラメタで（なめらかにしない本来の判定で）SS数をシミュレーションし、
# SS数ごとの市町村の数を観察値と比べる
N_hat  <- simulate_N(theta_hat,  dat, smooth = FALSE)
N_true <- simulate_N(theta_true, dat, smooth = FALSE)
tbl_fit <- tibble::tibble(
  SS数 = 0:dat$K,
  観察 = sapply(0:dat$K, function(k) sum(dat$Nobs == k)),
  予測_推定値 = sapply(0:dat$K, function(k) round(mean(rowSums(N_hat == k)), 1)),
  予測_本当の値 = sapply(0:dat$K, function(k) round(mean(rowSums(N_true == k)), 1))
)
print(as.data.frame(tbl_fit))
write.csv(tbl_fit, "output_gas/fit.csv", row.names = FALSE, fileEncoding = "UTF-8")

fig_fit <- tbl_fit %>%
  dplyr::select(SS数, 観察, 予測_推定値) %>%
  tidyr::pivot_longer(-SS数, names_to = "種類", values_to = "市町村数") %>%
  ggplot2::ggplot(aes(x = factor(SS数), y = 市町村数, fill = 種類)) +
  ggplot2::geom_col(position = "dodge") +
  ggplot2::labs(x = "市町村のSS数", y = "市町村の数") +
  ggplot2::theme_minimal()
plot(fig_fit)
ggplot2::ggsave("output_gas/fit.png", fig_fit, width = 7, height = 4)

# 6. 反実仮想分析: SS過疎地への補助金 ----

# 対象: 今SSが3か所以下（SS過疎地）の市町村。そこにあるSSの固定費用の30%を補助する。
# 利潤は人口に比例するので、可変利潤に beta_LogPop × (-log(1 - 補助率)) を足すことと同じ。
# （固定費用が 0.7 倍になる ＝ 人口が 1/0.7 倍になるのと同じ効果）
kaso <- dat$Nobs <= 3

cf_subsidy <- function(theta, dat) {
  p <- unpack(theta)
  extra <- ifelse(kaso, p$beta[2] * (-log(1 - subsidy)), 0)
  N0 <- simulate_N(theta, dat, smooth = FALSE)
  N1 <- simulate_N(theta, dat, extra = extra, smooth = FALSE)
  c(SS過疎地の数_補助なし = mean(rowSums(N0 <= 3)),
    SS過疎地の数_補助あり = mean(rowSums(N1 <= 3)),
    対象市町村のSS数_補助なし = mean(rowSums(N0[, kaso, drop = FALSE])),
    対象市町村のSS数_補助あり = mean(rowSums(N1[, kaso, drop = FALSE])))
}

tbl_cf <- tibble::tibble(
  指標 = c("SS過疎地の数（補助なし）", "SS過疎地の数（補助あり）",
           "対象市町村のSS数（補助なし）", "対象市町村のSS数（補助あり）"),
  推定値で計算 = round(cf_subsidy(theta_hat, dat), 1),
  本当の値で計算 = round(cf_subsidy(theta_true, dat), 1)
)
cat("\n観察されたSS過疎地:", sum(kaso), "市町村（SSの合計", sum(dat$Nobs[kaso]), "か所）\n")
print(as.data.frame(tbl_cf))
write.csv(tbl_cf, "output_gas/counterfactual_subsidy.csv", row.names = FALSE, fileEncoding = "UTF-8")

# 7. （任意）ブートストラップによる標準誤差 ----
# 市町村を復元抽出して推定し直すことを B 回くり返し、推定値のばらつきを標準誤差とする。
# 1回ごとに上の推定と同じくらい時間がかかるので、時間のあるときに isBootstrap <- TRUE にして実行する。

if (isBootstrap) {
  set.seed(12345)
  codes <- unique(data_cleaned$CityCode)
  bs_est <- matrix(NA, B, length(param_names))
  for (b in 1:B) {
    pick <- tibble::tibble(CityCode = sample(codes, length(codes), replace = TRUE),
                           mkey = seq_along(codes))
    bs_df <- pick %>% dplyr::left_join(data_cleaned, by = "CityCode", relationship = "many-to-many")
    bs_dat <- build_data(bs_df, seed = b)
    r <- optim(theta_hat, berry_obj, dat = bs_dat, method = "L-BFGS-B",
               lower = lower, upper = upper,
               control = list(maxit = 500, ndeps = rep(1e-3, length(theta_hat))))
    u <- unpack(r$par)
    bs_est[b, ] <- c(u$alpha, u$beta, u$delta, u$rho)
    cat("bootstrap", b, "/", B, "\n")
  }
  se <- apply(bs_est, 2, sd)
  ratio <- bs_est[, 10] / bs_est[, 7]
  tbl_est$標準誤差 <- round(se, 3)
  print(as.data.frame(tbl_est))
  cat("delta / beta_LogPop の標準誤差:", round(sd(ratio), 3), "\n")
  cat("delta / beta_LogPop > 1 となった割合:", mean(ratio > 1), "\n")
  write.csv(tbl_est, "output_gas/estimates_with_se.csv", row.names = FALSE, fileEncoding = "UTF-8")
}
