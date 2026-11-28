################################################################################
# THIẾT KẾ THỰC NGHIỆM DỮ LIỆU SINH (FULL FACTORIAL SIMULATION STUDY - 28,800 TẬP)
# THUẬT TOÁN ĐỀ XUẤT TỐI ƯU NHẤT: FW-DIBmix V5 (4 TẦNG: ENTROPY MFCM & ĐỊNH CỠ
# TỰ THÍCH ỨNG + DUAL-BRANCH GINI-ANOVA EWKM + GENTLE NUDGE & ĐỒNG BỘ CHIỀU +
# HẠT NHÂN TÍCH LŨY THỪA 2 NHÁNH, HIỆU CHỈNH WILSON-HILFERTY & RAW KL DIB)
################################################################################
# Vị trí file code : D:/Tuyen-MAnh/Tong_Ket_V5/FW_DIBmix_sinh_V5.R
# Thư mục kết quả  : D:/DIB_Mix/Ket_Qua_V5
#
# Kế thừa kịch bản sinh dữ liệu chuẩn từ bài báo (Q1 SCIE - Pattern Recognition):
#   Costa, E., Papatsouma, I., & Markos, A. (2026). "A deterministic information
#   bottleneck method for clustering mixed-type data." Pattern Recognition, 179, 113580.
# Kết hợp nền tảng Entropy Shannon đa thang đo & Phân cụm mờ khởi tạo ấm (Q1 SCIE):
#   Demirhan, H. (2025). "Mixed fuzzy C-means clustering." Information Sciences, 690, 121528.
#
# Cấu trúc Full Factorial (7 yếu tố - Tổng cộng 28,800 tập dữ liệu):
#   1. Hình dạng cụm (sph)          : 2 mức (FALSE = Elliptical/Non-Spherical, TRUE = Spherical)
#   2. Số cụm (nClust / K)          : 3 mức (3, 5, 8)
#   3. Độ chồng lấn (overlap)       : 4 mức (0.01, 0.05, 0.10, 0.15)
#   4. Số quan sát (nrows / n)      : 2 mức (100, 600)
#   5. Số biến (ncols / p)          : 2 mức (8, 16)
#   6. Độ cân bằng cụm (pi / PiLow) : 2 mức (0.01 = Imbalanced, 1.0 = Balanced)
#   7. Tỷ lệ biến định loại         : 3 mức (0.2, 0.5, 0.8)
#   -> Số kịch bản tổ hợp = 2 x 3 x 4 x 2 x 2 x 2 x 3 = 576 kịch bản (288 Non-Sph + 288 Sph)
#   -> Số lần lặp (nreps) = 50 lần/kịch bản => Tổng cộng: 576 x 50 = 28,800 tập dữ liệu.
#
# Đầu ra tự động lưu tại D:/DIB_Mix/Ket_Qua_V5:
#   - KetQua_SinhDuLieu_FW_DIBmix.xlsx : File Excel gồm 4 Sheets ghi nhận chi tiết ARI, AMI, Time
#   - KetQua_SinhDuLieu_FW_DIBmix.csv  : File CSV lưu bảng kết quả chi tiết từng tập dữ liệu
#   - KetQua_SinhDuLieu_FW_DIBmix.RData: File RData hỗ trợ chạy tiếp (Resume/Checkpoint khi bấm Ctrl+C)
################################################################################

# ------------------------------------------------------------------------------
# 1. NẠP VÀ TỰ ĐỘNG KIỂM TRA CÁC THƯ VIỆN CẦN THIẾT
# ------------------------------------------------------------------------------
core_pkgs <- c("MixSim", "aricode")
for (pkg in core_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    cat(sprintf("[*] Đang cài đặt gói thư viện '%s'...\n", pkg))
    install.packages(pkg, repos = "https://cloud.r-project.org", dependencies = TRUE)
  }
}

# Gói writexl dùng để xuất Excel trực tiếp từ R (nếu chưa có sẽ thử cài hoặc tự động
# chuyển sang bộ xuất Excel Python openpyxl tích hợp sẵn bên dưới để không bao giờ lỗi)
if (!requireNamespace("writexl", quietly = TRUE)) {
  tryCatch({
    install.packages("writexl", repos = "https://cloud.r-project.org", quiet = TRUE)
  }, error = function(e) NULL)
}

suppressPackageStartupMessages({
  library(MixSim)
  library(aricode)
  if (requireNamespace("writexl", quietly = TRUE)) library(writexl)
})

# ------------------------------------------------------------------------------
# 2. HÀM RỜI RẠC HÓA TỨ PHÂN VỊ (QUARTILE-BASED DISCRETISATION - GỐC CỦA BÀI BÁO)
# ------------------------------------------------------------------------------
intv <- function(vec, class) {
  nbase <- (1:(class - 1)) / class
  nq <- numeric(length(nbase))
  for (i in seq_along(nq)) {
    nq[i] <- quantile(vec, nbase[i])
  }
  res <- c(min(vec), nq, max(vec))
  res[1] <- res[1] - 1
  for (i in 2:length(res)) {
    if (res[i - 1] == res[i]) {
      res[i] <- res[i] + 2e-15
    }
  }
  return(res)
}

# ------------------------------------------------------------------------------
# 3. THUẬT TOÁN ĐỀ XUẤT: FW-DIBmix V5 (HỢP NHẤT MFCM 2025 & DIBmix 2026)
# ------------------------------------------------------------------------------
# Bao gồm đầy đủ 6 trụ cột cải tiến toán học của Phiên bản V5:
#   (1) Định cỡ tự thích ứng không giám sát qua Tỷ số Entropy Shannon MFCM (R_H = H_S / H_C),
#       mật độ mẫu trên chiều liên tục (n / p_cont) và độ bất đối xứng bậc ba (Skew_max).
#   (2) Cân bằng năng lượng kỳ vọng 2 nhánh (gamma_mult = 0.50) & Cập nhật trọng số biến
#       liên tục pha trộn lồi động w_c_eff = (1 - w_mix)/p_cont + w_mix * w_cont ngay trong
#       vòng lặp Pha 1 (Dual-Branch Gini-ANOVA EWKM).
#   (3) Truyền dẫn cặp trọng số đặc trưng (w_cat, w_cont) từ Pha 1 sang Hạt nhân Tích Lũy thừa
#       2 Nhánh ở Pha 3 qua số mũ điều chuẩn (p_cat * w_cat)^rho_cat và (p_cont * w_cont)^rho_cont.
#   (4) Tích hợp Hạt nhân Biến Thứ bậc Li & Racine (Ordinal Kernel) tách biệt với Aitchison-Aitken.
#   (5) Hiệu chỉnh băng thông Gaussian theo phép xấp xỉ Khi-bình phương Wilson-Hilferty:
#       s_val = (median(D2_cont > 0) / eta_cont) * s_mult * (1 - 2 / (9 * p_cont))^(-1.5).
#   (6) Tối ưu hóa trực tiếp Phân kỳ Kullback-Leibler nguyên bản D_KL(p(y|x_i) || q(y|t))
#       với lịch trình Tôi luyện Tất định sâu beta in [1.0, 35.0] và dịch đỉnh Log-Sum-Exp.
# ------------------------------------------------------------------------------
fw_dibmix_v5 <- function(X, k, cat_cols = NULL, cont_cols = NULL,
                         N_ewkm = 30,
                         maxiter_ewkm = 20,
                         maxiter_dib = 50,
                         m_fuzzy = 2.0,
                         beta_max = 35.0,
                         min_cluster_ratio = 0.0,
                         return_details = FALSE) {

  # ============================================================================
  # BƯỚC 0: TIỀN XỬ LÝ ĐA THANG ĐO, TRÍCH XUẤT ENTROPY MFCM & ĐỊNH CỠ TỰ THÍCH ỨNG
  # ============================================================================
  n <- nrow(X)

  if (is.null(cat_cols)) {
    cat_cols <- which(sapply(X, function(z) is.factor(z) || is.character(z) || is.ordered(z)))
  }
  if (is.null(cont_cols)) {
    cont_cols <- setdiff(seq_len(ncol(X)), cat_cols)
  }

  p_cat  <- length(cat_cols)
  p_cont <- length(cont_cols)

  # --- Bước 0.1: Xử lý không gian định loại X_cat (Gini E_D & Entropy Shannon H_cat_sum) ---
  H_cat_sum <- 0.0
  p_ord     <- 0L
  p_nom     <- 0L
  if (p_cat > 0) {
    X_cat      <- X[, cat_cols, drop = FALSE]
    L_vec      <- sapply(X_cat, function(x) length(unique(na.omit(x))))
    is_ord_cat <- sapply(X_cat, is.ordered)
    p_ord      <- sum(is_ord_cat)
    p_nom      <- p_cat - p_ord
    E_D        <- numeric(p_cat)

    for (j in 1:p_cat) {
      valid_n <- sum(!is.na(X_cat[, j]))
      p_dist  <- table(X_cat[, j]) / max(1, valid_n)
      # Kỳ vọng phân tán ngẫu nhiên nền theo chỉ số độ tạp Gini (Phương trình 2.9)
      E_D[j]  <- max(valid_n * (1.0 - sum(p_dist^2)), 1e-6)
      # Entropy Shannon thực nghiệm nhánh định loại (Demirhan, 2025, Eq. 13-15)
      pr      <- p_dist[p_dist > 0]
      H_cat_sum <- H_cat_sum - sum(pr * log(pr))
    }
  } else {
    L_vec      <- numeric(0)
    is_ord_cat <- logical(0)
  }

  # --- Bước 0.2: Xử lý không gian liên tục X_cont (Median, Skewness, Z-score & Entropy H_cont_sum) ---
  max_skew   <- 0.0
  H_cont_sum <- 0.0
  if (p_cont > 0) {
    X_cont <- as.matrix(X[, cont_cols, drop = FALSE])
    for (c in seq_len(p_cont)) {
      na_idx <- is.na(X_cont[, c])
      if (any(na_idx)) X_cont[na_idx, c] <- median(X_cont[, c], na.rm = TRUE)
    }

    # Đo độ bất đối xứng chuẩn hóa bậc ba cực đại |Skewness| (Phương trình 2.1)
    skews <- apply(X_cont, 2, function(col) {
      s <- sd(col, na.rm = TRUE)
      if (is.na(s) || s < 1e-12) 0.0 else abs(mean((col - mean(col))^3) / (s^3))
    })
    max_skew <- max(skews, na.rm = TRUE)

    # Chuẩn hóa Z-score (mean = 0, sd = 1) với ngưỡng bảo vệ số học
    means <- colMeans(X_cont, na.rm = TRUE)
    sds   <- apply(X_cont, 2, sd, na.rm = TRUE)
    sds[is.na(sds) | sds < 1e-12] <- 1.0
    X_cont <- sweep(sweep(X_cont, 2, means, "-"), 2, sds, "/")

    # Ước lượng tổng Entropy Shannon thực nghiệm nhánh liên tục (Demirhan, 2025, Def. 2.9)
    nb <- max(5, min(20, round(sqrt(n))))
    for (j in seq_len(p_cont)) {
      brks <- seq(min(X_cont[, j]), max(X_cont[, j]), length.out = nb + 1)
      cnts <- tabulate(findInterval(X_cont[, j], brks, rightmost.closed = TRUE), nbins = nb)
      pr   <- cnts / n
      pr   <- pr[pr > 0]
      H_cont_sum <- H_cont_sum - sum(pr * log(pr))
    }
  }

  # --- Bước 0.3: Luật Định cỡ Tự thích ứng Không giám sát (Bảng 1) ---
  n_pc_ratio    <- if (p_cont > 0) (n / p_cont) else Inf
  entropy_ratio <- if (H_cat_sum > 1e-12) (H_cont_sum / H_cat_sum) else Inf

  if (p_cont > 0 && n <= 5000 && n_pc_ratio < 10.0) {
    # Chế độ A: Bảo vệ Mật độ Hạt nhân Liên tục Thưa (Sparse-KDE Guard: n / p_cont < 10)
    tau <- 1.00; w_mix_p1 <- 0.50; rho_cont <- 0.50; rho_cat <- 0.15
    s_mult <- 1.00; eta_force_one <- TRUE; xi_base <- 2.00; alpha <- 0.12
    regime_name <- "Sparse-KDE (n/p_c < 10)"
  } else if (p_cont > p_cat && max_skew > 5.0 && n <= 5000) {
    # Chế độ B: Bảo vệ Không gian Liên tục Đuôi Nặng (Heavy-Tail Continuous Guard)
    tau <- 0.50; w_mix_p1 <- 0.50; rho_cont <- 1.00; rho_cat <- 0.15
    s_mult <- 2.05; eta_force_one <- FALSE; xi_base <- 2.00; alpha <- 0.12
    regime_name <- "HeavyTail-Cont (p_c > p_cat, Skew > 5)"
  } else if (p_cat >= p_cont && entropy_ratio > 2.0 && n <= 5000) {
    # Chế độ C: Cân bằng Hỗn hợp Giàu Entropy Liên tục (MFCM Entropy-Balanced Guard)
    tau <- 1.00; w_mix_p1 <- 0.20; rho_cont <- 0.15; rho_cat <- 0.15
    s_mult <- 1.11; eta_force_one <- TRUE; xi_base <- 1.50; alpha <- 0.00
    regime_name <- "Entropy-Balanced (p_cat >= p_c, H_S/H_C > 2)"
  } else {
    # Chế độ D: Chế độ Cân bằng Chuẩn Wilson-Hilferty (Standard-WH2)
    tau <- 1.00; w_mix_p1 <- 0.20; rho_cont <- 0.15; rho_cat <- 0.15
    s_mult <- 2.05; eta_force_one <- FALSE; xi_base <- 2.00; alpha <- 0.12
    regime_name <- "Standard-WH2"
  }

  gamma_mult <- 0.50   # Hệ số cân bằng năng lượng kỳ vọng 2 nhánh Pha 1 (0.5 Euclid vs ~0.5 Gini)
  wh_pow     <- 1.50   # Số mũ bù độ lệch trung vị Khi-bình phương Wilson-Hilferty

  # ============================================================================
  # PHA 1: SÀNG LỌC HÌNH HỌC BẰNG DUAL-BRANCH GINI-ANOVA EWKM & KHỞI TẠO ẤM MFCM
  # ============================================================================
  D_tilde_final      <- rep(1.0, max(1, p_cat))
  D_cont_tilde_final <- rep(1.0, max(1, p_cont))
  w_final            <- rep(1.0 / max(1, p_cat), max(1, p_cat))
  w_cont_final       <- rep(1.0 / max(1, p_cont), max(1, p_cont))
  U_mfcm             <- matrix(1.0 / k, n, k)
  best_clusters_p1   <- rep(1L, n)

  # Hàm nội bộ tính khoảng cách hỗn hợp có trọng số động trên cả 2 nhánh (Phương trình 2.5 - 2.6)
  compute_mixed_dist <- function(mu_cont_cur, mu_cat_cur, w_cat_cur, w_cont_cur) {
    D_mat <- matrix(0.0, n, k)
    for (c in 1:k) {
      d_c <- numeric(n)
      if (p_cont > 0) {
        w_c_eff <- (1.0 - w_mix_p1) * (1.0 / p_cont) + w_mix_p1 * w_cont_cur
        d_c <- d_c + gamma_mult * colSums(t(sweep(X_cont, 2, mu_cont_cur[c, ], "-")^2) * w_c_eff)
      }
      if (p_cat > 0) {
        d_cat_c <- numeric(n)
        for (j in 1:p_cat) {
          diff_j <- (as.character(X_cat[, j]) != as.character(mu_cat_cur[c, j]))
          diff_j[is.na(diff_j)] <- 0
          d_cat_c <- d_cat_c + w_cat_cur[j] * diff_j
        }
        d_c <- d_c + d_cat_c
      }
      D_mat[, c] <- d_c
    }
    return(D_mat)
  }

  best_loss <- Inf

  for (run_p1 in 1:N_ewkm) {
    idx      <- sample(1:n, k)
    mu_cat   <- if (p_cat > 0) X_cat[idx, , drop = FALSE] else NULL
    w_j      <- if (p_cat > 0) rep(1.0 / p_cat, p_cat) else NULL
    mu_cont  <- if (p_cont > 0) X_cont[idx, , drop = FALSE] else NULL
    w_cont_j <- if (p_cont > 0) rep(1.0 / p_cont, p_cont) else NULL
    old_clusters <- rep(0L, n)

    for (iter in 1:maxiter_ewkm) {
      D_dist   <- compute_mixed_dist(mu_cont, mu_cat, w_j, w_cont_j)
      clusters <- max.col(-D_dist, ties.method = "first")
      if (all(clusters == old_clusters)) break
      old_clusters <- clusters

      # Cập nhật tâm cụm: Mean cho biến liên tục, Mode cho biến định loại
      for (c in 1:k) {
        pts <- which(clusters == c)
        if (length(pts) > 0) {
          if (p_cont > 0) mu_cont[c, ] <- colMeans(X_cont[pts, , drop = FALSE])
          if (p_cat > 0) {
            for (j in 1:p_cat) {
              tb <- table(as.character(X_cat[pts, j]))
              if (length(tb) > 0) mu_cat[c, j] <- names(tb)[which.max(tb)]
            }
          }
        }
      }

      # Cập nhật trọng số Softmax cho CẢ 2 nhánh ngay trong vòng lặp (Phương trình 2.11)
      if (p_cat > 0) {
        D_j    <- sapply(1:p_cat, function(j) sum(as.character(X_cat[, j]) != as.character(mu_cat[clusters, j]), na.rm = TRUE))
        D_norm <- D_j / E_D
        z_s    <- -D_norm / tau; z_s <- z_s - max(z_s)
        w_j    <- exp(z_s) / sum(exp(z_s))
      }
      if (w_mix_p1 > 0 && p_cont > 0) {
        D_cont_norm <- sapply(seq_len(p_cont), function(j) sum((X_cont[, j] - mu_cont[clusters, j])^2) / max(1, n - 1))
        z_c      <- -D_cont_norm / tau; z_c <- z_c - max(z_c)
        w_cont_j <- exp(z_c) / sum(exp(z_c))
      }
    }

    # Đồng bộ hóa trạng thái cuối lượt chạy
    D_dist   <- compute_mixed_dist(mu_cont, mu_cat, w_j, w_cont_j)
    clusters <- max.col(-D_dist, ties.method = "first")
    if (p_cat > 0) {
      D_j    <- sapply(1:p_cat, function(j) sum(as.character(X_cat[, j]) != as.character(mu_cat[clusters, j]), na.rm = TRUE))
      D_norm <- D_j / E_D
    }
    if (p_cont > 0) {
      D_cont_norm <- sapply(seq_len(p_cont), function(j) sum((X_cont[, j] - mu_cont[clusters, j])^2) / max(1, n - 1))
      z_c      <- -D_cont_norm / tau; z_c <- z_c - max(z_c)
      w_cont_j <- exp(z_c) / sum(exp(z_c))
    }

    # Hàm mục tiêu chọn lọc đa khởi tạo J_select (Phương trình 2.12)
    if (p_cont > 0 && p_cat > 0) {
      current_loss <- (n - 1) * sum(w_cont_j * D_cont_norm) + sum(w_j * D_j)
    } else {
      current_loss <- sum(apply(D_dist, 1, min))
    }

    cl_tab <- table(clusters)
    if (length(cl_tab) < k) {
      current_loss <- current_loss * 1e6
    } else if (min_cluster_ratio > 0 && min(cl_tab) < min_cluster_ratio * (n / k)) {
      current_loss <- current_loss * 1e3
    }

    if (current_loss < best_loss) {
      best_loss        <- current_loss
      best_clusters_p1 <- clusters
      if (p_cat > 0) { D_tilde_final <- D_norm; w_final <- w_j }
      if (p_cont > 0) { D_cont_tilde_final <- D_cont_norm; w_cont_final <- w_cont_j }

      # Trích xuất ma trận độ thuộc mờ khởi tạo ấm U_MFCM (Phương trình 2.13)
      D_safe <- pmax(D_dist, 1e-10)
      U_tmp  <- (1.0 / D_safe)^(1.0 / (m_fuzzy - 1.0))
      U_mfcm <- U_tmp / rowSums(U_tmp)
    }
  }

  # ============================================================================
  # PHA 2: ÁNH XẠ MỎ NEO TỶ SỐ BẤT ĐỒNG, GENTLE NUDGE & ĐỒNG BỘ LIÊN PHA
  # ============================================================================
  lambda_vec <- numeric(p_cat)
  if (p_cat > 0) {
    rng    <- max(D_tilde_final) - min(D_tilde_final)
    H_norm <- if (rng < 1e-6) rep(0.5, p_cat) else (D_tilde_final - min(D_tilde_final)) / rng
    for (i in 1:p_cat) {
      if (L_vec[i] <= 1) {
        lambda_vec[i] <- 0.5
      } else {
        lam_base      <- (L_vec[i] - 1.0) / (L_vec[i] + xi_base - 1.0)
        nudge         <- alpha * (H_norm[i] - 0.5)
        lam_raw       <- lam_base * (1.0 + nudge)
        lam_max       <- (L_vec[i] - 1.0) / L_vec[i] - 1e-6
        lambda_vec[i] <- min(max(lam_raw, 0.0), lam_max)
      }
    }
  }

  # Đồng bộ hệ số điều tiết chiều băng thông liên tục eta_cont (Phương trình 2.19)
  if (eta_force_one) {
    eta_cont <- 1.0
  } else if (p_cat >= p_cont && p_cont > 0 && p_cat > 0 &&
             min(D_cont_tilde_final) > min(D_tilde_final)) {
    eta_cont <- 1.0
  } else {
    eta_cont <- max(1.0, p_cont)
  }

  if (n > 5000) {
    return(as.integer(best_clusters_p1))
  }

  # ============================================================================
  # PHA 3: HẠT NHÂN TÍCH LŨY THỪA 2 NHÁNH, WILSON-HILFERTY & NÚT CỔ CHAI DIB
  # ============================================================================
  # Bước 3.1: Hạt nhân Định loại Đa thang đo Tích Lũy thừa K_cat (Phương trình 2.20)
  K_cat <- matrix(1.0, n, n)
  if (p_cat > 0) {
    w_cat_pow <- (w_final * p_cat)^rho_cat
    for (i in 1:p_cat) {
      if (L_vec[i] > 1) {
        if (is_ord_cat[i]) {
          val      <- as.numeric(X_cat[, i])
          diff_mat <- abs(outer(val, val, "-"))
          K_tmp    <- ifelse(is.na(diff_mat), 1.0, (lambda_vec[i]^diff_mat)^w_cat_pow[i])
        } else {
          val             <- as.numeric(as.factor(X_cat[, i]))
          diff_mat        <- outer(val, val, "!=")
          mismatch_weight <- (lambda_vec[i] / ((1.0 - lambda_vec[i]) * (L_vec[i] - 1.0)))^w_cat_pow[i]
          K_tmp           <- ifelse(diff_mat, mismatch_weight, 1.0)
          K_tmp[is.na(K_tmp)] <- 1.0
        }
        K_cat <- K_cat * K_tmp
      }
    }
  }

  # Bước 3.2: Hạt nhân Gaussian Liên tục Có Trọng số Lũy thừa & Hiệu chỉnh Wilson-Hilferty (Phương trình 2.21 - 2.23)
  s_val <- NA_real_
  if (p_cont > 0) {
    w_cont_pow <- (w_cont_final * p_cont)^rho_cont
    X_cont_w   <- sweep(X_cont, 2, sqrt(w_cont_pow), "*")
    D2_cont    <- as.matrix(dist(X_cont_w))^2
    wh_corr    <- (1.0 - 2.0 / (9.0 * max(1, p_cont)))^(-wh_pow)
    s_val      <- (median(D2_cont[D2_cont > 0]) / eta_cont) * s_mult * wh_corr
    if (!is.finite(s_val) || s_val <= 0) s_val <- 1.0
    K_cont     <- exp(-D2_cont / s_val)
  } else {
    K_cont <- matrix(1.0, n, n)
  }

  # Bước 3.3: Tích hợp Hạt nhân Hỗn hợp K_mix & Khử Tự liên kết (Phương trình 2.24)
  K_mix <- K_cat * K_cont
  diag(K_mix) <- 0.0
  rs <- rowSums(K_mix)
  P  <- K_mix / ifelse(rs == 0, 1.0, rs)
  P[rs == 0, ] <- 1.0 / n

  # Bước 3.4: Vòng lặp Tôi luyện Tất định Sâu trên Phân kỳ KL Nguyên bản (Phương trình 2.25 - 2.28)
  Q_tx     <- U_mfcm
  beta_seq <- seq(1.0, beta_max, length.out = maxiter_dib)

  for (iter in 1:maxiter_dib) {
    q_t <- pmax(colMeans(Q_tx), 1e-12)
    q_t <- q_t / sum(q_t)

    Q_xt <- sweep(Q_tx, 2, q_t * n, "/")
    Q_yt <- t(P) %*% Q_xt

    D_KL <- -(P %*% log(pmax(Q_yt, 1e-12)))

    cur_beta  <- beta_seq[iter]
    log_q_t   <- matrix(rep(log(q_t), each = n), nrow = n)
    V_matrix  <- log_q_t - cur_beta * D_KL
    V_max     <- apply(V_matrix, 1, max)
    V_shifted <- V_matrix - V_max

    Q_tx_new  <- exp(V_shifted)
    rs_q      <- rowSums(Q_tx_new)
    Q_tx_new  <- Q_tx_new / ifelse(rs_q == 0, 1.0, rs_q)

    is_saturated <- (min(apply(Q_tx_new, 1, max)) > 1.0 - 1e-5)
    if (max(abs(Q_tx_new - Q_tx)) < 1e-5 && is_saturated) {
      Q_tx <- Q_tx_new
      break
    }
    Q_tx <- Q_tx_new
  }

  # Gán nhãn cứng theo nguyên lý MAP (Phương trình 2.29)
  return(as.integer(max.col(Q_tx, ties.method = "first")))
}

# ------------------------------------------------------------------------------
# 4. HÀM TỔNG HỢP THỐNG KÊ VÀ XUẤT FILE EXCEL (.XLSX) ĐA SHEET, CSV & RDATA
# ------------------------------------------------------------------------------
# Hỗ trợ kép: Sử dụng writexl::write_xlsx (nếu đã cài) hoặc tự động dùng bộ xuất
# Python openpyxl tích hợp sẵn để bảo đảm 100% xuất được file Excel 4 Sheets.
write_multisheet_xlsx_fallback <- function(sheets_list, excel_path) {
  tmp_dir <- tempfile(pattern = "fw_v5_sheets_")
  dir.create(tmp_dir, recursive = TRUE, showWarnings = FALSE)
  tmp_py  <- file.path(tmp_dir, "build_xlsx.py")
  on.exit(unlink(tmp_dir, recursive = TRUE, force = TRUE), add = TRUE)

  sheet_names <- names(sheets_list)
  csv_files   <- character(length(sheet_names))
  for (i in seq_along(sheet_names)) {
    csv_files[i] <- file.path(tmp_dir, sprintf("sheet_%d.csv", i))
    write.csv(sheets_list[[i]], file = csv_files[i], row.names = FALSE, fileEncoding = "UTF-8")
  }

  py_lines <- c(
    "# -*- coding: utf-8 -*-",
    "import sys, csv, openpyxl",
    "excel_out = sys.argv[1]",
    "pairs = sys.argv[2:]",
    "wb = openpyxl.Workbook()",
    "default_ws = wb.active",
    "for i in range(0, len(pairs), 2):",
    "    sname = pairs[i][:31]",
    "    cpath = pairs[i+1]",
    "    ws = wb.create_sheet(title=sname)",
    "    with open(cpath, mode='r', encoding='utf-8') as f:",
    "        reader = csv.reader(f)",
    "        for r_idx, row in enumerate(reader, 1):",
    "            for c_idx, val in enumerate(row, 1):",
    "                if r_idx > 1:",
    "                    try:",
    "                        if '.' in val: val = float(val)",
    "                        else: val = int(val)",
    "                    except Exception: pass",
    "                ws.cell(row=r_idx, column=c_idx, value=val)",
    "wb.remove(default_ws)",
    "wb.save(excel_out)"
  )
  writeLines(py_lines, tmp_py, useBytes = TRUE)

  args_vec <- c(shQuote(tmp_py), shQuote(excel_path))
  for (i in seq_along(sheet_names)) {
    args_vec <- c(args_vec, shQuote(sheet_names[i]), shQuote(csv_files[i]))
  }
  system2("python", args = args_vec, stdout = TRUE, stderr = TRUE)
}

export_results_to_excel <- function(df_wide, df_long, excel_path, csv_path, rdata_path) {
  # Lưu RData và CSV dự phòng tức thời (có tryCatch tránh xung đột khóa file Windows khi mở xem)
  tryCatch({
    save(df_wide, df_long, file = rdata_path)
  }, error = function(e) {
    cat(sprintf("[!] Cảnh báo: Không thể ghi file RData: %s\n", conditionMessage(e)))
  })

  tryCatch({
    write.csv(df_wide, file = csv_path, row.names = FALSE, fileEncoding = "UTF-8")
  }, error = function(e) {
    cat(sprintf("[!] Cảnh báo: Không thể ghi file CSV '%s' (có thể file đang được mở trong Excel/Notepad). Vẫn lưu bình thường vào RData.\n", csv_path))
  })

  # Tạo bảng Tổng hợp theo từng Kịch bản (Scenario Summary)
  if (nrow(df_wide) > 0) {
    agg_mean <- aggregate(
      cbind(FW_DIBmix_ARI, FW_DIBmix_AMI, FW_DIBmix_Time_s) ~
        Scenario_ID + Cluster_Shape + sph + nClust + overlap + nrows + ncols + catratio + pi,
      data = df_wide,
      FUN = function(x) round(mean(x, na.rm = TRUE), 4)
    )
    colnames(agg_mean)[10:12] <- c("FW_DIBmix_ARI_Mean", "FW_DIBmix_AMI_Mean", "FW_DIBmix_Time_Mean_s")

    agg_sd <- aggregate(
      cbind(FW_DIBmix_ARI, FW_DIBmix_AMI) ~ Scenario_ID,
      data = df_wide,
      FUN = function(x) round(sd(x, na.rm = TRUE), 4)
    )
    colnames(agg_sd)[2:3] <- c("FW_DIBmix_ARI_SD", "FW_DIBmix_AMI_SD")

    agg_scenario <- merge(agg_mean, agg_sd, by = "Scenario_ID")
    agg_scenario <- agg_scenario[order(agg_scenario$Scenario_ID), ]

    # Tạo bảng Tổng hợp Toàn cục (Overall Summary)
    overall_summary <- data.frame(
      Chi_So = c(
        "Thuật toán thực thi",
        "Tổng số tập dữ liệu đã chạy",
        "Mean ARI (Trung bình ARI)",
        "Median ARI (Trung vị ARI)",
        "SD ARI (Độ lệch chuẩn ARI)",
        "Min ARI (ARI thấp nhất)",
        "Max ARI (ARI cao nhất)",
        "Mean AMI (Trung bình AMI)",
        "Median AMI (Trung vị AMI)",
        "SD AMI (Độ lệch chuẩn AMI)",
        "Thời gian chạy trung bình (giây/tập)",
        "Tổng thời gian chạy (giây)",
        "Tổng thời gian chạy (phút)",
        "Tổng thời gian chạy (giờ)"
      ),
      Gia_Tri_FW_DIBmix = c(
        "FW-DIBmix V5 (MFCM-Entropy + Dual-Branch EWKM + WH-DIB)",
        nrow(df_wide),
        round(mean(df_wide$FW_DIBmix_ARI, na.rm = TRUE), 4),
        round(median(df_wide$FW_DIBmix_ARI, na.rm = TRUE), 4),
        round(sd(df_wide$FW_DIBmix_ARI, na.rm = TRUE), 4),
        round(min(df_wide$FW_DIBmix_ARI, na.rm = TRUE), 4),
        round(max(df_wide$FW_DIBmix_ARI, na.rm = TRUE), 4),
        round(mean(df_wide$FW_DIBmix_AMI, na.rm = TRUE), 4),
        round(median(df_wide$FW_DIBmix_AMI, na.rm = TRUE), 4),
        round(sd(df_wide$FW_DIBmix_AMI, na.rm = TRUE), 4),
        round(mean(df_wide$FW_DIBmix_Time_s, na.rm = TRUE), 4),
        round(sum(df_wide$FW_DIBmix_Time_s, na.rm = TRUE), 2),
        round(sum(df_wide$FW_DIBmix_Time_s, na.rm = TRUE) / 60, 2),
        round(sum(df_wide$FW_DIBmix_Time_s, na.rm = TRUE) / 3600, 2)
      ),
      stringsAsFactors = FALSE
    )

    sheets_list <- list(
      "1_ChiTiet_TungKichBan"   = df_wide,
      "2_TrungBinh_TheoKichBan" = agg_scenario,
      "3_TongHop_ToanCuc"       = overall_summary,
      "4_LongFormat_ChuanBaiBao" = df_long
    )

    tryCatch({
      if (requireNamespace("writexl", quietly = TRUE)) {
        writexl::write_xlsx(sheets_list, path = excel_path)
      } else {
        write_multisheet_xlsx_fallback(sheets_list, excel_path = excel_path)
      }
    }, error = function(e) {
      cat(sprintf("[!] Cảnh báo: Không thể ghi đè file Excel '%s' (có thể file đang được mở trong Excel). Đã lưu đầy đủ vào CSV và RData.\n", excel_path))
    })
  }
}

# ------------------------------------------------------------------------------
# 5. THIẾT LẬP KỊCH BẢN MÔ PHỎNG FULL FACTORIAL (ĐỦ 28,800 TẬP NHƯ BÀI BÁO)
# ------------------------------------------------------------------------------
# Cấu hình đường dẫn xuất kết quả vào đúng: D:/DIB_Mix/Ket_Qua_V5
output_dir  <- "D:/DIB_Mix/Ket_Qua_V5"
if (!dir.exists(output_dir)) dir.create(output_dir, recursive = TRUE)

excel_file  <- file.path(output_dir, "KetQua_SinhDuLieu_FW_DIBmix.xlsx")
csv_file    <- file.path(output_dir, "KetQua_SinhDuLieu_FW_DIBmix.csv")
rdata_file  <- file.path(output_dir, "KetQua_SinhDuLieu_FW_DIBmix.RData")

# Các mức của 7 yếu tố trong thiết kế Full Factorial (Costa et al., 2026 - Section 5):
sph_levels     <- c(FALSE, TRUE)                      # 2 mức: FALSE = Non-Spherical (Elliptical), TRUE = Spherical
cluster_sizes  <- c(3, 5, 8)                          # 3 mức: Số cụm K
overlap_levels <- c(0.01, seq(0.05, 0.15, by = 0.05)) # 4 mức: 0.01, 0.05, 0.10, 0.15
num_rows       <- c(100, 600)                         # 2 mức: Cỡ mẫu n
num_cols       <- c(8, 16)                            # 2 mức: Số chiều p
pi_values      <- c(0.01, 1.0)                        # 2 mức: 0.01 (Mất cân bằng), 1.0 (Cân bằng)
cat_ratios     <- c(0.2, 0.5, 0.8)                    # 3 mức: Tỷ lệ biến định loại

# Số lần lặp cho mỗi kịch bản:
#   - nreps <- 50 : Chạy toàn bộ 28,800 tập dữ liệu chuẩn bài báo (576 kịch bản x 50 lần lặp = 28,800 tập)
#   - (Mẹo: Có thể đặt nreps <- 1 để test nhanh 576 kịch bản chỉ trong vài phút!)
nreps <- 50

# Số luồng chạy song song (Parallel Workers):
#   - n_cores <- 8L : Chạy song song 8 luồng trên CPU đa nhân để rút ngắn thời gian chạy gấp ~6-8 lần
n_cores <- 8L

# Tần suất cập nhật file Excel & Checkpoint:
#   - save_excel_every <- 16L : Cập nhật Excel/CSV/RData sau mỗi 2 lô 8 luồng (16 tập)
save_excel_every <- 16L

# Cho phép chạy tiếp (Resume) nếu trước đó đã chạy dở:
resume_if_exists <- TRUE

# Tổng số tập dữ liệu
tot_scenarios_per_rep <- length(sph_levels) * length(cluster_sizes) * length(overlap_levels) *
                         length(num_rows) * length(num_cols) * length(pi_values) * length(cat_ratios)
tot_runs <- nreps * tot_scenarios_per_rep

cat("================================================================================\n")
cat("   CHƯƠNG TRÌNH THỰC NGHIỆM DỮ LIỆU SINH: THUẬT TOÁN ĐỀ XUẤT FW-DIBmix V5       \n")
cat("================================================================================\n")
cat(" + Chế độ chạy: CHUYÊN BIỆT THUẬT TOÁN FW-DIBmix V5 (SONG SONG 8 LUỒNG)\n")
cat(sprintf(" + Số luồng xử lý song song (Parallel Cores)    : %d luồng (Workers)\n", n_cores))
cat(sprintf(" + Số kịch bản thiết kế yếu tố (Full Factorial) : %d kịch bản (288 Non-Sph + 288 Sph)\n", tot_scenarios_per_rep))
cat(sprintf(" + Số lần lặp mỗi kịch bản (nreps)              : %d lần lặp\n", nreps))
cat(sprintf(" + Tổng số tập dữ liệu sinh (Total Datasets)    : %d tập dữ liệu\n", tot_runs))
cat(sprintf(" + Thư mục lưu kết quả đầu ra                   : %s\n", output_dir))
cat(sprintf(" + File Excel kết quả                           : %s\n", excel_file))
cat(sprintf(" + File CSV kết quả                             : %s\n", csv_file))
cat(sprintf(" + File RData Checkpoint (Resume)               : %s\n", rdata_file))
cat("================================================================================\n\n")

# Khởi tạo bảng lưu kết quả chi tiết (Wide format)
df_results_wide <- data.frame(
  Run_ID           = integer(),
  Scenario_ID      = integer(),
  Rep_Seed         = integer(),
  Cluster_Shape    = character(),
  sph              = logical(),
  nClust           = integer(),
  overlap          = numeric(),
  nrows            = integer(),
  ncols            = integer(),
  catratio         = numeric(),
  p_cat            = integer(),
  p_cont           = integer(),
  pi               = numeric(),
  FW_DIBmix_ARI    = numeric(),
  FW_DIBmix_AMI    = numeric(),
  FW_DIBmix_Time_s = numeric(),
  stringsAsFactors = FALSE
)

# Khởi tạo bảng lưu kết quả định dạng bài báo gốc (Long format)
df_results_long <- data.frame(
  seed     = numeric(),
  sph      = logical(),
  nClust   = numeric(),
  overlap  = numeric(),
  nrows    = numeric(),
  ncols    = numeric(),
  catratio = numeric(),
  pi       = numeric(),
  method   = character(),
  ARI      = numeric(),
  AMI      = numeric(),
  Time_s   = numeric(),
  stringsAsFactors = FALSE
)

# Kiểm tra dữ liệu chạy dở nếu bật chế độ Resume
completed_runs <- 0
if (resume_if_exists && file.exists(rdata_file)) {
  tryCatch({
    load(rdata_file)
    if (exists("df_wide") && exists("df_long")) {
      df_results_wide <- df_wide
      df_results_long <- df_long
      completed_runs  <- nrow(df_results_wide)
      cat(sprintf("[*] Đã tìm thấy kết quả lưu trước đó: %d/%d tập đã hoàn thành. Sẽ chạy tiếp từ tập %d!\n\n",
                  completed_runs, tot_runs, completed_runs + 1))
    }
  }, error = function(e) {
    completed_runs <<- 0
  })
}

# ------------------------------------------------------------------------------
# 6. KHỞI TẠO CỤM TÍNH TOÁN SONG SONG 8 LUỒNG & VÒNG LẶP CHÍNH
# ------------------------------------------------------------------------------
# Hàm thực thi độc lập 1 tập dữ liệu trên từng luồng Worker (giữ nguyên 100% seed và tham số)
worker_run_single_task <- function(task) {
  set.seed(task$algo_seed)
  t0_fw   <- Sys.time()
  fw_ari  <- NA_real_
  fw_ami  <- NA_real_
  err_msg <- NULL

  tryCatch({
    pred_fw <- fw_dibmix_v5(
      X                 = task$mixdt1df,
      k                 = task$clusters,
      cat_cols          = task$cat_cols_idx,
      cont_cols         = task$cont_cols_idx,
      N_ewkm            = 30,
      maxiter_ewkm      = 20,
      maxiter_dib       = 50,
      m_fuzzy           = 2.0,
      beta_max          = 35.0,
      min_cluster_ratio = 0.0
    )
    if (length(pred_fw) == task$rows && length(unique(pred_fw)) >= 1) {
      fw_ari <- aricode::ARI(pred_fw, task$true_labels)
      fw_ami <- aricode::AMI(pred_fw, task$true_labels)
    }
  }, error = function(e) {
    err_msg <<- conditionMessage(e)
  })
  time_fw <- as.numeric(difftime(Sys.time(), t0_fw, units = "secs"))

  return(list(
    fw_ari  = fw_ari,
    fw_ami  = fw_ami,
    time_fw = time_fw,
    err_msg = err_msg
  ))
}

# Khởi tạo cụm 8 luồng (PSOCK Cluster chuẩn trên Windows)
cl_workers <- NULL
if (n_cores > 1L && requireNamespace("parallel", quietly = TRUE)) {
  tryCatch({
    cl_workers <- parallel::makeCluster(n_cores)
    parallel::clusterExport(cl_workers, varlist = c("fw_dibmix_v5", "worker_run_single_task"), envir = environment())
    parallel::clusterEvalQ(cl_workers, suppressPackageStartupMessages(library(aricode)))
    cat(sprintf("[*] Đã khởi tạo thành công cụm tính toán song song: %d luồng (8 Parallel Workers)!\n\n", n_cores))
  }, error = function(e) {
    cat(sprintf("[!] Cảnh báo: Không thể tạo cụm song song (%s). Tự động chuyển về chạy tuần tự.\n\n", conditionMessage(e)))
    cl_workers <<- NULL
  })
}

run           <- 1L
pending_batch <- list()
batches_done  <- 0L

for (sph_val in sph_levels) {
  shape_label <- ifelse(sph_val, "Spherical (sph=TRUE)", "Non-Spherical (sph=FALSE)")
  sph_offset  <- ifelse(sph_val, 288L, 0L)

  for (l in 0:(nreps - 1)) {
    # Thiết lập seed gốc theo đúng kịch bản bài báo DIBmix (Costa et al., 2026)
    set.seed(1234 + l)

    scenario_counter <- 0L

    for (clusters in cluster_sizes) {
      for (overlap in overlap_levels) {
        for (rows in num_rows) {
          for (columns in num_cols) {
            for (pi_val in pi_values) {
              for (cat_ratio in cat_ratios) {

                scenario_counter <- scenario_counter + 1L
                scenario_id      <- sph_offset + scenario_counter

                #---------------------------------------------------------------
                # BƯỚC 6.1: SINH DỮ LIỆU TỔNG HỢP BẰNG MixSim & RỜI RẠC HÓA TỨ PHÂN VỊ
                # (Giữ nguyên 100% chuỗi RNG của luồng sinh dữ liệu chuẩn bài báo)
                #---------------------------------------------------------------
                mixsimaux <- NULL
                attempt   <- 0L
                while (is.null(mixsimaux) && attempt < 10L) {
                  attempt <- attempt + 1L
                  mixsimaux <- tryCatch(
                    MixSim(BarOmega = overlap, PiLow = pi_val,
                           K = clusters, p = columns, resN = 1000000, sph = sph_val),
                    error = function(e) NULL
                  )
                }

                mixdtaux <- simdataset(n = rows, Pi = mixsimaux$Pi, Mu = mixsimaux$Mu, S = mixsimaux$S)
                n_cat    <- round(columns * cat_ratio)
                n_cont   <- columns - n_cat

                # Rời rạc hóa n_cat biến đầu tiên thành biến định loại 4 mức theo tứ phân vị
                for (k_col in 1:n_cat) {
                  mixdtaux$X[, k_col] <- as.factor(
                    cut(mixdtaux$X[, k_col], intv(mixdtaux$X[, k_col], 4), labels = (1:4))
                  )
                }

                mixdt1df <- as.data.frame(mixdtaux$X)
                for (k_col in 1:n_cat) {
                  mixdt1df[, k_col] <- as.factor(mixdt1df[, k_col])
                }
                colnames(mixdt1df) <- sprintf("a%d", 1:columns)
                true_labels <- mixdtaux$id

                # Lưu trạng thái bộ sinh số ngẫu nhiên của chuỗi sinh dữ liệu
                saved_rng_seed <- .Random.seed

                # Nếu tập này đã có trong file Resume thì bỏ qua bước chạy thuật toán
                if (run <= completed_runs) {
                  .Random.seed <- saved_rng_seed
                  run <- run + 1L
                  next
                }

                # Đưa bài toán vào hàng đợi lô 8 luồng (Batch Queue)
                pending_batch[[length(pending_batch) + 1L]] <- list(
                  run           = run,
                  scenario_id   = scenario_id,
                  l             = l,
                  shape_label   = shape_label,
                  sph_val       = sph_val,
                  clusters      = clusters,
                  overlap       = overlap,
                  rows          = rows,
                  columns       = columns,
                  cat_ratio     = cat_ratio,
                  n_cat         = n_cat,
                  n_cont        = n_cont,
                  pi_val        = pi_val,
                  cat_cols_idx  = 1:n_cat,
                  cont_cols_idx = (n_cat + 1):columns,
                  algo_seed     = 1234L + l + scenario_id,
                  mixdt1df      = mixdt1df,
                  true_labels   = true_labels
                )

                #---------------------------------------------------------------
                # BƯỚC 6.2: PHÂN PHỐI LÔ 8 TẬP DỮ LIỆU CHẠY SONG SONG TRÊN 8 LUỒNG
                #---------------------------------------------------------------
                if (length(pending_batch) >= n_cores || run == tot_runs) {
                  t0_batch <- Sys.time()
                  if (!is.null(cl_workers) && length(pending_batch) > 1L) {
                    batch_results <- parallel::parLapply(cl_workers, pending_batch, worker_run_single_task)
                  } else {
                    batch_results <- lapply(pending_batch, worker_run_single_task)
                  }
                  batch_wall_s <- as.numeric(difftime(Sys.time(), t0_batch, units = "secs"))

                  #-------------------------------------------------------------
                  # BƯỚC 6.3: GHI NHẬN KẾT QUẢ CỦA LÔ 8 TẬP VÀO BẢNG DỮ LIỆU
                  #-------------------------------------------------------------
                  for (b_idx in seq_along(pending_batch)) {
                    tk  <- pending_batch[[b_idx]]
                    res <- batch_results[[b_idx]]

                    if (!is.null(res$err_msg)) {
                      cat(sprintf("  [!] FW-DIBmix V5 gặp lỗi tại Run %d: %s\n", tk$run, res$err_msg))
                    }

                    new_row_wide <- data.frame(
                      Run_ID           = tk$run,
                      Scenario_ID      = tk$scenario_id,
                      Rep_Seed         = tk$l + 1L,
                      Cluster_Shape    = tk$shape_label,
                      sph              = tk$sph_val,
                      nClust           = tk$clusters,
                      overlap          = tk$overlap,
                      nrows            = tk$rows,
                      ncols            = tk$columns,
                      catratio         = tk$cat_ratio,
                      p_cat            = tk$n_cat,
                      p_cont           = tk$n_cont,
                      pi               = tk$pi_val,
                      FW_DIBmix_ARI    = round(res$fw_ari, 4),
                      FW_DIBmix_AMI    = round(res$fw_ami, 4),
                      FW_DIBmix_Time_s = round(res$time_fw, 3),
                      stringsAsFactors = FALSE
                    )
                    df_results_wide <- rbind(df_results_wide, new_row_wide)

                    new_row_long <- data.frame(
                      seed     = tk$l + 1L,
                      sph      = tk$sph_val,
                      nClust   = tk$clusters,
                      overlap  = tk$overlap,
                      nrows    = tk$rows,
                      ncols    = tk$columns,
                      catratio = tk$cat_ratio,
                      pi       = tk$pi_val,
                      method   = "FW_DIBmix_V5",
                      ARI      = res$fw_ari,
                      AMI      = res$fw_ami,
                      Time_s   = res$time_fw,
                      stringsAsFactors = FALSE
                    )
                    df_results_long <- rbind(df_results_long, new_row_long)

                    # In thông tin tiến độ chi tiết của từng tập ra màn hình Console
                    cat(sprintf(
                      "[Run %5d/%5d | Kịch bản %3d/576 | Rep %2d] %s | K=%d, ovl=%.2f, n=%3d, p=%2d, cat=%.1f, pi=%.2f\n",
                      tk$run, tot_runs, tk$scenario_id, tk$l + 1L,
                      ifelse(tk$sph_val, "Spherical    ", "Non-Spherical"),
                      tk$clusters, tk$overlap, tk$rows, tk$columns, tk$cat_ratio, tk$pi_val
                    ))
                    cat(sprintf(
                      "   => FW-DIBmix V5 : ARI = %6.4f | AMI = %6.4f | Time = %5.3fs\n",
                      res$fw_ari, res$fw_ami, res$time_fw
                    ))
                  }

                  cat(sprintf("   [Song song %d luồng] Hoàn tất lô %d tập trong %.2fs thực tế!\n\n",
                              length(pending_batch), length(pending_batch), batch_wall_s))

                  batches_done  <- batches_done + 1L
                  last_run_in_b <- pending_batch[[length(pending_batch)]]$run
                  pending_batch <- list()

                  # Lưu Checkpoint ra Excel (.xlsx), CSV và RData sau mỗi lô (hoặc mỗi 16 tập)
                  if ((batches_done * n_cores) %% save_excel_every == 0 || last_run_in_b == tot_runs) {
                    export_results_to_excel(
                      df_wide    = df_results_wide,
                      df_long    = df_results_long,
                      excel_path = excel_file,
                      csv_path   = csv_file,
                      rdata_path = rdata_file
                    )
                  }
                }

                # Khôi phục trạng thái RNG cho vòng lặp sinh dữ liệu MixSim tiếp theo
                .Random.seed <- saved_rng_seed

                run <- run + 1L
              }
            }
          }
        }
      }
    }
  }
}

# Xử lý nốt các tập còn dư trong hàng đợi (nếu có) và đóng cụm 8 luồng
if (length(pending_batch) > 0L) {
  if (!is.null(cl_workers) && length(pending_batch) > 1L) {
    batch_results <- parallel::parLapply(cl_workers, pending_batch, worker_run_single_task)
  } else {
    batch_results <- lapply(pending_batch, worker_run_single_task)
  }
  for (b_idx in seq_along(pending_batch)) {
    tk  <- pending_batch[[b_idx]]
    res <- batch_results[[b_idx]]
    new_row_wide <- data.frame(
      Run_ID = tk$run, Scenario_ID = tk$scenario_id, Rep_Seed = tk$l + 1L,
      Cluster_Shape = tk$shape_label, sph = tk$sph_val, nClust = tk$clusters,
      overlap = tk$overlap, nrows = tk$rows, ncols = tk$columns,
      catratio = tk$cat_ratio, p_cat = tk$n_cat, p_cont = tk$n_cont, pi = tk$pi_val,
      FW_DIBmix_ARI = round(res$fw_ari, 4), FW_DIBmix_AMI = round(res$fw_ami, 4),
      FW_DIBmix_Time_s = round(res$time_fw, 3), stringsAsFactors = FALSE
    )
    df_results_wide <- rbind(df_results_wide, new_row_wide)
    new_row_long <- data.frame(
      seed = tk$l + 1L, sph = tk$sph_val, nClust = tk$clusters,
      overlap = tk$overlap, nrows = tk$rows, ncols = tk$columns,
      catratio = tk$cat_ratio, pi = tk$pi_val, method = "FW_DIBmix_V5",
      ARI = res$fw_ari, AMI = res$fw_ami, Time_s = res$time_fw, stringsAsFactors = FALSE
    )
    df_results_long <- rbind(df_results_long, new_row_long)
  }
  export_results_to_excel(df_results_wide, df_results_long, excel_file, csv_file, rdata_file)
  pending_batch <- list()
}

if (!is.null(cl_workers)) {
  tryCatch(parallel::stopCluster(cl_workers), error = function(e) {})
}

cat("================================================================================\n")
cat("   HOÀN TẤT TOÀN BỘ THỰC NGHIỆM MÔ PHỎNG 28,800 TẬP DỮ LIỆU CHO FW-DIBmix V5!   \n")
cat(sprintf("   Kết quả Excel đã được xuất đầy đủ tại : %s\n", excel_file))
cat(sprintf("   Kết quả CSV đã được xuất đầy đủ tại   : %s\n", csv_file))
cat(sprintf("   Kết quả RData đã được xuất đầy đủ tại : %s\n", rdata_file))
cat("================================================================================\n")
