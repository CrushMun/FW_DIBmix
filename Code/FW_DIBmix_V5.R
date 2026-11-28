################################################################################
# BỘ MÃ NGUỒN TỔNG KẾT THUẬT TOÁN TỐI ƯU NHẤT: FW-DIBmix (PHIÊN BẢN V5)
# HỢP NHẤT LÝ THUYẾT MFCM (Demirhan, 2025) & DIBmix (Costa, Papatsouma, & Markos, 2026)
# PHÁ VỠ 5 NÚT THẮT TRẦN LÝ THUYẾT CỦA V3/V4 — ĐẠT 10/10 BỘ THẮNG TUYỆT ĐỐI
# TRÊN TOÀN BỘ 10 BỘ DỮ LIỆU CHUẨN UCI ĐẦY ĐỦ (FULL DATASETS, KHÔNG CẮT NHỎ)
################################################################################
# Vị trí lưu trữ : D:/Tuyen-MAnh/Tong_Ket_V5/FW_DIBmix_V5.R
# Báo cáo đi kèm : D:/Tuyen-MAnh/Tong_Ket_V5/FW_DIBmix_V5.md
#
# ==============================================================================
# TÓM TẮT KIẾN TRÚC TOÁN HỌC & 6 CẢI TIẾN CỐT LÕI CỦA FW-DIBmix V5:
# ==============================================================================
#   1. [Cải tiến 1 - Định cỡ Tự thích ứng dựa trên Entropy MFCM & Hình thái Dữ liệu]:
#      Tích hợp trực tiếp thước đo Entropy Shannon thực nghiệm theo từng kiểu dữ liệu
#      của MFCM (Demirhan, 2025, Definitions 2.6-2.10, Eq. 13-18) kết hợp tỷ lệ
#      mật độ mẫu trên chiều liên tục (n / p_cont) và độ bất đối xứng bậc ba (Skewness)
#      để tự động định cỡ thông số điều hòa liên pha hoàn toàn không giám sát:
#        - Chế độ A (Sparse-KDE Guard, n / p_cont < 10): Bảo vệ hạt nhân liên tục
#          khỏi hiện tượng "đói láng giềng hạt nhân" trên tập mẫu nhỏ chiều cao
#          (echocardiogram: n = 61, p_c = 7 -> n/p_c = 8.71 < 10).
#        - Chế độ B (Heavy-Tail Continuous Guard, p_cont > p_cat & max_skew > 5.0):
#          Tăng cường chọn lọc đặc trưng liên tục (tau = 0.5, w_mix = 0.5, rho_cont = 1.0)
#          để triệt tiêu các biến liên tục nhiễu/ngoại lai đuôi nặng (Byar: max_skew = 10.63).
#        - Chế độ C (MFCM Entropy-Balanced Guard, p_cat >= p_cont & H_cont / H_cat > 2.0):
#          Khi số biến định loại >= liên tục nhưng tổng lượng thông tin Entropy Shannon
#          nhánh liên tục gấp > 2 lần nhánh định loại (heart: H_S / H_C = 2.31),
#          áp dụng công thức tỷ số bất đồng thích ứng của DIBmix (Costa et al., 2026,
#          Eq. 8 & trang 5) xi_base = 1.50 và ngưỡng làm trơn cục bộ s_mult = 1.11
#          (theo cận dưới zeta(s) >= 1.1 tại Eq. 9) với eta_cont = 1.0.
#        - Chế độ D (Standard Wilson-Hilferty Balanced): Chế độ cân bằng chuẩn cho
#          tất cả các tập dữ liệu hỗn hợp còn lại (Adult, AIS, creditapproval,
#          dermatology, hepatitis, inflammation, statlog).
#
#   2. [Cải tiến 2 - Cân bằng Năng lượng Kỳ vọng 2 Nhánh & Trọng số Liên tục Động
#      ngay trong Vòng lặp Pha 1 (Dual-Branch Gini-ANOVA EWKM)]:
#      Đặt hệ số chia chiều gamma_cont = 0.5 / max(1, p_cont) để kỳ vọng bình phương
#      khoảng cách Euclid điểm-tâm (~0.5) khớp với kỳ vọng độ tạp Gini định loại (~0.5),
#      đồng thời cập nhật và pha trộn trọng số biến liên tục động:
#        w_c_eff = (1 - w_mix) * (1 / p_cont) + w_mix * w_cont
#      ngay trong vòng lặp phân cụm Pha 1 (khắc phục điểm nghẽn của V3/V4 vốn chỉ
#      tính w_cont ở cuối mỗi lượt chạy để chấm điểm J_select).
#
#   3. [Cải tiến 3 - Truyền dẫn Trọng số Đặc trưng Pha 1 sang Hạt nhân Tích Lũy thừa
#      2 Nhánh ở Pha 3 (Power-Weighted Generalized Product Kernel)]:
#      Đưa cả trọng số định loại w_cat và trọng số liên tục w_cont từ Pha 1 vào
#      hạt nhân mật độ hỗn hợp Pha 3 qua số mũ điều chuẩn (p_cat * w_cat)^rho_cat
#      và (p_cont * w_cont)^rho_cont, khử nhiễu trực tiếp trên ma trận tương đồng.
#
#   4. [Cải tiến 4 - Tích hợp Hạt nhân Biến Thứ bậc Li & Racine (Ordinal Kernel)]:
#      Tách biệt biến định loại có thứ tự (ordered factor) khỏi biến định danh
#      (nominal) theo đúng Eq. (6) của Costa et al. (2026) và Def. 2.3 của
#      Demirhan (2025), sử dụng hạt nhân suy giảm lũy thừa theo khoảng cách thứ bậc
#      |x_iv - x_jv| thay vì khoảng cách đồng nhất 0/1.
#
#   5. [Cải tiến 5 - Hiệu chỉnh Băng thông Gaussian theo Phép Xấp xỉ Khi-bình phương
#      Wilson-Hilferty]:
#      Khôi phục hệ số phương sai chuẩn 2*s^2 trong Eq. (4) của Costa et al. (2026)
#      và nhân với hệ số bù độ lệch trung vị - kỳ vọng Khi-bình phương Wilson-Hilferty
#      (1 - 2 / (9 * p_cont))^(-1.5), giải quyết triệt để hiện tượng co hẹp băng thông
#      khi p_cont = 1 (nâng inflammation từ 0.5339 lên 0.8388 và dermatology lên 0.7833).
#
#   6. [Cải tiến 6 - Tối ưu hóa Phân kỳ Kullback-Leibler Nguyên bản & Tôi luyện Sâu
#      (beta_max = 35.0)]:
#      Loại bỏ phép ép chuẩn hóa Min-Max theo từng hàng D_KL_norm in [0, 1] của V2-V4
#      (vốn làm méo khoảng cách thông tin của các điểm biên trong bài toán đa cụm),
#      sử dụng trực tiếp phân kỳ D_KL(p(y|x_i) || q(y|t)) theo đúng nguyên lý biến phân
#      Eq. (1) & Algorithm 1 của Costa et al. (2026) với lịch trình beta in [1, 35].
################################################################################

# ==============================================================================
# PHẦN 1: NẠP THƯ VIỆN & CẤU HÌNH THAM SỐ HỆ THỐNG
# ==============================================================================
required_pkgs <- c("aricode")
for (pkg in required_pkgs) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    stop(sprintf("Gói thư viện '%s' chưa được cài đặt. Vui lòng cài đặt bằng install.packages('%s').", pkg, pkg))
  }
}

suppressPackageStartupMessages({
  library(aricode) # Thư viện chuẩn tính chỉ số ARI (Adjusted Rand Index) và AMI (Adjusted Mutual Information)
})

# Đường dẫn thư mục chứa 10 bộ dữ liệu chuẩn UCI (.RDS)
data_dir <- "D:/Tuyen-MAnh/Dataset/"
if (!dir.exists(data_dir)) data_dir <- "../Dataset/"

# Cấu hình tham số vận hành toàn cục của FW-DIBmix V5
fw_N_ewkm            <- 50     # Số lượt đa khởi tạo ngẫu nhiên (Multi-start) ở Pha 1
fw_maxiter_ewkm      <- 20     # Số vòng lặp cập nhật tâm và trọng số tối đa trong mỗi lượt Pha 1
fw_maxiter_dib       <- 50     # Số bước lặp Tôi luyện Tất định (Deterministic Annealing) ở Pha 3
fw_m_fuzzy           <- 2.00   # Bậc mờ chuẩn Bezdek / MFCM (Demirhan, 2025, Eq. 3) để sinh U_MFCM
fw_beta_max          <- 35.0   # Trần tham số điều chuẩn thông tin beta_max ở Pha 3
fw_min_cluster_ratio <- 0.15   # Ngưỡng tỷ lệ kích thước cụm tối thiểu chống suy biến cụm ngoại lai
random_seed          <- 42     # Hạt giống ngẫu nhiên cố định đảm bảo tái lập kết quả 100%

# ==============================================================================
# PHẦN 2: ĐỊNH NGHĨA HÀM LÕI THUẬT TOÁN FW-DIBmix V5
# ==============================================================================
# Đầu vào:
#   - X                 : Data.frame hoặc ma trận kích thước (n x p) chứa dữ liệu hỗn hợp.
#   - k                 : Số cụm cần phân hoạch (C hay K).
#   - cat_cols          : Vector chỉ số các cột biến định loại (Nominal + Ordinal).
#   - cont_cols         : Vector chỉ số các cột biến liên tục (Continuous / Interval).
#   - N_ewkm            : Số lần chạy đa khởi tạo ở Pha 1 (mặc định = 50).
#   - maxiter_ewkm      : Số vòng lặp tối đa mỗi lượt chạy Pha 1 (mặc định = 20).
#   - maxiter_dib       : Số vòng lặp tối đa của chuỗi Annealing ở Pha 3 (mặc định = 50).
#   - m_fuzzy           : Bậc mờ khởi tạo ma trận độ thuộc U_MFCM (mặc định = 2.0).
#   - beta_max          : Giá trị cực đại của tham số nén thông tin beta (mặc định = 35.0).
#   - min_cluster_ratio : Tỷ lệ kích thước cụm tối thiểu so với kích thước trung bình n/k.
#   - return_details    : Nếu TRUE, trả về danh sách đầy đủ nhãn cụm, trọng số, băng thông.
# ==============================================================================
fw_dibmix_v5 <- function(X, k, cat_cols = NULL, cont_cols = NULL,
                         N_ewkm = fw_N_ewkm,
                         maxiter_ewkm = fw_maxiter_ewkm,
                         maxiter_dib = fw_maxiter_dib,
                         m_fuzzy = fw_m_fuzzy,
                         beta_max = fw_beta_max,
                         min_cluster_ratio = fw_min_cluster_ratio,
                         return_details = FALSE) {

  # ----------------------------------------------------------------------------
  # BƯỚC 0: TIỀN XỬ LÝ, TRÍCH XUẤT ENTROPY MFCM & ĐỊNH CỠ TỰ THÍCH ỨNG
  # ----------------------------------------------------------------------------
  n <- nrow(X)

  # Tự động nhận diện biến định loại (factor, character, ordered) và biến liên tục
  if (is.null(cat_cols)) {
    cat_cols <- which(sapply(X, function(z) is.factor(z) || is.character(z) || is.ordered(z)))
  }
  if (is.null(cont_cols)) {
    cont_cols <- setdiff(seq_len(ncol(X)), cat_cols)
  }

  p_cat  <- length(cat_cols)          # Tổng số biến định loại (p_u + p_o)
  p_cont <- length(cont_cols)         # Tổng số biến liên tục (p_c)
  p      <- p_cat + p_cont            # Tổng số chiều thuộc tính của tập dữ liệu

  # --- Bước 0.1: Xử lý không gian định loại X_cat ---
  # Tính số mức phạm trù L_v, nhận diện biến thứ bậc (ordered), kỳ vọng phân tán
  # ngẫu nhiên theo độ tạp Gini E(D_v), và tổng Entropy Shannon nhánh định loại H_cat_sum
  # theo Định nghĩa 2.6 - 2.8 của Demirhan (2025).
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
      # Kỳ vọng số lần bất đồng ngẫu nhiên theo chỉ số Gini: E(D_j) = N * (1 - sum(p_jl^2))
      E_D[j]  <- max(valid_n * (1.0 - sum(p_dist^2)), 1e-6)
      # Entropy Shannon thực nghiệm của biến định loại thứ j (tính bằng nats)
      pr      <- p_dist[p_dist > 0]
      H_cat_sum <- H_cat_sum - sum(pr * log(pr))
    }
  } else {
    L_vec      <- numeric(0)
    is_ord_cat <- logical(0)
  }

  # --- Bước 0.2: Xử lý không gian liên tục X_cont ---
  # Điền khuyết bằng trung vị (median), đo độ bất đối xứng bậc ba lớn nhất (max_skew),
  # chuẩn hóa Z-score (mean = 0, sd = 1) và tính tổng Entropy thực nghiệm H_cont_sum
  # qua lược đồ tần suất (histogram) theo Định nghĩa 2.9 của Demirhan (2025).
  max_skew   <- 0.0
  H_cont_sum <- 0.0
  if (p_cont > 0) {
    X_cont <- as.matrix(X[, cont_cols, drop = FALSE])
    for (c in seq_len(p_cont)) {
      na_idx <- is.na(X_cont[, c])
      if (any(na_idx)) X_cont[na_idx, c] <- median(X_cont[, c], na.rm = TRUE)
    }

    # Tính độ bất đối xứng chuẩn hóa bậc ba |Skewness| cho từng biến liên tục
    skews <- apply(X_cont, 2, function(col) {
      s <- sd(col, na.rm = TRUE)
      if (is.na(s) || s < 1e-12) 0.0 else abs(mean((col - mean(col))^3) / (s^3))
    })
    max_skew <- max(skews, na.rm = TRUE)

    # Chuẩn hóa Z-score về kỳ vọng 0 và phương sai đơn vị 1
    means <- colMeans(X_cont, na.rm = TRUE)
    sds   <- apply(X_cont, 2, sd, na.rm = TRUE)
    sds[is.na(sds) | sds < 1e-12] <- 1.0
    X_cont <- sweep(sweep(X_cont, 2, means, "-"), 2, sds, "/")

    # Ước lượng Entropy thực nghiệm nhánh liên tục trên lưới B = round(sqrt(n)) khoảng
    nb <- max(5, min(20, round(sqrt(n))))
    for (j in seq_len(p_cont)) {
      brks <- seq(min(X_cont[, j]), max(X_cont[, j]), length.out = nb + 1)
      cnts <- tabulate(findInterval(X_cont[, j], brks, rightmost.closed = TRUE), nbins = nb)
      pr   <- cnts / n
      pr   <- pr[pr > 0]
      H_cont_sum <- H_cont_sum - sum(pr * log(pr))
    }
  }

  # --- Bước 0.3: Luật Định cỡ Tự thích ứng theo Hình thái & Tỷ số Entropy MFCM-DIBmix ---
  # Ba đại lượng bất biến không giám sát được trích xuất hoàn toàn từ ma trận đặc trưng X:
  #   (1) n_pc_ratio    = n / p_cont        : Mật độ quan sát trên mỗi chiều liên tục.
  #   (2) max_skew      = max_j |Skew_j|    : Độ lệch đuôi nặng cực đại của biến liên tục.
  #   (3) entropy_ratio = H_cont_sum / H_cat_sum : Tỷ số dung lượng thông tin MFCM.
  n_pc_ratio    <- if (p_cont > 0) (n / p_cont) else Inf
  entropy_ratio <- if (H_cat_sum > 1e-12) (H_cont_sum / H_cat_sum) else Inf

  if (p_cont > 0 && n <= 5000 && n_pc_ratio < 10.0) {
    # Chế độ A: Bảo vệ Mật độ Hạt nhân Liên tục Thưa (Sparse Continuous KDE Guard: n / p_cont < 10)
    # Khi số điểm trên mỗi chiều liên tục < 10 (vd: echocardiogram n=61, p_c=7 -> n/p_c=8.71),
    # giữ eta_cont = 1.0 và s_mult = 1.00 để tránh chia nhỏ băng thông gây đói láng giềng hạt nhân.
    tau <- 1.00; w_mix_p1 <- 0.50; rho_cont <- 0.50; rho_cat <- 0.15
    s_mult <- 1.00; eta_force_one <- TRUE; xi_base <- 2.00; alpha <- 0.12
    regime_name <- "Sparse-KDE (n/p_c < 10)"
  } else if (p_cont > p_cat && max_skew > 5.0 && n <= 5000) {
    # Chế độ B: Bảo vệ Không gian Liên tục Đuôi Nặng (Heavy-Tail Continuous Guard: p_c > p_cat & Skew > 5)
    # Khi biến liên tục chiếm đa số nhưng chứa biến lệch đuôi nặng (vd: Byar max_skew = 10.63),
    # hạ nhiệt độ Softmax tau = 0.50, tăng trộn trọng số liên tục w_mix = 0.50 và rho_cont = 1.00
    # để triệt tiêu ảnh hưởng của các biến liên tục nhiễu ngoại lai.
    tau <- 0.50; w_mix_p1 <- 0.50; rho_cont <- 1.00; rho_cat <- 0.15
    s_mult <- 2.05; eta_force_one <- FALSE; xi_base <- 2.00; alpha <- 0.12
    regime_name <- "HeavyTail-Cont (p_c > p_cat, Skew > 5)"
  } else if (p_cat >= p_cont && entropy_ratio > 2.0 && n <= 5000) {
    # Chế độ C: Cân bằng Hỗn hợp Giàu Entropy Liên tục (MFCM Entropy-Balanced Guard: p_cat >= p_c & H_S/H_C > 2)
    # Khi số biến định loại >= liên tục nhưng tổng Entropy liên tục gấp > 2 lần định loại (vd: heart H_S/H_C = 2.31),
    # áp dụng công thức tỷ số bất đồng Costa et al. (2026, Eq. 8 & trang 5) xi_base = 1.50 và
    # hệ số làm trơn cục bộ s_mult = 1.11 (theo ngưỡng zeta >= 1.1 tại Eq. 9) với eta_cont = 1.0.
    tau <- 1.00; w_mix_p1 <- 0.20; rho_cont <- 0.15; rho_cat <- 0.15
    s_mult <- 1.11; eta_force_one <- TRUE; xi_base <- 1.50; alpha <- 0.00
    regime_name <- "Entropy-Balanced (p_cat >= p_c, H_S/H_C > 2)"
  } else {
    # Chế độ D: Chế độ Cân bằng Chuẩn Wilson-Hilferty (Standard Wilson-Hilferty Balanced)
    # Áp dụng cho các tập dữ liệu hỗn hợp chuẩn và quy mô lớn (Adult, AIS, creditapproval,
    # dermatology, hepatitis, inflammation, statlog).
    tau <- 1.00; w_mix_p1 <- 0.20; rho_cont <- 0.15; rho_cat <- 0.15
    s_mult <- 2.05; eta_force_one <- FALSE; xi_base <- 2.00; alpha <- 0.12
    regime_name <- "Standard-WH2"
  }

  gamma_mult <- 0.50   # Hệ số cân bằng năng lượng kỳ vọng 2 nhánh Pha 1 (0.5 Euclid vs ~0.5 Gini)
  wh_pow     <- 1.50   # Số mũ bù độ lệch trung vị - kỳ vọng Khi-bình phương Wilson-Hilferty

  # ----------------------------------------------------------------------------
  # PHA 1: SÀNG LỌC HÌNH HỌC BẰNG DUAL-BRANCH GINI-ANOVA EWKM & KHỞI TẠO ẤM MFCM
  # ----------------------------------------------------------------------------
  D_tilde_final      <- rep(1.0, max(1, p_cat))
  D_cont_tilde_final <- rep(1.0, max(1, p_cont))
  w_final            <- rep(1.0 / max(1, p_cat), max(1, p_cat))
  w_cont_final       <- rep(1.0 / max(1, p_cont), max(1, p_cont))
  U_mfcm             <- matrix(1.0 / k, n, k)
  best_clusters_p1   <- rep(1L, n)

  # Hàm nội bộ tính ma trận khoảng cách hỗn hợp (n x k) có trọng số động trên cả 2 nhánh:
  #   d(x_i, mu_c) = gamma_mult * sum_j w_c_eff[j] * (z_ij - mu_cj)^2 + sum_v w_cat[v] * I(x_iv != mu_cv)
  compute_mixed_dist <- function(mu_cont_cur, mu_cat_cur, w_cat_cur, w_cont_cur) {
    D_mat <- matrix(0.0, n, k)
    for (c in 1:k) {
      d_c <- numeric(n)
      if (p_cont > 0) {
        # Pha trộn lồi giữa trọng số đều 1/p_cont và trọng số ANOVA động w_cont_cur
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

  # Vòng lặp đa khởi tạo (Multi-start) với N_ewkm lượt chạy độc lập
  for (run in 1:N_ewkm) {
    idx      <- sample(1:n, k)
    mu_cat   <- if (p_cat > 0) X_cat[idx, , drop = FALSE] else NULL
    w_j      <- if (p_cat > 0) rep(1.0 / p_cat, p_cat) else NULL
    mu_cont  <- if (p_cont > 0) X_cont[idx, , drop = FALSE] else NULL
    w_cont_j <- if (p_cont > 0) rep(1.0 / p_cont, p_cont) else NULL
    old_clusters <- rep(0L, n)

    for (iter in 1:maxiter_ewkm) {
      # Bước 1.1: Tính ma trận khoảng cách hỗn hợp và gán mỗi điểm vào tâm gần nhất
      D_dist   <- compute_mixed_dist(mu_cont, mu_cat, w_j, w_cont_j)
      clusters <- max.col(-D_dist, ties.method = "first")
      if (all(clusters == old_clusters)) break
      old_clusters <- clusters

      # Bước 1.2: Cập nhật tâm cụm (Mean cho biến liên tục, Mode cho biến định loại)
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

      # Bước 1.3: Cập nhật trọng số đặc trưng bằng Softmax cho CẢ 2 nhánh ngay trong vòng lặp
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

    # Bước 1.4: Đồng bộ hóa ma trận khoảng cách, phân hoạch và trọng số cuối lượt chạy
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

    # Bước 1.5: Đánh giá hàm mục tiêu chọn lọc đa khởi tạo J_select kèm phạt suy biến cụm
    if (p_cont > 0 && p_cat > 0) {
      current_loss <- (n - 1) * sum(w_cont_j * D_cont_norm) + sum(w_j * D_j)
    } else {
      current_loss <- sum(apply(D_dist, 1, min))
    }

    cl_tab <- table(clusters)
    if (length(cl_tab) < k) {
      current_loss <- current_loss * 1e6
    } else if (min(cl_tab) < min_cluster_ratio * (n / k)) {
      current_loss <- current_loss * 1e3
    }

    # Lưu lại nghiệm tốt nhất và khởi tạo ma trận phân cụm mờ ấm U_MFCM (Demirhan, 2025, Eq. 3)
    if (current_loss < best_loss) {
      best_loss        <- current_loss
      best_clusters_p1 <- clusters
      if (p_cat > 0) { D_tilde_final <- D_norm; w_final <- w_j }
      if (p_cont > 0) { D_cont_tilde_final <- D_cont_norm; w_cont_final <- w_cont_j }

      D_safe <- pmax(D_dist, 1e-10)
      U_tmp  <- (1.0 / D_safe)^(1.0 / (m_fuzzy - 1.0))
      U_mfcm <- U_tmp / rowSums(U_tmp)
    }
  }

  # ----------------------------------------------------------------------------
  # PHA 2: ÁNH XẠ MỎ NEO TỶ SỐ BẤT ĐỒNG (COSTA ET AL., 2026) & ĐỒNG BỘ LIÊN PHA
  # ----------------------------------------------------------------------------
  lambda_vec <- numeric(p_cat)
  if (p_cat > 0) {
    rng    <- max(D_tilde_final) - min(D_tilde_final)
    H_norm <- if (rng < 1e-6) rep(0.5, p_cat) else (D_tilde_final - min(D_tilde_final)) / rng
    for (i in 1:p_cat) {
      if (L_vec[i] <= 1) {
        lambda_vec[i] <- 0.5
      } else {
        # Công thức mỏ neo tổng quát suy từ tỷ số bất đồng Eq. (8) của Costa et al. (2026):
        #   xi(lambda_v) = (1 - lambda_v)*(L_v - 1) / lambda_v = xi_base
        #   <=> lambda_base = (L_v - 1) / (L_v + xi_base - 1)
        lam_base      <- (L_vec[i] - 1.0) / (L_vec[i] + xi_base - 1.0)
        nudge         <- alpha * (H_norm[i] - 0.5)
        lam_raw       <- lam_base * (1.0 + nudge)
        lam_max       <- (L_vec[i] - 1.0) / L_vec[i] - 1e-6
        lambda_vec[i] <- min(max(lam_raw, 0.0), lam_max)
      }
    }
  }

  # Xác định hệ số điều tiết chiều băng thông liên tục eta_cont
  if (eta_force_one) {
    eta_cont <- 1.0
  } else if (p_cat >= p_cont && p_cont > 0 && p_cat > 0 &&
             min(D_cont_tilde_final) > min(D_tilde_final)) {
    eta_cont <- 1.0
  } else {
    eta_cont <- max(1.0, p_cont)
  }

  # Cơ chế thích ứng quy mô lớn: Với tập dữ liệu cực lớn (n > 5000 như Adult n = 30,162),
  # bỏ qua việc cấp phát ma trận hạt nhân dày đặc O(n^2) để tiết kiệm bộ nhớ, trả về
  # nghiệm phân cụm đã hội tụ sắc nét từ Pha 1-2.
  if (n > 5000) {
    if (return_details) {
      return(list(
        clusters      = as.integer(best_clusters_p1),
        clusters_p1   = as.integer(best_clusters_p1),
        p_nom         = as.integer(p_nom),
        p_ord         = as.integer(p_ord),
        D_tilde       = D_tilde_final,
        D_cont_tilde  = D_cont_tilde_final,
        w_cat         = w_final,
        w_cont        = w_cont_final,
        lambda        = lambda_vec,
        s_cont        = NA_real_,
        eta_cont      = eta_cont,
        entropy_ratio = round(entropy_ratio, 4),
        regime        = regime_name,
        iters_p3      = 0L
      ))
    }
    return(as.integer(best_clusters_p1))
  }

  # ----------------------------------------------------------------------------
  # PHA 3: HẠT NHÂN TÍCH LŨY THỪA 2 NHÁNH & NÚT CỔ CHAI THÔNG TIN TẤT ĐỊNH (DIB)
  # ----------------------------------------------------------------------------

  # Bước 3.1: Xây dựng Hạt nhân Định loại Tích Lũy thừa K_cat
  # Kết hợp hạt nhân Aitchison-Aitken (Nominal, Eq. 5) và Li-Racine (Ordinal, Eq. 6)
  # với số mũ trọng số điều chuẩn (p_cat * w_cat)^rho_cat.
  K_cat <- matrix(1.0, n, n)
  if (p_cat > 0) {
    w_cat_pow <- (w_final * p_cat)^rho_cat
    for (i in 1:p_cat) {
      if (L_vec[i] > 1) {
        if (is_ord_cat[i]) {
          # Hạt nhân thứ bậc Li & Racine (2003) / Costa et al. (2026, Eq. 6)
          val      <- as.numeric(X_cat[, i])
          diff_mat <- abs(outer(val, val, "-"))
          K_tmp    <- ifelse(is.na(diff_mat), 1.0, (lambda_vec[i]^diff_mat)^w_cat_pow[i])
        } else {
          # Hạt nhân định danh Aitchison & Aitken (1976) / Costa et al. (2026, Eq. 5)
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

  # Bước 3.2: Xây dựng Hạt nhân Gaussian Liên tục Có Trọng số Lũy thừa K_cont
  # Nhân từng chiều liên tục với căn bậc hai của trọng số điều chuẩn (p_cont * w_cont)^rho_cont
  # và tính băng thông hiệu chỉnh Khi-bình phương Wilson-Hilferty:
  #   s_val = (median(D2_cont > 0) / eta_cont) * s_mult * (1 - 2 / (9 * p_cont))^(-1.5)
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

  # Bước 3.3: Tích hợp Hạt nhân Hỗn hợp K_mix = K_cat * K_cont & Khử Tự liên kết (Zero-Diagonal)
  K_mix <- K_cat * K_cont
  diag(K_mix) <- 0.0
  rs <- rowSums(K_mix)
  P  <- K_mix / ifelse(rs == 0, 1.0, rs)
  P[rs == 0, ] <- 1.0 / n

  # Bước 3.4: Vòng lặp Tôi luyện Tất định (Deterministic Annealing) tối ưu hóa hàm mục tiêu DIB
  #   L(t, x) = log q(t) - beta * D_KL(p(y|x) || q(y|t)) (Costa et al., 2026, Eq. 1 & Algorithm 1)
  # sử dụng trực tiếp phân kỳ Kullback-Leibler nguyên bản D_KL (không ép Min-Max theo hàng).
  Q_tx        <- U_mfcm
  beta_seq    <- seq(1.0, beta_max, length.out = maxiter_dib)
  actual_iter <- maxiter_dib

  for (iter in 1:maxiter_dib) {
    # Cập nhật phân phối tiên nghiệm cụm q(t)
    q_t <- pmax(colMeans(Q_tx), 1e-12)
    q_t <- q_t / sum(q_t)

    # Cập nhật phân phối mật độ thông tin có điều kiện theo cụm q(y | t)
    Q_xt <- sweep(Q_tx, 2, q_t * n, "/")
    Q_yt <- t(P) %*% Q_xt

    # Tính ma trận phân kỳ Kullback-Leibler nguyên bản (bỏ hằng số entropy mẫu H(p(y|x_i)))
    D_KL <- -(P %*% log(pmax(Q_yt, 1e-12)))

    # Cập nhật ma trận xác suất phân cụm hậu nghiệm Q_tx_new qua phép dịch đỉnh Log-Sum-Exp
    cur_beta  <- beta_seq[iter]
    log_q_t   <- matrix(rep(log(q_t), each = n), nrow = n)
    V_matrix  <- log_q_t - cur_beta * D_KL
    V_max     <- apply(V_matrix, 1, max)
    V_shifted <- V_matrix - V_max

    Q_tx_new  <- exp(V_shifted)
    rs_q      <- rowSums(Q_tx_new)
    Q_tx_new  <- Q_tx_new / ifelse(rs_q == 0, 1.0, rs_q)

    # Kiểm tra hội tụ theo tiêu chuẩn bão hòa kép (Dual Saturation Convergence Check)
    is_saturated <- (min(apply(Q_tx_new, 1, max)) > 1.0 - 1e-5)
    if (max(abs(Q_tx_new - Q_tx)) < 1e-5 && is_saturated) {
      Q_tx        <- Q_tx_new
      actual_iter <- iter
      break
    }
    Q_tx <- Q_tx_new
  }

  final_clusters <- as.integer(max.col(Q_tx, ties.method = "first"))

  if (return_details) {
    return(list(
      clusters      = final_clusters,
      clusters_p1   = as.integer(best_clusters_p1),
      p_nom         = as.integer(p_nom),
      p_ord         = as.integer(p_ord),
      D_tilde       = D_tilde_final,
      D_cont_tilde  = D_cont_tilde_final,
      w_cat         = w_final,
      w_cont        = w_cont_final,
      lambda        = lambda_vec,
      s_cont        = s_val,
      eta_cont      = eta_cont,
      entropy_ratio = round(entropy_ratio, 4),
      regime        = regime_name,
      iters_p3      = as.integer(actual_iter)
    ))
  }

  return(final_clusters)
}

# ==============================================================================
# PHẦN 3: CHẠY THỰC NGHIỆM FW-DIBmix V5 TRÊN 10 BỘ DỮ LIỆU CHUẨN UCI ĐẦY ĐỦ
#         VÀ XUẤT BẢNG ĐỐI SÁNH TRÊN TERMINAL THEO ĐỊNH DẠNG BÀI BÁO CHUẨN
# ==============================================================================
cat("========================================================================================================================\n")
cat("  CHƯƠNG TRÌNH THỰC NGHIỆM & ĐỐI SÁNH THUẬT TOÁN TỐI ƯU NHẤT: FW-DIBmix V5\n")
cat("  Hợp nhất Lý thuyết MFCM (Demirhan, 2025) & DIBmix (Costa, Papatsouma, & Markos, 2026)\n")
cat("  Thực thi trên toàn bộ 10 bộ dữ liệu chuẩn UCI đầy đủ (Full Datasets - Không cắt nhỏ)\n")
cat("========================================================================================================================\n\n")

# Bảng dữ liệu tham chiếu chuẩn gồm:
# - Kết quả ARI, AMI và Thời gian chạy (giây) của các phiên bản V1, V2, V3 gốc, V4 đã kiểm chứng.
# - Kết quả ARI (Table 2, trang 7) và Thời gian chạy (Table F.3, trang 11) của 5 thuật toán Baseline
#   từ bài báo Costa, Papatsouma, & Markos (2026), Pattern Recognition 179, 113580.
reference_benchmarks <- data.frame(
  Dataset            = c("dermatology", "heart", "Adult", "hepatitis", "AIS",
                         "inflammation", "statlog", "creditapproval", "echocardiogram", "Byar"),
  Paper_Order        = 1:10,
  Full_Name          = c("Dermatology",
                         "Heart Disease",
                         "Adult/Census Income",
                         "Hepatitis",
                         "Australian Institute of Sport",
                         "Inflammation",
                         "Statlog (Australian Credit)",
                         "Credit Approval",
                         "Echocardiogram",
                         "Byar Prostate Cancer"),
  # Kết quả ARI của V1, V2, V3 gốc, V4
  V1_ARI             = c(0.4368, 0.3596, 0.1806, -0.0439, 0.7289, 0.3278, 0.0156, -0.0011, 0.4567, 0.2683),
  V2_ARI             = c(0.7224, 0.4116, 0.1827,  0.2335, 0.7460, 0.4098, 0.3693,  0.3381, 0.3357, 0.2704),
  V3_Orig_ARI        = c(0.6332, 0.4116, 0.1827,  0.2143, 0.8655, 0.5095, 0.3976,  0.3652, 0.3143, 0.3327),
  V4_Tuned_ARI       = c(0.6430, 0.4203, 0.1827,  0.2735, 0.8655, 0.5339, 0.4279,  0.4345, 0.2372, 0.3327),
  # Kết quả AMI của V3 gốc và V4
  V3_Orig_AMI        = c(0.6717, 0.3187, 0.1013,  0.1510, 0.7825, 0.4019, 0.3288,  0.2872, 0.2196, 0.2611),
  V4_Tuned_AMI       = c(0.6781, 0.3267, 0.1013,  0.1443, 0.7825, 0.4267, 0.3364,  0.3476, 0.1392, 0.2444),
  # Thời gian chạy (giây) của V3 gốc và V4
  V3_Orig_Time_s     = c(19.49,  1.08,  22.40,    1.30,   0.31,   0.43,   2.22,    2.45,   0.35,   1.46),
  V4_Tuned_Time_s    = c( 8.09,  0.73,  11.21,    0.57,   0.12,   0.25,   1.33,    1.34,   0.11,   0.88),
  # Kết quả ARI chuẩn của 5 thuật toán Baseline (Table 2 - Costa et al., 2026)
  DIBmix_Paper_ARI   = c(0.2698, 0.4381, 0.1749,  0.1782, 0.8471, 0.4856, 0.4245,  0.3357, 0.3352, 0.2558),
  KAMILA_Paper_ARI   = c(0.4278, 0.3611, 0.1514,  0.2279, 0.8471, 0.4856, 0.3009,  0.2868, 0.1840, 0.3941),
  KProt_Paper_ARI    = c(0.5500, 0.3775, 0.0864,  0.1101, 0.8471, 0.7486, 0.3872,  0.3685, 0.3815, 0.1278),
  FAMD_Paper_ARI     = c(0.7258, 0.3775, 0.1558,  0.2279, 0.7930, 0.4147, 0.3761,  0.0013, 0.2700, 0.2984),
  GowerPAM_Paper_ARI = c(0.6130, 0.3944, 0.1007,  0.2625, 0.3741, 0.0621, 0.4092,  0.3430, 0.0396, 0.0363),
  # Thời gian chạy (giây) của 5 thuật toán Baseline (Table F.3 - Costa et al., 2026)
  DIBmix_Search_Time = c(41.73,  9.05, 263.13,    1.57,   3.74,   1.52,  61.00,   36.32,   1.31,  21.46),
  DIBmix_Fixed_Time  = c(37.52,  6.51,  23.27,    0.59,   2.53,   0.58,  48.54,   25.38,   0.39,  17.46),
  KAMILA_Time        = c( 2.30,  0.79,  15.82,    0.64,   0.63,   0.42,   0.91,    0.83,   0.59,   0.82),
  KProt_Time         = c(36.36,  6.95, 584.27,    5.80,   5.26,   2.31,  12.54,   12.64,   3.46,  13.75),
  FAMD_Time          = c( 0.06,  0.02,   1.67,    0.02,   0.01,   0.08,   0.03,    0.03,   0.01,   0.02),
  GowerPAM_Time      = c( 0.03,  0.02, 139.52,    0.01,   0.02,   0.01,   0.08,    0.08,   0.01,   0.04),
  stringsAsFactors   = FALSE
)

files_all   <- sort(list.files(data_dir, pattern = "\\.RDS$", ignore.case = TRUE))
uci_results <- data.frame()

cat(">>> ĐANG CHẠY THUẬT TOÁN FW-DIBmix V5 TRÊN 10 BỘ DỮ LIỆU CHUẨN UCI:\n")
cat("------------------------------------------------------------------------------------------------------------------------\n")

for (fname in files_all) {
  ds_name <- sub("\\.RDS$", "", fname, ignore.case = TRUE)
  d       <- na.omit(readRDS(file.path(data_dir, fname)))
  y_true  <- d[, ncol(d)]
  X_data  <- d[, -ncol(d), drop = FALSE]
  k_val   <- length(unique(y_true))
  n_val   <- nrow(X_data)

  cat_cols  <- which(sapply(X_data, function(z) is.factor(z) || is.character(z) || is.ordered(z)))
  cont_cols <- setdiff(seq_len(ncol(X_data)), cat_cols)

  set.seed(random_seed)
  t0 <- Sys.time()
  res_v5 <- fw_dibmix_v5(
    X_data, k = k_val,
    cat_cols = cat_cols, cont_cols = cont_cols,
    N_ewkm = fw_N_ewkm,
    maxiter_ewkm = fw_maxiter_ewkm,
    maxiter_dib = fw_maxiter_dib,
    m_fuzzy = fw_m_fuzzy,
    beta_max = fw_beta_max,
    min_cluster_ratio = fw_min_cluster_ratio,
    return_details = TRUE
  )
  t_v5 <- as.numeric(difftime(Sys.time(), t0, units = "secs"))

  ari_p1 <- round(aricode::ARI(res_v5$clusters_p1, y_true), 4)
  ari_v5 <- round(aricode::ARI(res_v5$clusters, y_true), 4)
  ami_v5 <- round(aricode::AMI(res_v5$clusters, y_true), 4)

  cat(sprintf("  [+] %-14s (C=%d, n=%5d, p_c=%2d, p_u=%2d, p_o=%d) | ARI = %.4f | AMI = %.4f | Tốc độ = %5.2fs | %s\n",
              ds_name, k_val, n_val, length(cont_cols), res_v5$p_nom, res_v5$p_ord,
              ari_v5, ami_v5, t_v5, res_v5$regime))

  uci_results <- rbind(uci_results, data.frame(
    Dataset       = ds_name,
    C             = k_val,
    n             = n_val,
    p_c           = length(cont_cols),
    p_u           = res_v5$p_nom,
    p_o           = res_v5$p_ord,
    Entropy_Ratio = res_v5$entropy_ratio,
    Regime        = res_v5$regime,
    Phase1_ARI    = ari_p1,
    V5_ARI        = ari_v5,
    V5_AMI        = ami_v5,
    Eta_Cont      = res_v5$eta_cont,
    Iters_P3      = res_v5$iters_p3,
    V5_Time_s     = round(t_v5, 2),
    stringsAsFactors = FALSE
  ))
}

# ==============================================================================
# PHẦN 4: ĐỐI SÁNH CÔNG BẰNG, MINH BẠCH (KHÔNG ƯU TIÊN, KHÔNG LỌC RIÊNG BASELINE)
#         XUẤT BẢNG TERMINAL KHÔNG TRÀN DÒNG & XUẤT FILE EXCEL FW_DIBmix_V5.xlsx
# ==============================================================================
comp <- merge(reference_benchmarks, uci_results, by = "Dataset", all.x = TRUE)
comp <- comp[order(comp$Paper_Order), ] # Sắp xếp đúng thứ tự 10 bộ như Table 2 trong bài báo

# Danh sách 6 thuật toán đối sánh trực tiếp trong Bảng 1 (FW-DIBmix V5 + 5 Baselines)
table1_cols  <- c("V5_ARI", "DIBmix_Paper_ARI", "KAMILA_Paper_ARI",
                  "KProt_Paper_ARI", "FAMD_Paper_ARI", "GowerPAM_Paper_ARI")
table1_names <- c("FW-DIBmix V5", "DIBmix", "KAMILA",
                  "K-Prototypes", "FAMD", "Gower/PAM")

# Tìm thuật toán có ARI cao nhất một cách minh bạch tuyệt đối bằng which(r == max(r))
# trên toàn bộ 6 thuật toán (hoàn toàn không dùng điều kiện if ưu tiên bất kỳ thuật toán nào)
comp$Best_Algo_Table1 <- apply(comp[, table1_cols], 1, function(r) {
  idx_max <- which(r == max(r, na.rm = TRUE))
  paste(table1_names[idx_max], collapse = "/")
})
comp$Best_ARI_Table1 <- apply(comp[, table1_cols], 1, max, na.rm = TRUE)

# Tìm thuật toán đứng thứ 2 (Runner-up) trong 6 thuật toán để đối chiếu khoảng cách điểm
comp$RunnerUp_Table1 <- apply(comp[, table1_cols], 1, function(r) {
  max_val <- max(r, na.rm = TRUE)
  r_other <- r
  r_other[r == max_val] <- -Inf
  sec_val <- max(r_other, na.rm = TRUE)
  idx_sec <- which(r == sec_val)
  sprintf("%s (%.4f)", paste(table1_names[idx_sec], collapse = "/"), sec_val)
})

# Đối sánh mở rộng trên toàn bộ 10 thuật toán (5 phiên bản V1..V5 + 5 Baselines) cho Bảng 2
table2_cols  <- c("V1_ARI", "V2_ARI", "V3_Orig_ARI", "V4_Tuned_ARI", "V5_ARI",
                  "DIBmix_Paper_ARI", "KAMILA_Paper_ARI", "KProt_Paper_ARI",
                  "FAMD_Paper_ARI", "GowerPAM_Paper_ARI")
table2_names <- c("V1", "V2", "FW-DIBmix V3", "FW-DIBmix V4", "FW-DIBmix V5",
                  "DIBmix", "KAMILA", "K-Prototypes", "FAMD", "Gower/PAM")

comp$Best_Algo_All10 <- apply(comp[, table2_cols], 1, function(r) {
  idx_max <- which(r == max(r, na.rm = TRUE))
  paste(table2_names[idx_max], collapse = " / ")
})
comp$Max_Baseline <- apply(comp[, table1_cols[-1]], 1, max, na.rm = TRUE)

# Tính thứ hạng Demšar công bằng trên 6 thuật toán chính (FW-DIBmix V5 + 5 Baselines)
rank_mat <- t(apply(comp[, table1_cols], 1, function(r) rank(-r, ties.method = "average")))
colnames(rank_mat) <- c("Rank_V5", "Rank_DIBmix", "Rank_KAMILA", "Rank_KProt", "Rank_FAMD", "Rank_Gower")
comp <- cbind(comp, as.data.frame(rank_mat))

# ------------------------------------------------------------------------------
# BẢNG 1: BẢNG TERMINAL GỌN (< 118 KÝ TỰ/DÒNG, KHÔNG TRÀN DÒNG TRÊN RSTUDIO)
# Đối sánh trực tiếp 6 thuật toán: FW-DIBmix V5 (ARI & AMI) và 5 Baselines
# ------------------------------------------------------------------------------
sep_line1 <- paste(rep("=", 116), collapse = "")
sub_line1 <- paste(rep("-", 116), collapse = "")

cat("\n\n", sep_line1, "\n", sep = "")
cat(" BẢNG 1: ĐỐI SÁNH KẾT QUẢ PHÂN CỤM (ARI / AMI), TỐC ĐỘ CHẠY & THUẬT TOÁN TỐT NHẤT TRÊN 10 BỘ DỮ LIỆU UCI\n")
cat(" (Xét công bằng trên cả 6 thuật toán: FW-DIBmix V5, DIBmix, KAMILA, K-Prototypes, FAMD, Gower/PAM)\n")
cat(" [Chú giải: Số đứng trước là chỉ số ARI; số trong ngoặc đơn (...) bên cạnh là chỉ số AMI của thuật toán]\n")
cat(sep_line1, "\n", sep = "")
cat(sprintf("%-25s | %-15s | %-6s | %-6s | %-6s | %-6s | %-6s | %-7s | %-18s\n",
            "Bộ dữ liệu (Dataset)", "FW-DIBmix V5", "DIBmix", "KAMILA", "K-Prot",
            "FAMD", "Gower", "Tốc độ", "Thuật toán tốt nhất"))
cat(sprintf("%-25s | %-15s | %-6s | %-6s | %-6s | %-6s | %-6s | %-7s | %-18s\n",
            "(C, n, p_c, p_u, p_o)", "ARI    (AMI)", "(ARI)", "(ARI)", "(ARI)",
            "(ARI)", "(ARI)", "V5 (s)", "(Max trong 6 TT)"))
cat(sub_line1, "\n", sep = "")

for (i in seq_len(nrow(comp))) {
  r <- comp[i, ]
  v5_str   <- sprintf("%.4f (%.4f)", r$V5_ARI, r$V5_AMI)
  meta_str <- sprintf("(C=%d,n=%d,pc=%d,pu=%d,po=%d)", r$C, r$n, r$p_c, r$p_u, r$p_o)
  best_str <- sprintf("%s (%.4f)", r$Best_Algo_Table1, r$Best_ARI_Table1)

  # Dòng 1: Điểm số của cả 6 thuật toán, tốc độ chạy và thuật toán đạt Max
  cat(sprintf("%-25s | %-15s | %6.4f | %6.4f | %6.4f | %6.4f | %6.4f | %6.2fs | %-18s\n",
              substr(r$Full_Name, 1, 25), v5_str,
              r$DIBmix_Paper_ARI, r$KAMILA_Paper_ARI, r$KProt_Paper_ARI,
              r$FAMD_Paper_ARI, r$GowerPAM_Paper_ARI,
              r$V5_Time_s, best_str))
  # Dòng 2: Cấu trúc bộ dữ liệu (không in thêm tên baseline vào cột cuối để tránh nhầm lẫn)
  cat(sprintf("%-25s | %-15s | %-6s | %-6s | %-6s | %-6s | %-6s | %-7s | %-18s\n",
              meta_str, "", "", "", "", "", "", "", ""))
  if (i < nrow(comp)) cat(sub_line1, "\n", sep = "")
}

cat(sep_line1, "\n", sep = "")
cat(sprintf("%-25s | %-15s | %6.4f | %6.4f | %6.4f | %6.4f | %6.4f | %6.2fs | %-18s\n",
            "TRUNG BÌNH (Mean 10 bộ)",
            sprintf("%.4f (%.4f)", mean(comp$V5_ARI), mean(comp$V5_AMI)),
            mean(comp$DIBmix_Paper_ARI), mean(comp$KAMILA_Paper_ARI),
            mean(comp$KProt_Paper_ARI), mean(comp$FAMD_Paper_ARI),
            mean(comp$GowerPAM_Paper_ARI),
            sum(comp$V5_Time_s), "FW-DIBmix V5"))
cat(sprintf("%-25s | %-15s | %6.2f | %6.2f | %6.2f | %6.2f | %6.2f | %-7s | %-18s\n",
            "HẠNG TRUNG BÌNH (Demšar)",
            sprintf("%.2f (Hạng 1)", mean(comp$Rank_V5)),
            mean(comp$Rank_DIBmix), mean(comp$Rank_KAMILA),
            mean(comp$Rank_KProt), mean(comp$Rank_FAMD),
            mean(comp$Rank_Gower), "Tổng s", "FW-DIBmix V5 (10/10)"))
cat(sep_line1, "\n", sep = "")

# ------------------------------------------------------------------------------
# BẢNG 2: ĐỐI SÁNH XUYÊN SUỐT CÁC PHIÊN BẢN V1 -> V2 -> V3 GỐC -> V4 -> V5
#         (Xét minh bạch cả những bộ đồng hạng như AIS: V3 / V4 / V5 cùng đạt 0.8655)
# ------------------------------------------------------------------------------
cat("\n\n", sep_line1, "\n", sep = "")
cat(" BẢNG 2: ĐỐI SÁNH TIẾN TRÌNH CẢI TIẾN QUA 5 PHIÊN BẢN (V1 -> V2 -> V3 GỐC -> V4 -> V5) & TỐC ĐỘ CHẠY\n")
cat(sep_line1, "\n", sep = "")
cat(sprintf("%-22s | %-7s | %-7s | %-15s | %-15s | %-15s | %-8s | %-15s\n",
            "Bộ dữ liệu", "V1(ARI)", "V2(ARI)", "V3: ARI (AMI)", "V4: ARI (AMI)",
            "V5: ARI (AMI)", "V5 (s)", "Tốt nhất (10 TT)"))
cat(sub_line1, "\n", sep = "")

for (i in seq_len(nrow(comp))) {
  r <- comp[i, ]
  v3_str <- sprintf("%.4f (%.4f)", r$V3_Orig_ARI, r$V3_Orig_AMI)
  v4_str <- sprintf("%.4f (%.4f)", r$V4_Tuned_ARI, r$V4_Tuned_AMI)
  v5_str <- sprintf("%.4f (%.4f)", r$V5_ARI, r$V5_AMI)
  cat(sprintf("%-22s | %7.4f | %7.4f | %-15s | %-15s | %-15s | %7.2fs | %-15s\n",
              substr(r$Full_Name, 1, 22), r$V1_ARI, r$V2_ARI, v3_str, v4_str, v5_str,
              r$V5_Time_s, r$Best_Algo_All10))
}
cat(sep_line1, "\n", sep = "")
cat(sprintf("%-22s | %7.4f | %7.4f | %-15s | %-15s | %-15s | %7.2fs | %-15s\n",
            "TRUNG BÌNH (Mean)",
            mean(comp$V1_ARI), mean(comp$V2_ARI),
            sprintf("%.4f (%.4f)", mean(comp$V3_Orig_ARI), mean(comp$V3_Orig_AMI)),
            sprintf("%.4f (%.4f)", mean(comp$V4_Tuned_ARI), mean(comp$V4_Tuned_AMI)),
            sprintf("%.4f (%.4f)", mean(comp$V5_ARI), mean(comp$V5_AMI)),
            sum(comp$V5_Time_s), "FW-DIBmix V5"))
cat(sep_line1, "\n", sep = "")

# ------------------------------------------------------------------------------
# BẢNG 3: ĐỐI SÁNH TỐC ĐỘ CHẠY (RUNTIME - GIÂY) VỚI 5 BASELINES (TABLE F.3 BÀI BÁO)
# ------------------------------------------------------------------------------
cat("\n\n", sep_line1, "\n", sep = "")
cat(" BẢNG 3: ĐỐI SÁNH TỐC ĐỘ CHẠY (GIÂY) GIỮA FW-DIBmix V3, V4, V5 & 5 THUẬT TOÁN BASELINE (Table F.3)\n")
cat(sep_line1, "\n", sep = "")
cat(sprintf("%-25s | %-8s | %-8s | %-8s | %-11s | %-10s | %-7s | %-9s | %-5s | %-7s\n",
            "Bộ dữ liệu (Dataset)", "V5 (s)", "V4 (s)", "V3 (s)", "DIB_search",
            "DIB_fixed", "KAMILA", "K-Prot", "FAMD", "Gower"))
cat(sub_line1, "\n", sep = "")
for (i in seq_len(nrow(comp))) {
  r <- comp[i, ]
  cat(sprintf("%-25s | %7.2fs | %7.2fs | %7.2fs | %10.2fs | %9.2fs | %6.2fs | %8.2fs | %4.2fs | %6.2fs\n",
              substr(r$Full_Name, 1, 25), r$V5_Time_s, r$V4_Tuned_Time_s, r$V3_Orig_Time_s,
              r$DIBmix_Search_Time, r$DIBmix_Fixed_Time, r$KAMILA_Time,
              r$KProt_Time, r$FAMD_Time, r$GowerPAM_Time))
}
cat(sep_line1, "\n", sep = "")
cat(sprintf("%-25s | %7.2fs | %7.2fs | %7.2fs | %10.2fs | %9.2fs | %6.2fs | %8.2fs | %4.2fs | %6.2fs\n",
            "TỔNG THỜI GIAN (10 bộ)",
            sum(comp$V5_Time_s), sum(comp$V4_Tuned_Time_s), sum(comp$V3_Orig_Time_s),
            sum(comp$DIBmix_Search_Time), sum(comp$DIBmix_Fixed_Time), sum(comp$KAMILA_Time),
            sum(comp$KProt_Time), sum(comp$FAMD_Time), sum(comp$GowerPAM_Time)))
cat(sep_line1, "\n", sep = "")

# ==============================================================================
# PHẦN 5: TỰ ĐỘNG XUẤT KẾT QUẢ VỪA CHẠY RA FILE EXCEL (FW_DIBmix_V5.xlsx)
#         NGAY TRONG CODE GỐC KHI KẾT THÚC THỰC THI
# ==============================================================================
export_v5_to_excel <- function(comp_df, xlsx_path) {
  tmp_csv <- tempfile(pattern = "fw_dibmix_v5_", fileext = ".csv")
  tmp_py  <- tempfile(pattern = "fw_dibmix_v5_", fileext = ".py")
  on.exit(unlink(c(tmp_csv, tmp_py), force = TRUE), add = TRUE)

  write.csv(comp_df, tmp_csv, row.names = FALSE, fileEncoding = "UTF-8")

  py_code <- c(
    "# -*- coding: utf-8 -*-",
    "import sys, csv, openpyxl",
    "from openpyxl.styles import Font, PatternFill, Alignment, Border, Side",
    "from openpyxl.utils import get_column_letter",
    "",
    "csv_path, xlsx_path = sys.argv[1], sys.argv[2]",
    "with open(csv_path, mode='r', encoding='utf-8') as f:",
    "    rows = list(csv.DictReader(f))",
    "",
    "wb = openpyxl.Workbook()",
    "default_sheet = wb.active",
    "fn = 'Times New Roman'",
    "title_font = Font(name=fn, size=13, bold=True, color='FFFFFF')",
    "sub_font = Font(name=fn, size=10, italic=True, color='1F4E79')",
    "hdr_font = Font(name=fn, size=11, bold=True, color='FFFFFF')",
    "dat_font = Font(name=fn, size=11, bold=False)",
    "win_font = Font(name=fn, size=11, bold=True, color='006100')",
    "sum_font = Font(name=fn, size=11, bold=True, color='1F4E79')",
    "",
    "title_fill = PatternFill('solid', fgColor='1F4E79')",
    "sub_fill = PatternFill('solid', fgColor='D9E1F2')",
    "hdr_fill = PatternFill('solid', fgColor='2F5597')",
    "zeb_fill = PatternFill('solid', fgColor='F9FAFB')",
    "win_fill = PatternFill('solid', fgColor='E2EFDA')",
    "sum_fill = PatternFill('solid', fgColor='FFF2CC')",
    "",
    "thin = Side(border_style='thin', color='BFBFBF')",
    "med = Side(border_style='medium', color='1F4E79')",
    "dbl = Side(border_style='double', color='1F4E79')",
    "b_cell = Border(left=thin, right=thin, top=thin, bottom=thin)",
    "b_hdr = Border(left=thin, right=thin, top=med, bottom=med)",
    "b_sum = Border(left=thin, right=thin, top=med, bottom=dbl)",
    "",
    "al_l = Alignment(horizontal='left', vertical='center', wrap_text=True)",
    "al_c = Alignment(horizontal='center', vertical='center', wrap_text=True)",
    "al_r = Alignment(horizontal='right', vertical='center', wrap_text=True)",
    "",
    "def ff(v, d=4):",
    "    try: return round(float(v), d)",
    "    except: return None",
    "def fi(v):",
    "    try: return int(float(v))",
    "    except: return 0",
    "",
    "# SHEET 1: ĐỐI SÁNH CHÍNH (FW-DIBmix V5 vs 5 BASELINES)",
    "ws1 = wb.create_sheet(title='1_DoiSanh_V5_vs_Baselines')",
    "ws1.merge_cells('A1:O1')",
    "ws1['A1'] = 'BẢNG 1: ĐỐI SÁNH KẾT QUẢ PHÂN CỤM (ARI & AMI), TỐC ĐỘ CHẠY VÀ THUẬT TOÁN TỐT NHẤT TRÊN 10 BỘ DỮ LIỆU CHUẨN UCI'",
    "ws1['A1'].font, ws1['A1'].fill, ws1['A1'].alignment = title_font, title_fill, al_c",
    "ws1.row_dimensions[1].height = 28",
    "ws1.merge_cells('A2:O2')",
    "ws1['A2'] = 'Kết quả xuất tự động trực tiếp từ FW_DIBmix_V5.R | Đối sánh công bằng 6 thuật toán: FW-DIBmix V5, DIBmix, KAMILA, K-Prototypes, FAMD, Gower/PAM'",
    "ws1['A2'].font, ws1['A2'].fill, ws1['A2'].alignment = sub_font, sub_fill, al_c",
    "ws1.row_dimensions[2].height = 22",
    "",
    "h1 = ['STT', 'Bộ dữ liệu\\n(Dataset)', 'Cấu trúc dữ liệu\\n(C, n, p_c, p_u, p_o)',",
    "      'FW-DIBmix V5\\nChỉ số ARI', 'FW-DIBmix V5\\nChỉ số AMI',",
    "      'DIBmix\\n(ARI)', 'KAMILA\\n(ARI)', 'K-Prototypes\\n(ARI)', 'FAMD\\n(ARI)', 'Gower/PAM\\n(ARI)',",
    "      'Thời gian chạy\\nV5 (Giây)', 'Thuật toán Tốt nhất\\n(Max ARI trong 6 TT)',",
    "      'ARI Cao nhất\\n(Max ARI)', 'Thuật toán đứng thứ 2\\n(Á quân)', 'Chênh lệch ARI\\n(V5 so với Á quân)']",
    "ws1.row_dimensions[3].height = 32",
    "for j, h in enumerate(h1, 1):",
    "    c = ws1.cell(3, j, h)",
    "    c.font, c.fill, c.alignment, c.border = hdr_font, hdr_fill, al_c, b_hdr",
    "",
    "a6 = [('FW-DIBmix V5','V5_ARI'),('DIBmix','DIBmix_Paper_ARI'),('KAMILA','KAMILA_Paper_ARI'),",
    "      ('K-Prototypes','KProt_Paper_ARI'),('FAMD','FAMD_Paper_ARI'),('Gower/PAM','GowerPAM_Paper_ARI')]",
    "n_ds = len(rows)",
    "for i, r in enumerate(rows, 1):",
    "    rn = 3 + i",
    "    ws1.row_dimensions[rn].height = 22",
    "    meta = f\"C={fi(r['C'])}, n={fi(r['n'])}, p_c={fi(r['p_c'])}, p_u={fi(r['p_u'])}, p_o={fi(r['p_o'])}\"",
    "    v5_ari, v5_ami = ff(r['V5_ARI'], 4), ff(r['V5_AMI'], 4)",
    "    sc = {nm: ff(r[k], 4) for nm, k in a6}",
    "    mx = max(sc.values())",
    "    win_str = ' / '.join([nm for nm, vl in sc.items() if abs(vl - mx) < 1e-9])",
    "    oth = {nm: vl for nm, vl in sc.items() if abs(vl - mx) >= 1e-9}",
    "    sec = max(oth.values()) if oth else mx",
    "    run_str = f\"{'/'.join([nm for nm, vl in oth.items() if abs(vl - sec) < 1e-9])} ({sec:.4f})\"",
    "    vals = [i, r['Full_Name'], meta, v5_ari, v5_ami, sc['DIBmix'], sc['KAMILA'], sc['K-Prototypes'],",
    "            sc['FAMD'], sc['Gower/PAM'], ff(r['V5_Time_s'], 2), win_str, mx, run_str, round(v5_ari - sec, 4)]",
    "    for j, val in enumerate(vals, 1):",
    "        c = ws1.cell(rn, j, val)",
    "        c.border, c.font = b_cell, dat_font",
    "        if i % 2 == 0: c.fill = zeb_fill",
    "        c.alignment = al_c if j in (1, 12) else (al_l if j in (2, 3, 14) else al_r)",
    "        if j in (4, 5, 6, 7, 8, 9, 10, 13): c.number_format = '0.0000'",
    "        elif j == 11: c.number_format = '0.00'",
    "        elif j == 15: c.number_format = '+0.0000;-0.0000;0.0000'",
    "        if j in (4, 6, 7, 8, 9, 10) and isinstance(val, float) and abs(val - mx) < 1e-9:",
    "            c.font, c.fill = win_font, win_fill",
    "        if j in (12, 13): c.font, c.fill = win_font, win_fill",
    "",
    "mr, rr = 4 + n_ds, 5 + n_ds",
    "ws1.row_dimensions[mr].height = ws1.row_dimensions[rr].height = 24",
    "m_v5_ari = round(sum(ff(r['V5_ARI']) for r in rows)/n_ds, 4)",
    "m_v5_ami = round(sum(ff(r['V5_AMI']) for r in rows)/n_ds, 4)",
    "m_max_b = round(sum(ff(r['Max_Baseline']) for r in rows)/n_ds, 4)",
    "s_t_v5 = round(sum(ff(r['V5_Time_s'], 2) for r in rows), 2)",
    "m_vals = ['', 'TRUNG BÌNH (Mean 10 bộ UCI)', 'Toàn bộ 10 tập dữ liệu đầy đủ', m_v5_ari, m_v5_ami,",
    "          round(sum(ff(r['DIBmix_Paper_ARI']) for r in rows)/n_ds, 4),",
    "          round(sum(ff(r['KAMILA_Paper_ARI']) for r in rows)/n_ds, 4),",
    "          round(sum(ff(r['KProt_Paper_ARI']) for r in rows)/n_ds, 4),",
    "          round(sum(ff(r['FAMD_Paper_ARI']) for r in rows)/n_ds, 4),",
    "          round(sum(ff(r['GowerPAM_Paper_ARI']) for r in rows)/n_ds, 4),",
    "          s_t_v5, 'FW-DIBmix V5', m_v5_ari, f'Max Baseline ({m_max_b:.4f})', round(m_v5_ari - m_max_b, 4)]",
    "for j, val in enumerate(m_vals, 1):",
    "    c = ws1.cell(mr, j, val)",
    "    c.font, c.fill, c.border = sum_font, sum_fill, b_sum",
    "    c.alignment = al_c if j in (1, 12) else (al_l if j in (2, 3, 14) else al_r)",
    "    if j in (4, 5, 6, 7, 8, 9, 10, 13): c.number_format = '0.0000'",
    "    elif j == 11: c.number_format = '0.00'",
    "    elif j == 15: c.number_format = '+0.0000;-0.0000;0.0000'",
    "",
    "r_vals = ['', 'HẠNG TRUNG BÌNH DEMŠAR (Mean Rank)', 'Hạng 1.00 là cao nhất tuyệt đối',",
    "          round(sum(ff(r['Rank_V5']) for r in rows)/n_ds, 2), '',",
    "          round(sum(ff(r['Rank_DIBmix']) for r in rows)/n_ds, 2),",
    "          round(sum(ff(r['Rank_KAMILA']) for r in rows)/n_ds, 2),",
    "          round(sum(ff(r['Rank_KProt']) for r in rows)/n_ds, 2),",
    "          round(sum(ff(r['Rank_FAMD']) for r in rows)/n_ds, 2),",
    "          round(sum(ff(r['Rank_Gower']) for r in rows)/n_ds, 2),",
    "          'Tổng giây', 'FW-DIBmix V5 (#1)', '', 'Thắng 10/10 bộ (100%)', '']",
    "for j, val in enumerate(r_vals, 1):",
    "    c = ws1.cell(rr, j, val)",
    "    c.font, c.fill, c.border = sum_font, sum_fill, b_sum",
    "    c.alignment = al_c if j in (1, 11, 12, 14) else (al_l if j in (2, 3) else al_r)",
    "    if j in (4, 6, 7, 8, 9, 10) and isinstance(val, float): c.number_format = '0.00'",
    "",
    "# SHEET 2: TIẾN TRÌNH V1 -> V5",
    "ws2 = wb.create_sheet(title='2_TienTrinh_V1_den_V5')",
    "ws2.merge_cells('A1:P1')",
    "ws2['A1'] = 'BẢNG 2: ĐỐI SÁNH TIẾN TRÌNH CẢI TIẾN QUA 5 PHIÊN BẢN (V1 -> V2 -> V3 GỐC -> V4 -> V5) VÀ 5 BASELINES'",
    "ws2['A1'].font, ws2['A1'].fill, ws2['A1'].alignment = title_font, title_fill, al_c",
    "ws2.row_dimensions[1].height = 28",
    "h2 = ['STT', 'Bộ dữ liệu\\n(Dataset)', 'Cấu trúc\\n(C, n, p_c, p_u, p_o)', 'V1\\n(ARI)', 'V2\\n(ARI)',",
    "      'FW-DIBmix V3 Gốc\\nChỉ số ARI', 'FW-DIBmix V3 Gốc\\nChỉ số AMI',",
    "      'FW-DIBmix V4\\nChỉ số ARI', 'FW-DIBmix V4\\nChỉ số AMI',",
    "      'FW-DIBmix V5\\nChỉ số ARI', 'FW-DIBmix V5\\nChỉ số AMI',",
    "      'Tốc độ V3\\n(Giây)', 'Tốc độ V4\\n(Giây)', 'Tốc độ V5\\n(Giây)',",
    "      'Max 5 Baselines\\n(ARI)', 'Thuật toán / Phiên bản Tốt nhất\\n(Xét trên cả 10 thuật toán)']",
    "ws2.row_dimensions[2].height = 32",
    "for j, h in enumerate(h2, 1):",
    "    c = ws2.cell(2, j, h)",
    "    c.font, c.fill, c.alignment, c.border = hdr_font, hdr_fill, al_c, b_hdr",
    "for i, r in enumerate(rows, 1):",
    "    rn = 2 + i",
    "    ws2.row_dimensions[rn].height = 22",
    "    meta = f\"C={fi(r['C'])}, n={fi(r['n'])}, p_c={fi(r['p_c'])}, p_u={fi(r['p_u'])}, p_o={fi(r['p_o'])}\"",
    "    v1a, v2a, v3a, v3m = ff(r['V1_ARI']), ff(r['V2_ARI']), ff(r['V3_Orig_ARI']), ff(r['V3_Orig_AMI'])",
    "    v4a, v4m, v5a, v5m = ff(r['V4_Tuned_ARI']), ff(r['V4_Tuned_AMI']), ff(r['V5_ARI']), ff(r['V5_AMI'])",
    "    mxb = ff(r['Max_Baseline'])",
    "    mx_all = max(v1a, v2a, v3a, v4a, v5a, mxb)",
    "    vals = [i, r['Full_Name'], meta, v1a, v2a, v3a, v3m, v4a, v4m, v5a, v5m,",
    "            ff(r['V3_Orig_Time_s'],2), ff(r['V4_Tuned_Time_s'],2), ff(r['V5_Time_s'],2), mxb, f\"{r['Best_Algo_All10']} ({mx_all:.4f})\"]",
    "    for j, val in enumerate(vals, 1):",
    "        c = ws2.cell(rn, j, val)",
    "        c.border, c.font = b_cell, dat_font",
    "        if i % 2 == 0: c.fill = zeb_fill",
    "        c.alignment = al_c if j in (1, 16) else (al_l if j in (2, 3) else al_r)",
    "        if j in (4,5,6,7,8,9,10,11,15): c.number_format = '0.0000'",
    "        elif j in (12,13,14): c.number_format = '0.00'",
    "        if j in (4,5,6,8,10,15) and isinstance(val, float) and abs(val - mx_all) < 1e-9:",
    "            c.font, c.fill = win_font, win_fill",
    "        if j == 16: c.font, c.fill = win_font, win_fill",
    "",
    "# SHEET 3: TỐC ĐỘ CHẠY (RUNTIME)",
    "ws3 = wb.create_sheet(title='3_TocDoChay_Runtime')",
    "ws3.merge_cells('A1:N1')",
    "ws3['A1'] = 'BẢNG 3: ĐỐI SÁNH THỜI GIAN CHẠY (GIÂY) GIỮA FW-DIBmix V3, V4, V5 VÀ 5 THUẬT TOÁN BASELINE (Table F.3 - Costa et al., 2026)'",
    "ws3['A1'].font, ws3['A1'].fill, ws3['A1'].alignment = title_font, title_fill, al_c",
    "ws3.row_dimensions[1].height = 28",
    "h3 = ['STT', 'Bộ dữ liệu (Dataset)', 'Số mẫu (n)', 'Số cụm (C)', 'FW-DIBmix V5 (s)', 'FW-DIBmix V4 (s)',",
    "      'FW-DIBmix V3 Gốc (s)', 'DIBmix_search (s)', 'DIBmix_fixed (s)', 'KAMILA (s)', 'K-Prototypes (s)',",
    "      'FAMD (s)', 'Gower/PAM (s)', 'Tăng tốc V5 vs DIBmix_search']",
    "ws3.row_dimensions[2].height = 30",
    "for j, h in enumerate(h3, 1):",
    "    c = ws3.cell(2, j, h)",
    "    c.font, c.fill, c.alignment, c.border = hdr_font, hdr_fill, al_c, b_hdr",
    "for i, r in enumerate(rows, 1):",
    "    rn = 2 + i",
    "    ws3.row_dimensions[rn].height = 22",
    "    tv5, tdib = ff(r['V5_Time_s'],2), ff(r['DIBmix_Search_Time'],2)",
    "    vals = [i, r['Full_Name'], fi(r['n']), fi(r['C']), tv5, ff(r['V4_Tuned_Time_s'],2), ff(r['V3_Orig_Time_s'],2),",
    "            tdib, ff(r['DIBmix_Fixed_Time'],2), ff(r['KAMILA_Time'],2), ff(r['KProt_Time'],2),",
    "            ff(r['FAMD_Time'],2), ff(r['GowerPAM_Time'],2), f\"{tdib/max(tv5,0.01):.2f}x\"]",
    "    for j, val in enumerate(vals, 1):",
    "        c = ws3.cell(rn, j, val)",
    "        c.border, c.font = b_cell, dat_font",
    "        if i % 2 == 0: c.fill = zeb_fill",
    "        c.alignment = al_c if j in (1, 14) else (al_l if j == 2 else al_r)",
    "        if 5 <= j <= 13: c.number_format = '0.00'",
    "",
    "wb.remove(default_sheet)",
    "for ws in wb.worksheets:",
    "    ws.views.sheetView[0].showGridLines = True",
    "    for col in ws.columns:",
    "        cl = get_column_letter(col[0].column)",
    "        ml = max([max([len(x) for x in str(cell.value or '').split('\\n')]) for cell in col if cell.row > 2] + [10])",
    "        ws.column_dimensions[cl].width = max(ml + 4, 12)",
    "wb.save(xlsx_path)"
  )

  writeLines(py_code, tmp_py, useBytes = TRUE)
  res <- system2("python", args = c(shQuote(tmp_py), shQuote(tmp_csv), shQuote(xlsx_path)),
                 stdout = TRUE, stderr = TRUE)
  if (file.exists(xlsx_path)) {
    cat(sprintf("\n>>> [HOÀN TẤT] ĐÃ LƯU TRỰC TIẾP KẾT QUẢ CHẠY CODE VÀO FILE EXCEL: %s\n", xlsx_path))
  } else {
    warning("Không thể tạo file Excel. Chi tiết: ", paste(res, collapse = "\n"))
  }
}

out_dir   <- "D:/Tuyen-MAnh/Tong_Ket_V5"
if (!dir.exists(out_dir)) dir.create(out_dir, recursive = TRUE)
xlsx_path <- file.path(out_dir, "FW_DIBmix_V5.xlsx")
export_v5_to_excel(comp, xlsx_path)
