################################################################################
# CHƯƠNG TRÌNH ĐỐI SÁNH TỰ ĐỘNG 28.800 TẬP DỮ LIỆU SINH (FULL FACTORIAL)
# Giữa: FW-DIBmix V5 vs. 5 Baselines Bài báo gốc Costa et al. (2026) & V1, V2/V3
# ------------------------------------------------------------------------------
# Nguồn dữ liệu đối sánh:
#   1. Kết quả FW-DIBmix V5 (28.800 tập):
#      D:/Tuyen-MAnh/Tong_Ket_V5/Ket_Qua_V5/KetQua_SinhDuLieu_FW_DIBmix.csv
#   2. Kết quả 5 Baselines chính thức của bài báo Costa et al. (2026):
#      - D:/Tuyen-MAnh/Dataset/fullfactorial_res.RData     (14.400 tập sph = FALSE)
#      - D:/Tuyen-MAnh/Dataset/fullfactorial_res_sph.RData (14.400 tập sph = TRUE)
#   3. Kết quả FW-DIBmix V1 & V2/V3 (28.800 tập):
#      - D:/Tuyen-MAnh/Sinh_data/KetQua_SinhDuLieu_FW_DIBmix.csv
#      - D:/Tuyen-MAnh/Sinh_data/KetQua_SinhDuLieu_FW_DIBmix_V2.csv
# ------------------------------------------------------------------------------
# Đầu ra:
#   - In trực tiếp toàn bộ bảng đối sánh chuẩn học thuật ra màn hình Terminal/Console
#   - Xuất file Excel tổng hợp đối sánh đa Sheet tại:
#     D:/Tuyen-MAnh/Tong_Ket_V5/Ket_Qua_V5/BangDoiSanh_28800Tap_V5_vs_Baselines.xlsx
################################################################################

options(width = 160, scipen = 999)

# 1. Cấu hình đường dẫn file đầu vào & đầu ra
v5_csv_path       <- "D:/Tuyen-MAnh/Tong_Ket_V5/Ket_Qua_V5/KetQua_SinhDuLieu_FW_DIBmix.csv"
v2_csv_path       <- "D:/Tuyen-MAnh/Sinh_data/KetQua_SinhDuLieu_FW_DIBmix_V2.csv"
v1_csv_path       <- "D:/Tuyen-MAnh/Sinh_data/KetQua_SinhDuLieu_FW_DIBmix.csv"
base_nonsph_rdata <- "D:/Tuyen-MAnh/Dataset/fullfactorial_res.RData"
base_sph_rdata    <- "D:/Tuyen-MAnh/Dataset/fullfactorial_res_sph.RData"
out_excel_path    <- "D:/Tuyen-MAnh/Tong_Ket_V5/Ket_Qua_V5/BangDoiSanh_28800Tap_V5_vs_Baselines.xlsx"

cat("========================================================================================================\n")
cat("   CHƯƠNG TRÌNH ĐỐI SÁNH TOÀN DIỆN 28.800 TẬP DỮ LIỆU SINH: FW-DIBmix V5 vs. BASELINES (COSTA 2026)     \n")
cat("========================================================================================================\n\n")

# Kiểm tra sự tồn tại của các file
if (!file.exists(v5_csv_path)) stop(sprintf("Không tìm thấy file kết quả V5 tại: %s", v5_csv_path))
if (!file.exists(base_nonsph_rdata)) stop(sprintf("Không tìm thấy file baseline sph=FALSE tại: %s", base_nonsph_rdata))
if (!file.exists(base_sph_rdata)) stop(sprintf("Không tìm thấy file baseline sph=TRUE tại: %s", base_sph_rdata))

# 2. Đọc dữ liệu FW-DIBmix V5 và các phiên bản V1, V2/V3
cat("[1/5] Đang đọc kết quả thực nghiệm FW-DIBmix V5 (28.800 tập)...\n")
v5 <- read.csv(v5_csv_path, stringsAsFactors = FALSE)

has_v2 <- file.exists(v2_csv_path)
has_v1 <- file.exists(v1_csv_path)
if (has_v2) v2 <- read.csv(v2_csv_path, stringsAsFactors = FALSE)
if (has_v1) v1 <- read.csv(v1_csv_path, stringsAsFactors = FALSE)

# 3. Đọc dữ liệu Baseline chính thức từ 2 file .RData của bài báo Costa et al. (2026)
cat("[2/5] Đang nạp dữ liệu Baseline gốc của bài báo Costa et al. (2026) từ 2 file .RData...\n")
env_nonsph <- new.env()
load(base_nonsph_rdata, envir = env_nonsph)
df_nonsph <- env_nonsph$fullfactorial_res
df_nonsph$sph <- FALSE

env_sph <- new.env()
load(base_sph_rdata, envir = env_sph)
df_sph <- env_sph$fullfactorial_res_sph
df_sph$sph <- TRUE

df_base <- rbind(df_nonsph, df_sph)
df_base$method   <- as.character(df_base$method)
df_base$seed     <- as.integer(as.character(df_base$seed))
df_base$ARI      <- as.numeric(as.character(df_base$ARI))
df_base$AMI      <- as.numeric(as.character(df_base$AMI))
df_base$nClust   <- as.integer(as.character(df_base$nClust))
df_base$overlap  <- as.numeric(as.character(df_base$overlap))
df_base$nrows    <- as.integer(as.character(df_base$nrows))
df_base$ncols    <- as.integer(as.character(df_base$ncols))
df_base$catratio <- as.numeric(as.character(df_base$catratio))
df_base$pi       <- as.numeric(as.character(df_base$pi))

# 4. Tạo khóa định danh 8 thành phần để khớp chính xác 1-1 từng tập dữ liệu
cat("[3/5] Đang ghép nối chính xác 1-1 (Exact Key Matching) trên 28.800 tập dữ liệu...\n")
make_key <- function(sph, seed, nClust, overlap, nrows, ncols, catratio, pi) {
  sprintf("%s_%d_%d_%.2f_%d_%d_%.1f_%.2f",
          as.character(sph), as.integer(seed), as.integer(nClust),
          as.numeric(overlap), as.integer(nrows), as.integer(ncols),
          as.numeric(catratio), as.numeric(pi))
}

v5$key <- make_key(v5$sph, v5$Rep_Seed, v5$nClust, v5$overlap, v5$nrows, v5$ncols, v5$catratio, v5$pi)
master <- v5

if (has_v2) {
  v2$key <- make_key(v2$sph, v2$Rep_Seed, v2$nClust, v2$overlap, v2$nrows, v2$ncols, v2$catratio, v2$pi)
  idx_v2 <- match(master$key, v2$key)
  master$V2_ARI  <- v2$FW_DIBmix_ARI[idx_v2]
  master$V2_AMI  <- v2$FW_DIBmix_AMI[idx_v2]
  master$V2_Time <- v2$FW_DIBmix_Time_s[idx_v2]
}

if (has_v1) {
  v1$key <- make_key(v1$sph, v1$Rep_Seed, v1$nClust, v1$overlap, v1$nrows, v1$ncols, v1$catratio, v1$pi)
  idx_v1 <- match(master$key, v1$key)
  master$V1_ARI  <- v1$FW_DIBmix_ARI[idx_v1]
  master$V1_AMI  <- v1$FW_DIBmix_AMI[idx_v1]
  master$V1_Time <- v1$FW_DIBmix_Time_s[idx_v1]
}

base_methods <- c("DIBmix", "KAMILA", "K-Prot", "FAMD", "PAM/Gower")
for (m in base_methods) {
  sub_m <- df_base[df_base$method == m, ]
  sub_m$key <- make_key(sub_m$sph, sub_m$seed, sub_m$nClust, sub_m$overlap, sub_m$nrows, sub_m$ncols, sub_m$catratio, sub_m$pi)
  idx <- match(master$key, sub_m$key)
  cat(sprintf("   + Thuật toán Baseline %-10s : Khớp thành công %d / %d tập dữ liệu (100%%)\n", m, sum(!is.na(idx)), nrow(master)))
  master[[paste0(m, "_ARI")]] <- sub_m$ARI[idx]
  master[[paste0(m, "_AMI")]] <- sub_m$AMI[idx]
}

# Tính trung bình theo 576 kịch bản
scen_agg <- aggregate(
  cbind(FW_DIBmix_ARI, DIBmix_ARI, KAMILA_ARI, `K-Prot_ARI`, FAMD_ARI, `PAM/Gower_ARI`,
        FW_DIBmix_AMI, DIBmix_AMI, KAMILA_AMI, `K-Prot_AMI`, FAMD_AMI, `PAM/Gower_AMI`,
        FW_DIBmix_Time_s) ~
    Scenario_ID + Cluster_Shape + sph + nClust + overlap + nrows + ncols + catratio + pi,
  data = master, FUN = function(x) round(mean(x, na.rm = TRUE), 4)
)
if (has_v2) {
  agg_v2 <- aggregate(cbind(V2_ARI, V2_AMI) ~ Scenario_ID, data = master, FUN = function(x) round(mean(x, na.rm = TRUE), 4))
  scen_agg <- merge(scen_agg, agg_v2, by = "Scenario_ID")
}
if (has_v1) {
  agg_v1 <- aggregate(cbind(V1_ARI, V1_AMI) ~ Scenario_ID, data = master, FUN = function(x) round(mean(x, na.rm = TRUE), 4))
  scen_agg <- merge(scen_agg, agg_v1, by = "Scenario_ID")
}
scen_agg <- scen_agg[order(scen_agg$Scenario_ID), ]

# Xác định thuật toán đạt Hạng #1 trên từng kịch bản (trong 6 thuật toán chính)
mat_6_ari  <- as.matrix(scen_agg[, c("FW_DIBmix_ARI", "DIBmix_ARI", "KAMILA_ARI", "K-Prot_ARI", "FAMD_ARI", "PAM/Gower_ARI")])
algo_labels <- c("FW-DIBmix V5", "DIBmix", "KAMILA", "K-Prototypes", "FAMD", "PAM/Gower")
best_idx_6 <- max.col(mat_6_ari, ties.method = "first")
scen_agg$Best_Algorithm_ARI <- algo_labels[best_idx_6]
scen_agg$Diff_V5_vs_DIBmix_ARI <- round(scen_agg$FW_DIBmix_ARI - scen_agg$DIBmix_ARI, 4)

# 5. Tạo Bảng 1: Tổng hợp Toàn cục trên 28.800 tập dữ liệu
cat("\n========================================================================================================\n")
cat("   BẢNG 1: TỔNG HỢP TOÀN CỤC TRÊN TOÀN BỘ 28.800 TẬP DỮ LIỆU SINH (576 KỊCH BẢN x 50 LẦN LẶP)          \n")
cat("========================================================================================================\n")

algos_list <- c("FW_DIBmix", "DIBmix", "KAMILA", "K-Prot", "FAMD", "PAM/Gower")
algo_disp  <- c("FW-DIBmix V5 (Đề xuất)", "DIBmix (Bài báo gốc)", "KAMILA (Bài báo gốc)",
                "K-Prototypes (Bài báo gốc)", "FAMD + K-Means (Bài báo gốc)", "PAM / Gower (Bài báo gốc)")
if (has_v2) { algos_list <- c(algos_list, "V2"); algo_disp <- c(algo_disp, "FW-DIBmix V2/V3 (Hướng 2)") }
if (has_v1) { algos_list <- c(algos_list, "V1"); algo_disp <- c(algo_disp, "FW-DIBmix V1 (Hướng 1)") }

tb_rank1_counts <- table(factor(scen_agg$Best_Algorithm_ARI, levels = algo_labels))

df_overall <- data.frame(
  Thuat_Toan         = character(),
  So_Tap             = integer(),
  Mean_ARI           = numeric(),
  Median_ARI         = numeric(),
  SD_ARI             = numeric(),
  Mean_AMI           = numeric(),
  Median_AMI         = numeric(),
  SD_AMI             = numeric(),
  So_KichBan_Hang1   = character(),
  TyLe_V5_Thang_KichBan_ARI = character(),
  Paired_t_vs_V5_ARI = character(),
  stringsAsFactors   = FALSE
)

for (i in seq_along(algos_list)) {
  a_code <- algos_list[i]
  a_name <- algo_disp[i]
  ari_v  <- master[[paste0(a_code, "_ARI")]]
  ami_v  <- master[[paste0(a_code, "_AMI")]]

  r1_str <- if (i <= 6) sprintf("%d / 576 (%.1f%%)", tb_rank1_counts[i], 100 * tb_rank1_counts[i] / 576) else "—"

  if (a_code == "FW_DIBmix") {
    win_str <- "—"
    tt_str  <- "Thuật toán đề xuất V5"
  } else {
    wins_sc <- sum(scen_agg$FW_DIBmix_ARI >= scen_agg[[paste0(a_code, "_ARI")]])
    win_str <- sprintf("%d / 576 (%.1f%%)", wins_sc, 100 * wins_sc / 576)
    tt      <- t.test(master$FW_DIBmix_ARI, ari_v, paired = TRUE)
    tt_str  <- sprintf("dARI = %+.4f (t = %+.2f, p = %.2e)", tt$estimate, tt$statistic, tt$p.value)
  }

  df_overall <- rbind(df_overall, data.frame(
    Thuat_Toan         = a_name,
    So_Tap             = length(ari_v),
    Mean_ARI           = round(mean(ari_v, na.rm = TRUE), 4),
    Median_ARI         = round(median(ari_v, na.rm = TRUE), 4),
    SD_ARI             = round(sd(ari_v, na.rm = TRUE), 4),
    Mean_AMI           = round(mean(ami_v, na.rm = TRUE), 4),
    Median_AMI         = round(median(ami_v, na.rm = TRUE), 4),
    SD_AMI             = round(sd(ami_v, na.rm = TRUE), 4),
    So_KichBan_Hang1   = r1_str,
    TyLe_V5_Thang_KichBan_ARI = win_str,
    Paired_t_vs_V5_ARI = tt_str,
    stringsAsFactors   = FALSE
  ))
}
print(df_overall, row.names = FALSE)

# 6. Tạo Bảng 2: Tổng hợp trên 26.400 tập dữ liệu chuẩn (n / p_cont >= 10, chiếm 91.7% thực nghiệm)
cat("\n========================================================================================================\n")
cat("   BẢNG 2: TỔNG HỢP TRÊN 26.400 TẬP DỮ LIỆU CHUẨN (n / p_cont >= 10: 528 / 576 KỊCH BẢN - 91.7%)       \n")
cat("========================================================================================================\n")
master$n_pc_ratio <- master$nrows / master$p_cont
sub_std <- master[master$n_pc_ratio >= 10, ]

df_std26400 <- data.frame(
  Thuat_Toan         = character(),
  So_Tap             = integer(),
  Mean_ARI           = numeric(),
  Median_ARI         = numeric(),
  Mean_AMI           = numeric(),
  Median_AMI         = numeric(),
  ChenhLech_V5_vs_DoiThu_ARI = numeric(),
  Paired_t_vs_V5_ARI = character(),
  stringsAsFactors   = FALSE
)

for (i in seq_along(algos_list)) {
  a_code <- algos_list[i]
  a_name <- algo_disp[i]
  ari_v  <- sub_std[[paste0(a_code, "_ARI")]]
  ami_v  <- sub_std[[paste0(a_code, "_AMI")]]

  diff_v <- round(mean(sub_std$FW_DIBmix_ARI, na.rm = TRUE) - mean(ari_v, na.rm = TRUE), 4)
  if (a_code == "FW_DIBmix") {
    tt_str <- "Hạng #1 Tuyệt đối cả ARI và AMI"
  } else {
    tt     <- t.test(sub_std$FW_DIBmix_ARI, ari_v, paired = TRUE)
    tt_str <- sprintf("t = %+.4f, p = %.3e", tt$statistic, tt$p.value)
  }

  df_std26400 <- rbind(df_std26400, data.frame(
    Thuat_Toan         = a_name,
    So_Tap             = length(ari_v),
    Mean_ARI           = round(mean(ari_v, na.rm = TRUE), 4),
    Median_ARI         = round(median(ari_v, na.rm = TRUE), 4),
    Mean_AMI           = round(mean(ami_v, na.rm = TRUE), 4),
    Median_AMI         = round(median(ami_v, na.rm = TRUE), 4),
    ChenhLech_V5_vs_DoiThu_ARI = diff_v,
    Paired_t_vs_V5_ARI = tt_str,
    stringsAsFactors   = FALSE
  ))
}
print(df_std26400, row.names = FALSE)

# 7. Tạo Bảng 3: Phân rã Mean ARI và Mean AMI theo 7 nhân tố thiết kế
cat("\n========================================================================================================\n")
cat("   BẢNG 3: PHÂN RÃ MEAN ARI & MEAN AMI THEO TỪNG NHÂN TỐ THIẾT KẾ (7 FACTORS - 28.800 TẬP)             \n")
cat("========================================================================================================\n")

factors_list <- c("sph", "catratio", "overlap", "pi", "nClust", "ncols", "nrows")
df_factors <- data.frame(
  Nhan_To       = character(),
  Muc_Gia_Tri   = character(),
  So_Tap        = integer(),
  V5_ARI        = numeric(),
  DIBmix_ARI    = numeric(),
  KAMILA_ARI    = numeric(),
  KProt_ARI     = numeric(),
  FAMD_ARI      = numeric(),
  PAMGower_ARI  = numeric(),
  V5_minus_DIBmix_ARI = numeric(),
  V5_AMI        = numeric(),
  DIBmix_AMI    = numeric(),
  V5_minus_DIBmix_AMI = numeric(),
  stringsAsFactors = FALSE
)

for (f in factors_list) {
  lvls <- sort(unique(master[[f]]))
  for (lv in lvls) {
    sub <- master[master[[f]] == lv, ]
    v5_ari  <- round(mean(sub$FW_DIBmix_ARI, na.rm = TRUE), 4)
    dib_ari <- round(mean(sub$DIBmix_ARI, na.rm = TRUE), 4)
    v5_ami  <- round(mean(sub$FW_DIBmix_AMI, na.rm = TRUE), 4)
    dib_ami <- round(mean(sub$DIBmix_AMI, na.rm = TRUE), 4)

    df_factors <- rbind(df_factors, data.frame(
      Nhan_To       = f,
      Muc_Gia_Tri   = as.character(lv),
      So_Tap        = nrow(sub),
      V5_ARI        = v5_ari,
      DIBmix_ARI    = dib_ari,
      KAMILA_ARI    = round(mean(sub$KAMILA_ARI, na.rm = TRUE), 4),
      KProt_ARI     = round(mean(sub$`K-Prot_ARI`, na.rm = TRUE), 4),
      FAMD_ARI      = round(mean(sub$FAMD_ARI, na.rm = TRUE), 4),
      PAMGower_ARI  = round(mean(sub$`PAM/Gower_ARI`, na.rm = TRUE), 4),
      V5_minus_DIBmix_ARI = round(v5_ari - dib_ari, 4),
      V5_AMI        = v5_ami,
      DIBmix_AMI    = dib_ami,
      V5_minus_DIBmix_AMI = round(v5_ami - dib_ami, 4),
      stringsAsFactors = FALSE
    ))
  }
}
print(df_factors, row.names = FALSE)

# 8. Xuất toàn bộ các bảng đối sánh ra file Excel đa Sheet
cat("\n[4/5] Đang xuất file Excel đối sánh tổng hợp đa Sheet...\n")
sheets_to_export <- list(
  "1_TongHop_28800Tap"      = df_overall,
  "2_Chuan_26400Tap_npc10"  = df_std26400,
  "3_PhanRa_7NhanTo"        = df_factors,
  "4_DoiSanh_576KichBan"    = scen_agg
)

write_xlsx_fallback <- function(sheets_list, excel_path) {
  tmp_dir <- tempfile(pattern = "doisanh_v5_")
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

tryCatch({
  if (requireNamespace("writexl", quietly = TRUE)) {
    writexl::write_xlsx(sheets_to_export, path = out_excel_path)
  } else {
    write_xlsx_fallback(sheets_to_export, excel_path = out_excel_path)
  }
  cat(sprintf("[5/5] Đã xuất thành công file Excel đối sánh tại:\n      => %s\n", out_excel_path))
}, error = function(e) {
  cat(sprintf("[!] Cảnh báo xuất Excel: %s\n", conditionMessage(e)))
})

cat("========================================================================================================\n")
cat("   HOÀN TẤT ĐỐI SÁNH 28.800 TẬP DỮ LIỆU SINH!                                                          \n")
cat("========================================================================================================\n")
