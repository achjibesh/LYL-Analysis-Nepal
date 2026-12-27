# ==============================================================================
# 00_functions_helpers.R
# Helper functions that prepare inputs for, and summarise outputs of, the
# life-years-lost functions in 00_functions_lyl_vcr.R (which are not modified).
# ==============================================================================

# Matrix of deaths by cause: rows = single ages 0..AGE_OPEN, columns = causes.
# Ages where a stratum has no deaths at all take the cause distribution of the
# same sex and age at national level (instead of adding artificial deaths).
cause_matrix <- function(dc, pl, sx, causes, cause_col = "cause4", national = NULL) {
  x <- dc[place == pl & sex == sx, .(deaths = sum(deaths)), by = c("age", cause_col)]
  setnames(x, cause_col, "cause")
  x <- x[cause %in% causes]
  g <- CJ(age = 0:AGE_OPEN, cause = causes)
  x <- merge(g, x, by = c("age", "cause"), all.x = TRUE)[is.na(deaths), deaths := 0]
  M <- as.matrix(dcast(x, age ~ cause, value.var = "deaths")[, ..causes])
  empty <- rowSums(M) == 0
  if (any(empty)) {
    if (is.null(national)) national <- cause_matrix(dc, "Nepal", sx, causes, cause_col)
    M[empty, ] <- national[empty, ]
    still <- rowSums(M) == 0
    M[still, ] <- 1                      # no deaths anywhere at that age: equal shares
  }
  rownames(M) <- 0:AGE_OPEN
  M
}

# Life table + LYL decomposition for one stratum.
#   mx     : single-year death rates 0..AGE_OPEN (last = open interval)
#   W      : cause matrix from cause_matrix(), rows 0..AGE_OPEN
#   agel   : truncation age
#   offset : 1 = deaths at age x matched with causes at age x (correct);
#            2 = alignment used in the original submission (causes at age x+1)
run_lyl <- function(mx, sex, W, agel = AGEL, offset = 1) {
  LT1 <- LifeTableMx(mx, sex)
  LT  <- LT1[(0:agel) + 1, ]
  WW  <- W[(0:agel) + offset, , drop = FALSE]
  L   <- LostYears2(LT, WW)
  colnames(L) <- colnames(W)
  # truncated life expectancy computed directly from the life table
  N  <- nrow(LT)
  lx <- as.numeric(LT$lx) / 100000
  dx <- c(lx[-N] - lx[-1], lx[N])
  Lx <- lx[-1] + as.numeric(LT$ax)[-N] * dx[-N]
  list(lyl_age = L, lyl = colSums(L), e_trunc = sum(Lx) / lx[1], LT = LT1)
}
