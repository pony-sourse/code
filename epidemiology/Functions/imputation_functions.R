# UKB scalar Rubin inference (archived main models).
pool_scalar_rubin <- function(estimates, standard_errors, conf_level = 0.95) {

  valid <- (
    is.finite(estimates) &
      is.finite(standard_errors) &
      standard_errors >= 0
  )

  q <- estimates[valid]
  se <- standard_errors[valid]

  m <- length(q)

  if (m == 0) {
    return(
      data.frame(
        Estimate = NA_real_,
        SE = NA_real_,
        Lower = NA_real_,
        Upper = NA_real_,
        P_value = NA_real_,
        DF = NA_real_,
        M_used = 0
      )
    )
  }

  q_bar <- mean(q)
  u_bar <- mean(se^2)

  if (m == 1) {
    total_variance <- u_bar
    df <- Inf
  } else {
    between_variance <- stats::var(q)
    total_variance <- u_bar + (1 + 1 / m) * between_variance

    if (
      !is.finite(between_variance) ||
        between_variance <= .Machine$double.eps
    ) {
      df <- Inf
    } else {
      relative_increase <- (
        (1 + 1 / m) * between_variance / u_bar
      )

      if (!is.finite(relative_increase) || relative_increase <= 0) {
        df <- Inf
      } else {
        df <- (m - 1) * (1 + 1 / relative_increase)^2
      }
    }
  }

  pooled_se <- sqrt(total_variance)
  alpha <- 1 - conf_level

  critical_value <- if (is.finite(df)) {
    qt(1 - alpha / 2, df = df)
  } else {
    qnorm(1 - alpha / 2)
  }

  test_statistic <- q_bar / pooled_se

  p_value <- if (is.finite(df)) {
    2 * pt(-abs(test_statistic), df = df)
  } else {
    2 * pnorm(-abs(test_statistic))
  }

  data.frame(
    Estimate = q_bar,
    SE = pooled_se,
    Lower = q_bar - critical_value * pooled_se,
    Upper = q_bar + critical_value * pooled_se,
    P_value = p_value,
    DF = df,
    M_used = m
  )
}

#

pool_survey_log_or <- function(beta, variance, df) {
  r <- mice::pool.scalar(beta,variance,n=min(df)+1L,k=1L)
  se <- sqrt(r$t); half <- qt(.975,r$df)*se
  list(Beta=r$qbar,SE=se,DF=r$df,OR=exp(r$qbar),L=exp(r$qbar-half),U=exp(r$qbar+half),
       P=2*pt(-abs(r$qbar/se),r$df),Imputations=r$m)
}
