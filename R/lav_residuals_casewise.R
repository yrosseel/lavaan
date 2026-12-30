# casewise residuals

lav_residuals_casewise <- function(object, labels = labels) {

  # check object
  object <- lav_object_check_version(object)

  # check if we have full data
  if (object@Data@data.type != "full") {
    lav_msg_stop(gettext("casewise residuals not available if sample statistics
                         were used for fitting the model"))
  }
  # check if we have categorical data
  if (object@Model@categorical) {
    lav_msg_stop(gettext(
      "casewise residuals not available if data is categorical"))
  }

  g_1 <- object@Data@ngroups

  # observed minus predicted values; if conditional.x = TRUE, the exogenous
  # covariates are not included
  res <- lav_predict_yhat(object, resid_flag = TRUE)
  # Note: if M has already class lavaan.matrix, print goes crazy
  # with Error: C stack usage is too close to the limit
  out_1 <- lapply(seq_len(g_1), function(g) {
    out <- res[[g]]
    if (labels) {
      colnames(out) <- lav_predict_yhat_names(
        lavdata = object@Data, lavpta = object@pta, g = g, nvar = ncol(out)
      )
    }
    class(out) <- c("lavaan.matrix", "matrix")
    out
  })

  if (g_1 == 1) {
    out_1 <- out_1[[1]]
  } else {
    names(out_1) <- unlist(object@Data@group.label)
  }

  out_1
}
