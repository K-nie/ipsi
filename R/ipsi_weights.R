#' Derive integrated trait weights
#'
#' Computes weights for secondary traits by averaging two normalized sources of
#' information: the absolute standardized direct effects of each trait on the
#' target trait, from path coefficient analysis, and each trait's contribution
#' to the first principal component of the secondary traits.
#'
#' Path analysis weights traits by how directly they act on the target.
#' Principal component analysis weights them by the independent variation they
#' carry. The two disagree, and averaging retains both. The target trait is
#' excluded from the principal component analysis.
#'
#' @param data A data frame of genotype values, typically BLUPs. One row per
#'   genotype.
#' @param traits Character vector naming the secondary trait columns.
#' @param target Length-one character naming the target trait column, for
#'   example grain yield.
#'
#' @return An object of class \code{ipsi_weights}: a data frame with one row per
#'   trait giving the standardized direct effect, the normalized path weight,
#'   the first principal component contribution, and the integrated weight.
#'   Integrated weights sum to one. Attributes carry the regression R squared,
#'   the residual effect, and the proportion of variance explained by PC1.
#'
#' @examples
#' \dontrun{
#' w <- ipsi_weights(hs_blups,
#'                   traits = c("ASI", "PA", "EPP", "EASP", "LD", "LF", "TB"),
#'                   target = "GY")
#' w
#' }
#' @export
ipsi_weights <- function(data, traits, target) {

  stopifnot(is.data.frame(data), length(target) == 1L)
  miss <- setdiff(c(traits, target), names(data))
  if (length(miss))
    stop("columns not found in data: ", paste(miss, collapse = ", "))
  if (target %in% traits)
    stop("`target` must not also appear in `traits`")
  if (length(traits) < 2L)
    stop("at least two secondary traits are required")

  d <- data[, c(traits, target), drop = FALSE]
  if (anyNA(d))
    stop("missing values in `traits` or `target`; impute or drop them first")
  if (nrow(d) < 3 * length(traits))
    warning("fewer than three genotypes per trait; path coefficients may be unstable")

  z <- as.data.frame(scale(d))

  ## ---- path coefficients: standardized partial regression -----------------
  fml <- stats::as.formula(paste(target, "~", paste(traits, collapse = " + ")))
  fit <- stats::lm(fml, data = z)
  direct <- stats::coef(fit)[traits]
  r2 <- summary(fit)$r.squared

  w_path <- abs(direct) / sum(abs(direct))

  ## ---- PC1 contributions: target excluded ---------------------------------
  pca <- stats::prcomp(z[, traits, drop = FALSE], center = FALSE, scale. = FALSE)
  load1 <- pca$rotation[, 1]
  w_pc1 <- load1^2 / sum(load1^2)          # sign of the eigenvector is irrelevant
  var1 <- (pca$sdev[1]^2) / sum(pca$sdev^2)

  ## ---- integrate ----------------------------------------------------------
  w <- 0.5 * (w_path + w_pc1[traits])

  out <- data.frame(
    trait       = traits,
    direct      = as.numeric(direct),
    path_weight = as.numeric(w_path),
    pc1_contrib = as.numeric(w_pc1[traits]),
    weight      = as.numeric(w),
    row.names   = NULL,
    stringsAsFactors = FALSE)
  out <- out[order(-out$weight), ]
  rownames(out) <- NULL

  structure(out,
            class    = c("ipsi_weights", "data.frame"),
            r2       = r2,
            residual = sqrt(1 - r2),
            pc1_var  = var1,
            model    = fit,
            target   = target)
}


#' @export
print.ipsi_weights <- function(x, ...) {
  cat("Integrated trait weights (target: ", attr(x, "target"), ")\n", sep = "")
  cat(strrep("-", 58), "\n", sep = "")
  print(format(as.data.frame(unclass(x))[, c("trait", "direct", "path_weight",
                                             "pc1_contrib", "weight")],
               digits = 3), row.names = FALSE)
  cat(strrep("-", 58), "\n", sep = "")
  cat(sprintf("regression R2 = %.3f   residual effect = %.3f   PC1 variance = %.1f%%\n",
              attr(x, "r2"), attr(x, "residual"), 100 * attr(x, "pc1_var")))
  invisible(x)
}
