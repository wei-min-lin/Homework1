library(methods)

#' Check whether x is a finite numeric scalar.
#' @param x Object to check.
#' @return Logical value.
scalar <- function(x) {
  is.numeric(x) && !is.complex(x) &&
    length(x) == 1 && is.finite(x)
}

#' Validate a Wald interval.
#' @param object A waldCI object.
#' @return TRUE or an error message.
validate_ci <- function(object) {
  if (!scalar(object@lower) || !scalar(object@upper) ||
      !scalar(object@confidence)) {
    return("Bounds and level must be finite numeric scalars.")
  }
  if (object@lower > object@upper) {
    return("Lower bound exceeds upper bound.")
  }
  if (object@confidence <= 0 || object@confidence >= 1) {
    return("Level must be in (0, 1).")
  }
  TRUE
}

setClass(
  "waldCI",
  slots = c(lower = "numeric", upper = "numeric", confidence = "numeric"),
  validity = validate_ci
)

#' Construct a Wald interval.
#' @param level Confidence level in (0, 1).
#' @param mean,sterr Mean and nonnegative standard error.
#' @param lb,ub Lower and upper bounds.
#' @return A validated waldCI object.
make_ci <- function(level, mean = NULL, sterr = NULL,
                    lb = NULL, ub = NULL) {
  moments <- !is.null(mean) || !is.null(sterr)
  bounds <- !is.null(lb) || !is.null(ub)

  if (moments == bounds) {
    stop("Supply either mean/sterr or lb/ub.")
  }
  if (!scalar(level) || level <= 0 || level >= 1) {
    stop("Level must be in (0, 1).")
  }
  if (moments) {
    if (!scalar(mean) || !scalar(sterr) || sterr < 0) {
      stop("Invalid mean or standard error.")
    }
    z <- qnorm((1 - level) / 2, lower.tail = FALSE)
    lb <- mean - z * sterr
    ub <- mean + z * sterr
  }
  if (!scalar(lb) || !scalar(ub)) {
    stop("Supply two finite numeric bounds.")
  }
  new("waldCI", lower = lb, upper = ub, confidence = level)
}

#' Access interval components.
#' @param x A waldCI object.
#' @param ... Unused arguments.
#' @return A numeric scalar.
setGeneric("lb", function(x) standardGeneric("lb"))
setGeneric("ub", function(x) standardGeneric("ub"))
setGeneric("sterr", function(x) standardGeneric("sterr"))
setGeneric("level", function(x) standardGeneric("level"))
setGeneric("mean")

setMethod("lb", "waldCI", function(x) x@lower)
setMethod("ub", "waldCI", function(x) x@upper)
setMethod("level", "waldCI", function(x) x@confidence)
setMethod("mean", "waldCI", function(x, ...) lb(x) / 2 + ub(x) / 2)
setMethod("sterr", "waldCI", function(x) {
  (ub(x) / 2 - lb(x) / 2) /
    qnorm((1 - level(x)) / 2, lower.tail = FALSE)
})

#' Display a confidence interval.
#' @param object A waldCI object.
#' @return NULL invisibly.
setMethod("show", "waldCI", function(object) {
  cat(sprintf(
    "%.1f%% CI: [%.4f, %.4f]; mean = %.4f; SE = %.4f\n",
    100 * level(object), lb(object), ub(object),
    mean(object), sterr(object)
  ))
})

#' Replace an interval component and validate the result.
#' @param x A waldCI object.
#' @param value Replacement value.
#' @return A validated waldCI object.
setGeneric("lb<-", function(x, value) standardGeneric("lb<-"))
setGeneric("ub<-", function(x, value) standardGeneric("ub<-"))
setGeneric("mean<-", function(x, value) standardGeneric("mean<-"))
setGeneric("sterr<-", function(x, value) standardGeneric("sterr<-"))
setGeneric("level<-", function(x, value) standardGeneric("level<-"))

# Bound setters preserve the other bound and level.
setReplaceMethod("lb", "waldCI", function(x, value) {
  make_ci(level(x), lb = value, ub = ub(x))
})
setReplaceMethod("ub", "waldCI", function(x, value) {
  make_ci(level(x), lb = lb(x), ub = value)
})

# Other setters preserve the two unchanged mean/SE/level quantities.
setReplaceMethod("mean", "waldCI", function(x, value) {
  make_ci(level(x), mean = value, sterr = sterr(x))
})
setReplaceMethod("sterr", "waldCI", function(x, value) {
  make_ci(level(x), mean = mean(x), sterr = value)
})
setReplaceMethod("level", "waldCI", function(x, value) {
  make_ci(value, mean = mean(x), sterr = sterr(x))
})

#' Check membership in a closed interval.
#' @param x A waldCI object.
#' @param value Numeric value to check.
#' @return Logical membership indicator.
setGeneric("contains", function(x, value) standardGeneric("contains"))
setMethod("contains", "waldCI", function(x, value) {
  value >= lb(x) & value <= ub(x)
})

#' Check whether two closed intervals overlap.
#' @param x,y Two waldCI objects.
#' @return A logical value.
setGeneric("overlap", function(x, y) standardGeneric("overlap"))
setMethod("overlap", c("waldCI", "waldCI"), function(x, y) {
  lb(x) <= ub(y) && lb(y) <= ub(x)
})

#' Return the interval endpoints.
#' @param x A waldCI object.
#' @param ... Unused arguments.
#' @return Numeric vector c(lb, ub).
setGeneric("as.numeric")
setMethod("as.numeric", "waldCI", function(x, ...) c(lb(x), ub(x)))

#' Transform an interval using a monotonic function.
#' @param x A waldCI object.
#' @param fun A function returning a finite numeric scalar.
#' @return An interval with ordered transformed endpoints.
#' @details The grid check cannot prove monotonicity between sampled points.
#' The returned mean is the transformed endpoints' midpoint.
setGeneric("transformCI", function(x, fun) standardGeneric("transformCI"))
setMethod("transformCI", c("waldCI", "function"), function(x, fun) {
  warning("Only monotonic functions make sense; the grid check is not a proof.")
  values <- vapply(seq(lb(x), ub(x), length.out = 1001), fun, numeric(1))

  if (any(!is.finite(values))) {
    stop("Transformed values must be finite.")
  }
  if (!all(diff(values) >= 0) && !all(diff(values) <= 0)) {
    stop("The function is not monotonic on the sampled interval.")
  }

  ends <- values[c(1, length(values))]
  make_ci(level(x), lb = min(ends), ub = max(ends))
})
