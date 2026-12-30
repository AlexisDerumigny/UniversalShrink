#' @param m_max,epsilon,criterion Parameters used for the data-driven
#' selection of the order `m`, i.e. only when `m = "auto"`.
#' The estimated loss of the estimators of orders `0, 1, ..., m_max` is
#' computed in one pass by a recursion, and the order is chosen according to
#' `criterion`.
#' 
#' `m_max` is the maximum order considered (default: 5). 
#' 
#' The default `criterion = "relative_loss_decrease"` selects the order `m`
#' such that going from `m` to `m + 1` is the first step for which the
#' relative improvement of the estimated loss is smaller than `epsilon`
#' (default: 0.01).
#' Alternatively, `criterion` can be a function `function(path, ...)`
#' taking the path computed by the package, a list containing in particular
#' the vectors `m`, `loss_hat` and `rel_gain`, and returning the selected order
#' (or `NA` if no order is selected).
#' 
#' If no order meets the criterion, `m_max` is used, with a warning
#' of class `MaxOrderReached_Warning`. If the recursion becomes numerically
#' unstable before `m_max`, only the orders before the instability are 
#' considered, with a warning of class `NumericalInstability_Warning`.
