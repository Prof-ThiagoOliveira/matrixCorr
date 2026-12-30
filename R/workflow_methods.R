#' Estimators available to workflow specifications
#'
#' Lists the estimator identifiers that [method_spec()] and [method_set()]
#' accept, with the function each one calls and its role in a workflow.
#'
#' @return A data frame with one row per identifier and columns `id`, `fun`,
#'   `domain`, `role`, `estimand` and `independent_ci`.
#' @seealso [method_spec()], [method_set()], [fit_methods()]
#' @examples
#' available <- workflow_methods()
#' head(available)
#'
#' # Which estimators describe agreement?
#' subset(available, role == "agreement", select = c(id, fun, estimand))
#'
#' @author Thiago de Paula Oliveira
#' @export
workflow_methods <- function() {
  registry <- .mc_workflow_registry()
  data.frame(
    id = vapply(registry, `[[`, character(1), "id"),
    fun = vapply(registry, `[[`, character(1), "fun"),
    domain = vapply(registry, `[[`, character(1), "domain"),
    role = vapply(registry, `[[`, character(1), "role"),
    estimand = vapply(registry, `[[`, character(1), "estimand"),
    independent_ci = vapply(registry, `[[`, character(1), "independent_ci"),
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}
