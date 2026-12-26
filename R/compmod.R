
#### INTERNAL FUNCTION(S)


###complete models
### add derivatives, residual sum of square function ...

clean_model_fun <- function(fun, env = baseenv()) {
  environment(fun) <- env
  utils::removeSource(fun)
}

compmod <- function(model){

  #get the model expression
  mod.exp <- model$exp

  #intern variables (not parameters)
  modChars <- c(" ","+","-","*","/","^","(",")","l","o","g","s","i","n",
                "e","x","p","A","1")

  #extracting characaters from the equation
  chars <- unlist(strsplit(as.character(mod.exp),split=""))

  #parameters extraction
  model$parNames <- unique(chars[!is.element(chars,modChars)])
  names(model$parNames) <- seq_along(model$parNames)

  #1st & 2nd derivatives
  model$d1.exp <- stats::D(mod.exp,"A")
  model$d2.exp <- stats::D(model$d1.exp,"A")

  ##########################################################################
  ######### creating functions
  model$mod.fun <- create_fun_mod(model$exp, model$parNames)
  # first derivative function
  model$d1.fun <- create_fun_mod(model$d1.exp, model$parNames)
  # second derivative function
  model$d2.fun <- create_fun_mod(model$d2.exp, model$parNames)

  # rss function
  #you'd use opt=FALSE if you were actually providing this function with your own
  #estimates that you thus wouldn't want transformed before calculating rss. Is a
  #legacy option and not used at all now.
  rss_env <- new.env(parent = asNamespace("sars"))
  rss_env$model <- list(parLim = model$parLim, mod.fun = model$mod.fun)
  rss_fun <- function(par, data, parLim = model$parLim, opt = TRUE){
    #cat(".....",opt,"\n")
    #cat("bef trans : ",par,"\n")
    if (opt) par <- backLink(par,parLim)
    #cat("aft trans : ",par,"\n")
    S <- data$S
    A <- data$A
    res <- sum((S - model$mod.fun(A,par))^2)
    #cat("RSS : ",res,"\n")
    res
  }#eo rss.fun
  model$rss.fun <- clean_model_fun(rss_fun, rss_env)

  if (is.function(model$asymp)) {
    model$asymp <- clean_model_fun(model$asymp, baseenv())
  }
  if (is.function(model$custStart)) {
    model$custStart <- clean_model_fun(model$custStart, asNamespace("sars"))
  }
  if (is.function(model$init)) {
    init_env <- new.env(parent = asNamespace("sars"))
    init_env$model <- list(parNames = model$parNames)
    model$init <- clean_model_fun(model$init, init_env)
  }
  if (inherits(model$mod, "formula")) {
    environment(model$mod) <- baseenv()
  }

  #cat("# model constructed ...\n")
  #------------> here end the "model constructor"

  invisible(model)
}

create_fun_mod <- function(expr, nam) {
  env <- new.env(parent = baseenv())
  env$expr <- expr
  env$nam <- nam
  fun <- function(A, par) {
    for (i in seq_along(par)) assign(nam[i], par[i])
    eval(expr)
  }
  clean_model_fun(fun, env)
}




