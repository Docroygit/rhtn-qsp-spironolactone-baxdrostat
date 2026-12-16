# H1 compatibility harness, 21 October 2026.
# Source model by K. Melissa Hallow, fixed author commit 4631cef70955f3d290c6b3b6dd6c20fedbad9155.
# GPLv3: see sources/brick_h1/author_text_snapshot/license.txt. No warranty.
# Only constants ordering and numerical/runtime interfaces are changed here.
build_source <- function(src, out) {
  text <- readLines(file.path(src,'calcNomParams_human.R'),warn=FALSE)
  first <- grep('^#Constants and Unit conversions',text)
  last <- grep('^#Scaling parameters',text)-1L
  stopifnot(length(first)==1L,length(last)==1L)
  reordered <- c(text[1],text[first:last],text[2:(first-1)],text[(last+1):length(text)])
  writeLines(c('# H1 modified compatibility copy: existing constants moved before first use; all values retained.',reordered),file.path(out,'calcNomParams_constants_first.R'))
  e <- new.env(parent=baseenv()); eval(parse(text=reordered),e)
  theta <- unlist(e$calcNomParams(),use.names=TRUE)
  model_env <- new.env(parent=baseenv()); old <- getwd(); setwd(out)
  on.exit(setwd(old),add=TRUE)
  sys.source(file.path(src,'modelfile.R'),model_env)
  ode <- model_env$ode
  matches <- regmatches(ode,gregexpr('d/dt\\(([A-Za-z0-9_]+)\\)',ode))[[1]]
  states <- sub('d/dt\\((.*)\\)','\\1',matches)
  stopifnot(length(states)==length(unique(states)))
  # Evaluate only the literal runner's initial-condition assignment, using its
  # original values. Keep its unused cumulative initial entries in the record.
  runner <- parse(file=file.path(src,'runModel.R'))
  ie <- new.env(parent=baseenv()); ie$theta <- as.list(theta)
  init_expr <- Filter(function(x)is.call(x)&&is.symbol(x[[1]])&&as.character(x[[1]])%in%c('<-','=')&&is.symbol(x[[2]])&&as.character(x[[2]])=='inits',as.list(runner))
  stopifnot(length(init_expr)==2L) # second is assignment after first equilibration
  eval(init_expr[[1]],ie)
  initial_all <- unlist(ie$inits,use.names=TRUE)
  # R's named inner c()/list entries append the parameter name. The original
  # runner explicitly used positional matching; map its 22 source-state entries in
  # source ODE order and retain/report all original names and unused counters.
  stopifnot(length(initial_all)==length(states)+3L)
  y <- setNames(as.numeric(initial_all[seq_along(states)]),states)
  translated <- gsub('d/dt\\(([A-Za-z0-9_]+)\\)',"h1_deriv['\\1']",ode)
  expr <- parse(text=translated)
  writeLines(translated,file.path(out,'mechanical_R_rhs.txt'))
  check <- function(state,p) {
    frame <- list2env(c(as.list(p),as.list(state)),parent=baseenv())
    frame$h1_deriv <- setNames(rep(0,length(states)),states)
    eval(expr,frame)
    list(deriv=frame$h1_deriv,values=as.list(frame))
  }
  list(theta=theta,ode=ode,states=states,initial=y,initial_all=initial_all,
       excluded_initial=tail(initial_all,3),check=check,expr=expr)
}
