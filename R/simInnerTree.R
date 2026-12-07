#' sim.inner.tree
#'
#' Simulate the coalescence of Pathogen lineages within Hosts, and resolve
#' superinfection events that may involve sampled lineages.
#'
#' @param outer:  R6 object of class `OuterTree`
#'
#' @return R6 object of class `InnerTree`
#' @export
sim.inner.tree <- function(outer) {
  if ( !is.R6(outer) | !is.element("OuterTree", class(outer)) ) {
    stop("Input argument must be an R6 object of class `OuterTree`")
  }

  inner <- InnerTree$new(outer)
  mod <- inner$get.model()
  active <- inner$get.active()
  inactive <- inner$get.inactive()

  env <- new.env()  # to instantiate bottleneck/coalescence expressions
  eval(parse(text="require(stats)"), envir=env)

  # how long the index case was infected before its first transmission
  index.wait <- .draw.index.infection(mod)

  # iterate through events in outer tree in reverse time (most recent first)
  events <- outer$get.log()
  events$time <- as.numeric(events$time)
  events <- events[order(events$time, decreasing=TRUE), ]

  time.delta <- -diff(events$time)  # time to next event
  row <- 1
  p.index <- 1  # uniquely label Pathogens

  while (row <= nrow(events)) {
    e <- events[row, ]
    t.delta <-  ifelse(row==1, NA, time.delta[row-1])

    # check if coalescence occurs before next event
    if (row > 1 & inner$n.active() > 0) {
      wait.time <- .rcoal(active, mod, env)
      if ( !all(is.na(wait.time)) ) {
        if ( wait.time$dt < t.delta ) {
          t.delta <- t.delta - wait.time$dt
          .do.coalescent(wait.time$host, inner, e$time + t.delta, envir=env)
          next
        }
      }
    }

    # otherwise no coalescence, handle the event
    if (e$event == "migration") {
      if ( inner$has.target(e$to.comp) ) {
        # this is a sampling event, add a new Pathogen
        .do.sampling(e, inner)
      } else {
        # record the migration event for any Pathogens carried by the Host
        .migrate.pathogens(e, inner)
      }
    } else if (e$event == "transmission") {
      .do.infection(e, inner, envir=env)
    }

    row <- row + 1  # go to next event
  }

  count <- active$count.type()
  if (count > 1) {
    warning("Multiple (", count, ") hosts remain in active HostSet at end of ",
            "simulation.")
  } else if (count == 0) {
    warning("Empty active HostSet at end of simulation!")

  } else {
    # finish coalescence in last host
    root <- active$get.hosts()[[1]]
    # The index host's infection time is unknown; draw it from its own
    # transmission hazard (see .draw.index.infection).  Lineages coalesce
    # normally in the interval before the last event, and whatever remains
    # meets at the index infection, which is itself a bottleneck.
    t.inf    <- e$time - index.wait
    cur.time <- e$time
    while (root$count.pathogens() > 1) {
      wait <- .rcoal(active, mod, envir = env)
      if (all(is.na(wait)) || cur.time - wait$dt < t.inf) break
      cur.time <- cur.time - wait$dt
      .do.coalescent(root$get.name(), inner, cur.time)
    }
    while (root$count.pathogens() > 1) {
      .do.coalescent(root$get.name(), inner, t.inf)
    }
  }

  return(inner)
}


#' Draw waiting time to next coalescent event using the Gillespie direct method.
#' @param active:  R6 object of class `HostSet`
#' @param mod:  R6 object of class `Model`
#' @param envir:  environment for rate evaluation
#' @return list(dt, host) or NA if no coalescence possible
#' @keywords internal
#' @noRd
.rcoal <- function(active, mod, envir=baseenv()) {
  hosts <- active$get.hosts()
  rates <- sapply(hosts, function(h) {
    k <- h$count.pathogens()
    if (k < 2) return(0)
    comp <- h$get.compartment()
    expr <- mod$get.coalescent.rate(comp)
    rate <- eval(parse(text=expr), envir=envir)
    if (rate == 0) return(0)
    choose(k, 2) * rate
  })
  names(rates) <- active$get.names()

  total.rate <- sum(rates)
  if (total.rate == 0) return(NA)

  dt     <- rexp(1, total.rate)
  u      <- runif(1) * total.rate
  chosen <- which(cumsum(rates) >= u)[1]

  return(list(dt=dt, host=names(rates)[chosen]))
}


#' @param e:  row from event log
#' @param inner:  R6 object of class `InnerTree`
#' @keywords internal
#' @noRd
.do.sampling <- function(e, inner) {
  # transfer Host from sampled to active HostSets
  sampled <- inner$get.sampled()
  host <- sampled$get.host.by.name(e$from.host, remove=TRUE)
  active <- inner$get.active()
  active$add.host(host)

  # create a Pathogen and link to sampled Host
  path <- inner$new.pathogen(e$time)
  host$add.pathogen(path)

  event <- list(
    time=e$time, event='sampling',
    from.comp=e$from.comp, to.comp=e$to.comp,
    from.host=host$get.name(), to.host=NA,
    pathogen1=path$get.name(), pathogen2=NA
  )
  inner$add.event(event)
}


#' .do.infection
#'
#' Transfer Pathogen from one Host to another.  If this is the first infection
#' of the recipient Host, and it carries multiple Pathogens, then do a
#' bottleneck.  If it is a subsequent infection (superinfection), one of the
#' Pathogens is transferred with probability equal to the coalescence rate.
#'
#' We assume that superinfection samples [b.size] Pathogens from
#' a population of [p.size] at random without replacement.  [count] of
#' these are actively tracked lineages, so 0, 1, ..., [bsize] of them
#' may be transferred to the super-infecting source Host.  It is possible
#' that all active lineages are transferred at this event, leaving none
#' for the first transmission to this Host, in which case the Host is
#' deactivated.
#'
#' @param e:  row from outer event log
#' @param inner:  R6 object of class `InnerTree`
#' @param host.profiles:  optional named list from
#'   .compute.recomb.free.hosts (simARG.R), keyed by host name. When the
#'   recipient's entry has a non-NULL bottleneck.size, that precomputed
#'   value is reused for the first-infection bottleneck below instead of
#'   re-evaluating the (possibly random) bottleneck-size expression a
#'   second time.
#' @return R6 object of class `Host` if it is empty (no more Pathogens)
#'
#' @keywords internal
#' @noRd
.do.infection <- function(e, inner, envir=baseenv(), host.profiles=NULL) {
  active <- inner$get.active()
  inactive <- inner$get.inactive()

  suppressWarnings(
    recipient <- active$get.host.by.name(e$to.host)
  )
  if (is.null(recipient)) {
    # host was de-activated when last Pathogen was moved out by superinfection
    return(FALSE)
  }

  # source may or may not be an active Host
  source.is.active <- TRUE
  suppressWarnings({
    source <- active$get.host.by.name(e$from.host)
    if (is.null(source)) {
      source <- inactive$get.host.by.name(e$from.host, remove=TRUE)
      source.is.active <- FALSE
    }
  })

  # prepare log entry
  event <- list(
    time=e$time, event='transmission',
    from.comp=e$src.comp, to.comp=e$to.comp,
    from.host=e$from.host, to.host=e$to.host,
    pathogen1=NA, pathogen2=NA
  )

  is.infected <- inner$get.model()$get.infected()

  if (is.infected[[e$from.comp]]) {
    # superinfection
    count <- recipient$count.pathogens()

    # determine bottleneck and population sizes
    expr <- inner$get.model()$get.bottleneck.size(e$to.comp)
    b.size <- eval(parse(text=expr), envir=envir)
    expr <- inner$get.model()$get.pop.size(e$to.comp)
    p.size <- eval(parse(text=expr), envir=envir)

    if (count > p.size) {
      # count (n.active.lineages) is tracked ancestral segment/lineage
      # objects, not necessarily distinct physical genomes -- once
      # recombination is active, lineage count can legitimately exceed
      # the population's census size, and the correct relationship
      # between the two is not yet resolved (see issue tracker: rhyper()
      # here implicitly assumes count occupies count distinct slots
      # among p.size exchangeable individuals, which breaks once one
      # genome can carry several ancestral segments). Fail loudly with
      # a clear diagnostic rather than silently capping or crashing on
      # an opaque NA, until the bottleneck/occupancy model is revisited.
      stop(sprintf(
        "Tracked lineage count (%d) exceeds pathogen population size (%d) ",
        count, p.size),
        "in host ", recipient$get.name(), " at time ", e$time, ". ",
        "This means more ancestral lineages/segments are being tracked ",
        "than the model's nominal population size anticipates (likely ",
        "from recombination). The bottleneck sampling here assumes ",
        "count occupies count distinct slots among p.size individuals, ",
        "which is not valid once lineage count and physical individual ",
        "count can diverge -- needs a proper occupancy/carrier model, ",
        "not a silent cap.")
    }
    n.transfer <- rhyper(1, count, p.size-count, b.size)
    if (n.transfer > 0) {
      for (i in 1:n.transfer) {
        path <- recipient$remove.pathogen(1)
        if (!is.na(path$get.slot.id()) && recipient$is.pool.initialized()) {
          recipient$deactivate.slot(path$get.slot.id())
        }
        path$set.slot.id(NA)
        source$add.pathogen(path)
        event$pathogen1 <- path$get.name()
        inner$add.event(event)
      }
      if (!source.is.active) { active$add.host(source) }

    } else {
      # no Pathogens transferred: only restore to inactive HostSet if
      # source was pulled from inactive in the first place -- if it was
      # already active (e.g. still infecting others), it must stay active
      if (!source.is.active) { inactive$add.host(source) }
    }

  } else {
    # first infection

    if (recipient$count.pathogens() > 1) {
      # bottleneck remaining Pathogen lineages -- reuse the bottleneck
      # size precomputed by .compute.recomb.free.hosts (skip.recomb.free)
      # when available, rather than re-evaluating the (possibly random)
      # bottleneck-size expression a second time, which would consume an
      # extra RNG draw and could give an inconsistent value.
      preset <- NULL
      if (!is.null(host.profiles)) {
        preset <- host.profiles[[e$to.host]]$bottleneck.size
      }
      .do.coalescent(recipient$get.name(), inner, e$time, bottleneck=TRUE,
                     envir=envir, preset.bottleneck.size=preset)
    }

    # move remaining Pathogens from recipient to source
    count <- recipient$count.pathogens()
    if (count > 0) {
      for (i in 1:count) {
        path <- recipient$remove.pathogen(1)
        # backward in time, this pathogen's old slot in recipient
        # must be freed -- otherwise repeated superinfection transfers
        # leave the pool bookkeeping stale (slots marked active forever
        # even though their occupant left), eventually starving future
        # recombination events of any slot that correctly registers as
        # free. Reset the pathogen's own slot.id too, since slot ids are
        # host-local -- it gets a fresh one lazily if/when it's ever
        # involved in a recombination event in its NEW host.
        if (!is.na(path$get.slot.id()) && recipient$is.pool.initialized()) {
          recipient$deactivate.slot(path$get.slot.id())
        }
        path$set.slot.id(NA)
        source$add.pathogen(path)
        event$pathogen1 <- path$get.name()  # copy-on-modify
        inner$add.event(event)
      }
    }

    if (!source.is.active) { active$add.host(source) }
  }

  # deactivate if Host is empty
  if (recipient$count.pathogens() == 0) {
    host <- active$remove.host(recipient)
    inactive$add.host(host)
  }

  return(TRUE)
}


#' Propagate an outer tree migration event to every Pathogen carried by
#' the affected Host, updating the inner event log.
#'
#' @param e:  row from outer event log
#' @param inner:  R6 object of class `InnerTree`
#' @keywords internal
#' @noRd
.migrate.pathogens <- function(e, inner) {
  active <- inner$get.active()
  host <- active$get.host.by.name(e$from.host)
  for (path in host$get.pathogens()) {
    event <- list(
      time=e$time, event='migration',
      from.comp=e$from.comp, to.comp=e$to.comp,
      from.host=host$get.name(), to.host=NA,
      pathogen1=path$get.name(), pathogen2=NA
    )
    inner$add.event(event)
  }
}


#' Merge two Pathogen lineages in a Host into a single ancestor (one binary
#' coalescent event), updating the lineage pool and the inner event log.
#' p1 and p2 must already have been removed from the Host.
#'
#' @param host:  R6 object of class `Host`
#' @param inner:  R6 object of class `InnerTree`
#' @param time:  numeric, time of the event
#' @param p1,p2:  R6 objects of class `Pathogen`
#' @param add:  bool, if TRUE then add the ancestor to the Host
#' @return the ancestor Pathogen
#'
#' @keywords internal
#' @noRd
.coalesce.pair <- function(host, inner, time, p1, p2, add=TRUE) {
  comp <- host$get.compartment()
  p1$set.start.time(time)
  p2$set.start.time(time)

  anc <- inner$new.pathogen(time)  # sets end.time

  # reconcile the lineage pool: the ancestor represents the same
  # physical individual as whichever of p1/p2 already occupied a pool
  # slot (from a prior recombination event). If both occupied slots,
  # keep one for the ancestor and free the other -- two active
  # lineages coalescing means one fewer active individual going
  # forward. If neither occupied a slot, this coalescence never
  # touched the pool, so the ancestor stays unassigned too.
  p1.slot <- p1$get.slot.id()
  p2.slot <- p2$get.slot.id()
  if (!is.na(p1.slot)) {
    anc$set.slot.id(p1.slot)
    host$activate.slot(p1.slot, anc)
    if (!is.na(p2.slot) && p2.slot != p1.slot) {
      host$deactivate.slot(p2.slot)
    }
  } else if (!is.na(p2.slot)) {
    anc$set.slot.id(p2.slot)
    host$activate.slot(p2.slot, anc)
  }

  if (add) host$add.pathogen(anc)

  # assign ancestral/descendant relations
  anc$add.child(p1)
  anc$add.child(p2)
  p1$set.parent(anc)
  p2$set.parent(anc)

  # update inner log
  event <- list(
    time=time, event='coalescent', from.comp=comp, to.comp=NA,
    from.host=host$get.name(), to.host=NA,
    pathogen1=anc$get.name(), pathogen2=p1$get.name()
  )
  inner$add.event(event)
  event$pathogen2 <- p2$get.name()
  inner$add.event(event)

  anc
}


#' Transmission bottleneck of two or more with several active lineages.
#'
#' Going backwards in time, each active lineage in the recipient picks, at
#' random, which of the [size] transmitted lineages it descends from
#' (issue 185).  Lineages that pick the same transmitted lineage are merged
#' into one ancestor; transmitted lineages that no active lineage picks are
#' not ancestral to anything tracked and are ignored.  Every active lineage
#' therefore has an ancestor.  A bottleneck of one is handled by the
#' pairwise loop in .do.coalescent instead.
#'
#' @param host:  R6 object of class `Host`
#' @param inner:  R6 object of class `InnerTree`
#' @param time:  numeric, time of the transmission
#' @param size:  numeric, bottleneck size (2 or more)
#'
#' @keywords internal
#' @noRd
.do.bottleneck <- function(host, inner, time, size) {
  k <- host$count.pathogens()
  if (k < 2) return(invisible(NULL))

  # take every active lineage out of the Host
  paths <- vector("list", k)
  for (i in seq_len(k)) paths[[i]] <- host$remove.pathogen(1)

  # each active lineage picks which transmitted lineage it descends from
  pick <- sample.int(size, k, replace=TRUE)

  for (g in unique(pick)) {
    grp <- paths[pick == g]
    while (length(grp) > 1) {
      i <- sample.int(length(grp), 2)
      anc <- .coalesce.pair(host, inner, time, grp[[i[1]]], grp[[i[2]]],
                            add=FALSE)
      grp <- c(grp[-i], list(anc))
    }
    host$add.pathogen(grp[[1]])
  }
  invisible(NULL)
}


#' .do.coalescent
#'
#' A coalescent event is the merging of two Pathogen lineages to their
#' common ancestor.  To facilitate subsequent steps, both Pathogens are
#' replaced by a new Pathogen representing their ancestor.  This function is
#' also used to handle transmission bottlenecks, which are associated with
#' the first event for the recipient Host.
#'
#' @param host.name:  character, name of Host for coalescence
#' @param inner:  R6 object of class `InnerTree`
#' @param time:  numeric, time of event in simulation time, to update
#'               Pathogen start.time or end.time
#' @param bottleneck:  bool, if TRUE then determine bottleneck size and
#'                     coalesce all Pathogens to that size
#' @param envir:  environment, for evaluating bottleneck size expression
#'                (defaults to base env)
#' @param preset.bottleneck.size:  optional numeric. When bottleneck=TRUE
#'   and this is not NULL, it is used directly as the bottleneck size
#'   instead of evaluating the model's bottleneck-size expression again
#'   (see .do.infection / skip.recomb.free) -- avoids a second, possibly
#'   inconsistent random draw when the caller already computed it.
#'
#' @keywords internal
#' @noRd
.do.coalescent <- function(host.name, inner, time, bottleneck=FALSE,
                           envir=baseenv(), preset.bottleneck.size=NULL) {
  active <- inner$get.active()
  host <- active$get.host.by.name(host.name)
  comp <- host$get.compartment()

  count <- host$count.pathogens()
  if (count < 2) {
    warning("Cannot coalesce fewer than two Pathogens in Host ",
            host$get.name())
    return(NULL)
  }

  size <- count - 1  # default to single coalescent event
  if (bottleneck) {
    if (!is.null(preset.bottleneck.size)) {
      size <- preset.bottleneck.size
    } else {
      # determine bottleneck size
      expr <- inner$get.model()$get.bottleneck.size(comp)
      size <- eval(parse(text=expr), envir=envir)
    }
  }

  if (bottleneck && size >= 2) {
    # bottleneck of two or more: each active lineage picks one of the
    # transmitted lineages as its ancestor (issue 185)
    .do.bottleneck(host, inner, time, size)
    return(invisible(NULL))
  }

  while (count > size) {
    p1 <- host$sample.pathogen(remove=TRUE)
    p2 <- host$sample.pathogen(remove=TRUE)
    .coalesce.pair(host, inner, time, p1, p2)
    count <- host$count.pathogens()  # update count
  }
}


#' .draw.index.infection
#'
#' The index case is the only host with no ancestor, so the time it became
#' infected is not in the outer tree.  Its lineages must coalesce at or
#' after that time: allowing them unbounded pre-epidemic time puts the
#' genealogy root before the outbreak began, and collapsing them all at the
#' index host's first transmission asserts it was infected exactly then.
#' Draw the interval instead, from the host's own transmission hazard --
#' the wait between being infected and infecting someone else is one
#' waiting time at that rate.
#'
#' Compartments are held at their initial sizes, with the donor compartment
#' at one, because the index host transmits at the very start of the
#' epidemic when little depletion has happened.
#'
#' Drawn at the start of the simulation rather than at the end, so the value
#' depends only on the seed and not on how much randomness the rest of the
#' run has consumed.  Paired runs that differ only in recombination rate
#' therefore get the same interval, and it cancels when they are compared.
#'
#' @param mod:  R6 object of class `Model`
#' @return numeric, a waiting time; 0 if no transmission rate is defined
#' @keywords internal
.draw.index.infection <- function(mod) {
  sizes.0  <- mod$get.init.sizes()
  infected <- mod$get.infected()
  idx <- which(infected & as.numeric(sizes.0) > 0)
  if (length(idx) == 0) return(0)
  comp <- names(sizes.0)[idx[1]]
  env2 <- new.env()
  eval(parse(text = "require(stats)"), envir = env2)
  params <- mod$get.parameters()
  for (k in names(params)) assign(k, params[[k]], envir = env2)
  for (cn in names(sizes.0)) assign(cn, as.numeric(sizes.0[[cn]]), envir = env2)
  assign(comp, 1, envir = env2)

  rates <- mod$get.transmission.rates()[, , comp]
  total <- 0
  for (expr in as.vector(rates)) {
    if (is.na(expr) || expr == "0" || expr == "") next
    val <- try(eval(parse(text = expr), envir = env2), silent = TRUE)
    if (!inherits(val, "try-error") && is.finite(val)) total <- total + val
  }
  if (!is.finite(total) || total <= 0) return(0)
  rexp(1, total)
}

