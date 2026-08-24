.STRN_fit <- function(par=NULL                                                                   , 
                      fixed.parameters=NULL                                                      , 
                      equation=NULL                                                              , 
                      tsd=NULL                                                                   , 
                      Sexed=NULL                                                                 , 
                      Males=NULL                                                                 , 
                      sexratio="TSP.TimeWeighted.GrowthRateWeighted.STRNWeighted.sexratio.mean"  , 
                      zero = 1E-9                                                                , 
                      parallel=TRUE                                                              , 
                      NestsResult = NULL                                                         , 
                      embryo.stages=NULL                                                         , 
                      TSP.borders=NULL                                                           , 
                      TSP.begin=NULL                                                             , 
                      TSP.end=NULL                                                               , 
                      stop.at.hatchling.metric=FALSE                                             ,
                      metric.end.incubation="observed"                                           ,
                      out="likelihood"                                                           , 
                      fill=60                                                                    ,
                      verbose = FALSE                                                            , 
                      WAIC = TRUE                                                                ) {
  
  # par=NULL; fixed.parameters=NULL; equation=NULL; TSP.borders=NULL 
  # embryo.stages="Generic.ProportionDevelopment"; TSP.begin=0; TSP.end=0.5
  # EmbryoGrowthTRN=NULL; tsd=NULL; Sexed=NULL; Males=NULL; Temperatures=NULL
  # zero = 1E-9; parallel=TRUE  
  
  # library(embryogrowth)
  # MedIncubation_Cc <- subset(DatabaseTSD, Species=="Caretta caretta" & 
  # RMU=="Mediterranean" & Sexed!=0)
  # tsd <- tsd(males=MedIncubation_Cc$Males, 
  #              females=MedIncubation_Cc$Females, 
  #              temperatures=MedIncubation_Cc$Incubation.temperature, 
  #              par=c(P=29.5, S=-0.1))
  # equation <- NULL 
  # 
  # Males <- c(7, 0, 0, 0, 0, 5, 6, 3, 5, 3, 2, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0)
  # names(Males) <- rev(rev(names(resultNest_4p_SSM$data))[-(1:2)])
  # Sexed <- rep(10, length(males))
  # names(Sexed) <- rev(rev(names(resultNest_4p_SSM$data))[-(1:2)])
  # par <- structure(c(582.567096666926, 2194.0806711639, 3475.28414940385), 
  #                           names = c("DHA", "DHH", "T12H"))
  # fixed.parameters <- c(Rho25=100)
  # sexratio <- ""
  # zero <- 1E-9
  # parallel <- TRUE
  # NestsResult <- resultNest_4p_SSM
  # embryo.stages <- "Caretta caretta.SCL"
  # TSP.borders <- NULL  
  # TSP.begin <- 0   
  # TSP.end <- 0.5      
  # sexratio <- "TSP.TimeWeighted.sexratio.mean" 
  
  if (verbose) {
    print(par)
  }
  
  if (!is.null(Sexed)) {
    ns <- NestsResult$data$Names
    serafaire <- ns[ns %in% names(Sexed[(!is.na(Sexed)) & !is.na(Males)])]
  } else {
    serafaire <- NestsResult$data$Names
  }
  
  
  
  par_fit <- c(par, fixed.parameters)
  
  parSTRN <- par_fit[! (names(par_fit) %in% c("K1", "K2", "K", "P", "S", "SL", "SH", "TRTL", "TRTH", "l"))]
  
  parTSD <- par_fit[(names(par_fit) %in% c("K1", "K2", "K", "P", "S", "SL", "SH", "TRTL", "TRTH", "l"))]
  
  if (identical(parTSD, structure(numeric(0), names = character(0)))) {
    parTSD <- NULL
  }
  
  if (identical(parSTRN, structure(numeric(0), names = character(0)))) {
    parSTRN <- NULL
  }
  
  # Je calcule le SR dépendant de sexratio
  
  if (is.null(tsd)) {
    tsd <- list(par=parTSD, equation=equation)
    tsd <- addS3Class(tsd, "tsd")
  }
  if (!is.null(parTSD)) {
    tsd$par <- parTSD
  }
  
  rr <- info.nests(x=NULL                                                  ,
                   parameters=NULL                                         ,
                   NestsResult=NestsResult                                 ,
                   resultmcmc=NULL                                         ,
                   hessian=NULL                                            ,
                   GTRN.CI=NULL                                            ,
                   fixed.parameters=NULL                                   ,
                   SE=NULL                                                 ,
                   temperatures=NULL                                       ,
                   integral=NULL                                           ,
                   derivate=NULL                                           ,
                   hatchling.metric=NULL                                   ,
                   stop.at.hatchling.metric=stop.at.hatchling.metric       ,
                   metric.end.incubation = metric.end.incubation           ,
                   M0=NULL                                                 ,
                   series=serafaire                                        ,
                   TSP.borders=TSP.borders                                 ,
                   embryo.stages=embryo.stages                             ,
                   TSP.begin=TSP.begin                                     ,
                   TSP.end=TSP.end                                         ,
                   replicate.CI=0                                          ,
                   weight=NULL                                             ,
                   out="summary"                                           ,
                   WAIC=FALSE                                              ,
                   fill=fill                                               ,
                   probs= c(0.025, 0.5, 0.975)                             ,
                   SexualisationTRN=parSTRN                                ,
                   SexualisationTRN.mcmc=NULL                              ,
                   SexualisationTRN.CI=NULL                                ,
                   metabolic.heating=0                                     ,
                   temperature.heterogeneity=0                             ,
                   progressbar=FALSE                                       ,
                   warnings=FALSE                                          ,
                   parallel=parallel                                       ,
                   tsd=tsd                                                 ,
                   tsd.CI=NULL                                             ,
                   tsd.mcmc=NULL                                           ,
                   zero = zero                                             ,
                   precision = 1E-4                                        ,
                   verbose = verbose                                       )
  
  sr <- rr$summary[serafaire, sexratio]
  
  if (out=="likelihood") {
    if (is.null(Sexed) | is.null(Males)) {
      # message(paste0("Likelihood=+Inf\n", d(parSTRN), collapse = " "))
      return(+Inf)
    } else {
      Sexed <- Sexed[serafaire]
      Males <- Males[serafaire]
      sr <- ifelse(sr == 0, zero, sr)
      sr <- ifelse(sr == 1, 1-zero, sr)
      Lsr <- dbinom(prob=sr, 
                         size=Sexed, x=Males, log=TRUE)
      if (any(is.na(Lsr))) {
        sLsr <- +Inf
        if (WAIC) attributes(sLsr) <- list(WAIC=ifelse(is.na(Lsr), +Inf, Lsr))
        message(paste0("Likelihoods=", as.character(Lsr)))
        for(i in seq_along(parSTRN))
          message(paste0(names(parSTRN[i]), "=", as.character(parSTRN[i])))
      } else {
        sLsr <- -sum(Lsr)
        if (WAIC) attributes(sLsr) <- list(WAIC=Lsr)
      }
      return(sLsr)
    }
  } else {
    return(sr)
  }
  
}
