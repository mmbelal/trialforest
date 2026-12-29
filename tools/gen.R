suppressMessages(library(trialforest)); set.seed(as.integer(commandArgs(TRUE)[1])); ex<-read_trials(example_file()); cases<-list()
ser<-function(x) if(is.null(x)) NULL else unname(x)
add<-function(d,type,ms,o){ m<-tryCatch(suppressWarnings(fit_trials(d,NULL,do.call(ma_options,c(list(measure=ms),o)))),error=function(e) NULL); if(is.null(m)||m$k==0) return()
 w<-if(o$model=="common")"common" else "random"; g<-function(n) unname(m[[paste0(n,".",w)]]); b<-function(x) trialforest:::back(m,x)
 e<-if(m$k>=3) tryCatch(suppressWarnings(small_study_effects(m)$p),error=function(e) NA) else NA
 r<-if("year"%in%names(d)&&o$tau=="REML"&&w=="random") tryCatch(suppressWarnings(meta_regression(m,"year")$model),error=function(e) NULL)
 cases[[length(cases)+1]]<<-list(type=type,rows=d,o=c(list(measure=ms),o),k=m$k,mu=g("TE"),se=g("seTE"),lo=b(g("lower")),hi=b(g("upper")),p=g("pval"),tau2=m$tau2,Q=m$Q[1],I2=100*m$I2,
  pi=if(isTRUE(m$prediction)) c(b(m$lower.predict),b(m$upper.predict)),w=100*unname(m[[paste0("w.",w)]])/sum(m[[paste0("w.",w)]],na.rm=TRUE),
  slo=b(unname(m$lower)),shi=b(unname(m$upper)), sub=if(!is.null(m$subgroup)) unname(m[[paste0("TE.",w,".w")]]), Qb=if(!is.null(m$subgroup)) unname(m[[paste0("Q.b.",w)]]), egger=e, slope=if(!is.null(r)) r$beta[2], slopep=if(!is.null(r)) r$pval[2])}
mk<-function(type){k<-sample(3:12,1); n<-function(a=20,b=600) sample(a:b,k,TRUE); d<-data.frame(study=paste0("S",1:k),year=sample(1990:2025,k),pop=sample(c("a","b"),k,TRUE)); if(length(unique(d$pop))<2) d$pop<-""
 p<-runif(k,.002,.3); f<-exp(rnorm(k,-.2,.4))
 switch(type,binary={d$n_e<-n();d$n_c<-n();d$events_e<-rbinom(k,d$n_e,pmin(p*f,.95));d$events_c<-rbinom(k,d$n_c,p); if(runif(1)<.15){d$events_e[1]<-d$n_e[1]}},
 continuous={d$n_e<-n(5,200);d$n_c<-n(5,200);d$mean_e<-round(runif(k,5,9),2);d$mean_c<-round(runif(k,5,9),2);d$sd_e<-round(runif(k,1,4),2);d$sd_c<-round(runif(k,1,4),2)},
 rate={d$time_e<-n(100,3000);d$time_c<-n(100,3000);d$events_e<-rpois(k,d$time_e*p/8);d$events_c<-rpois(k,d$time_c*p/8)},
 generic={e<-f;s<-runif(k,.05,.5);d$estimate<-round(e,3);d$lower<-round(e*exp(-1.96*s),3);d$upper<-round(e*exp(1.96*s),3)},
 proportion={d$n<-n();d$events<-rbinom(k,d$n,p)}, correlation={d$n<-n(10,300);d$r<-round(runif(k,-.4,.8),2)}, mean={d$n<-n();d$mean<-round(runif(k,2,5),2);d$sd<-round(runif(k,.5,2),2)}); d}
T<-trialforest:::types
for(type in names(T)) for(ms in if(type=="generic") c("HR","MD") else T[[type]]$measures) for(i in 1:20){ d<-mk(type); if(type=="generic") {d$measure<-ms}
 o<-list(model=sample(c("random","random","common"),1),tau=sample(c("REML","REML","DL","PM","ML","SJ","HE","HS","EB"),1),ci=sample(c("Wald","HK"),1),correction=sample(c("only0","only0","none"),1))
 if(type=="binary"&&o$model=="common") o$pooling<-sample(c("Inverse","MH",if(ms=="OR")"Peto"),1)
 if(!is.null(o$pooling)&&o$pooling!="Inverse") o$correction<-"only0"
 add(d,type,ms,o)}
jsonlite::write_json(cases,"tools/cases.json",auto_unbox=TRUE,digits=NA,na="null",null="null"); cat(length(cases),"cases\n")
