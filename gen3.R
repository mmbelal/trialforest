# Reference results for: Cochrane rule, Q-profile limits, exact-likelihood models, diagnostic comparisons
suppressMessages({library(meta);library(metafor);library(jsonlite)}); a<-commandArgs(TRUE); set.seed(as.integer(a[1])); N<-as.integer(a[2])
out<-list(); put<-function(t,i,r) out[[length(out)+1]]<<-list(t=t,i=i,r=r); ok<-function(e) tryCatch(suppressWarnings(suppressMessages(e)),error=function(x) NULL); un<-function(x) unname(as.vector(x))
for(i in 1:N){ # Cochrane rule and limits
 k<-sample(2:14,1); v<-runif(k,.01,.3); y<-round(rnorm(k,-.2,sqrt(v+sample(c(0,.03,.2),1))),4); se<-round(sqrt(v),4); g<-rep(c("a","b"),length.out=k)
 lo<-exp(y-qnorm(.975)*se); hi<-exp(y+qnorm(.975)*se); tau<-sample(c("REML","DL","PM"),1)
 m0<-metagen(y,se,sm="HR",method.tau=tau); hk<-m0$tau2>1e-6*min(se^2)&&k>2
 m<-ok(metagen(y,se,sm="HR",method.tau=tau,method.I2="tau2",method.random.ci=if(hk)"HK" else "classic",method.tau.ci="QP",method.predict=if(hk)"HK" else "S",prediction=k>2,subgroup=if(k>4) g)); if(is.null(m)) next; q<-metagen(y,se,sm="HR",method.tau=tau,method.I2="Q",method.tau.ci="QP")
 put("rule",list(est=exp(y),lo=lo,hi=hi,g=if(k>4) g,tau=tau),list(hk=hk,mu=m$TE.random,lo=m$lower.random,hi=m$upper.random,p=m$pval.random,I2=100*m$I2,pi=if(k>2) c(m$lower.predict,m$upper.predict),Qb=if(k>4) m$Q.b.random,
  t2=m0$tau2,tl=if(k>2) q$lower.tau2,th=if(k>2) q$upper.tau2,il=if(k>2) 100*q$lower.I2,ih=if(k>2) 100*q$upper.I2,itl=if(k>2) 100*m$lower.I2,ith=if(k>2) 100*m$upper.I2))
}
for(ty in c("binary","rate","proportion")) for(i in 1:N){ # exact likelihood
 k<-sample(3:10,1); rare<-sample(c(.01,.03,.15),1); s<-sample(c(0,.3,.7),1)
 if(ty=="proportion"){ n<-sample(20:400,k,TRUE); x<-rbinom(k,n,plogis(qlogis(rare*2)+rnorm(k,0,s))); if(sum(x)==0) next
  r<-ok(rma.glmm(measure="PLO",xi=x,ni=n,nAGQ=25)); inp<-data.frame(study=1:k,events=x,n=n) }
 if(ty=="rate"){ t1<-sample(100:2000,k,TRUE); t2<-sample(100:2000,k,TRUE); b<-rnorm(k,-.3,s); x1<-rpois(k,t1*rare/3*exp(b)); x2<-rpois(k,t2*rare/3); if(sum(x1)==0||sum(x2)==0) next
  r<-ok(rma.glmm(measure="IRR",x1i=x1,x2i=x2,t1i=t1,t2i=t2,model="CM.EL",nAGQ=25)); inp<-data.frame(study=1:k,events_e=x1,time_e=t1,events_c=x2,time_c=t2) }
 if(ty=="binary"){ n1<-sample(30:700,k,TRUE); n2<-sample(30:700,k,TRUE); b<-rnorm(k,-.3,s); a<-rbinom(k,n1,plogis(qlogis(rare)+b)); c<-rbinom(k,n2,rare); if(sum(a)==0||sum(c)==0) next
  r<-ok(rma.glmm(measure="OR",ai=a,n1i=n1,ci=c,n2i=n2,model="CM.EL",control=list(optCtrl=list(maxit=20000,reltol=1e-14)))); inp<-data.frame(study=1:k,events_e=a,n_e=n1,events_c=c,n_c=n2) }
 if(is.null(r)||anyNA(c(r$beta,r$se))) {cat(ty,"reference failed\n");next}; fe<-ok(if(ty=="binary") rma.glmm(measure="OR",ai=a,n1i=n1,ci=c,n2i=n2,model="CM.EL",method="FE") else if(ty=="rate") rma.glmm(measure="IRR",x1i=x1,x2i=x2,t1i=t1,t2i=t2,model="CM.EL",method="FE") else rma.glmm(measure="PLO",xi=x,ni=n,method="FE")); put("glmm",list(type=ty,rows=inp),list(sefe=if(!is.null(fe)) fe$se,mu=un(r$beta),se=r$se,tau2=r$tau2,Q=r$QE.LRT,df=r$QE.df,I2=r$I2,ll=as.numeric(logLik(r))))
}
for(i in 1:N){ # diagnostic comparison
 G<-sample(2:3,1); k<-sample((4*G):20,1); g<-rep(letters[1:G],length.out=k); u<-rnorm(k); age<-round(runif(k,40,80)); d<-data.frame(study=paste0("S",1:k),n1=sample(30:200,k,TRUE),n2=sample(30:200,k,TRUE),g=g,age=age)
 d$tp<-rbinom(k,d$n1,plogis(1.2+.4*u+.5*(g=="b"))); d$tn<-rbinom(k,d$n2,plogis(1.6-.3*u-.3*(g=="b")+rnorm(k,0,.3))); d$fn<-d$n1-d$tp; d$fp<-d$n2-d$tn; if(any(d[,c("tp","tn","fn","fp")]==0)) next
 L<-data.frame(study=rep(d$study,each=2),w=rep(c("a","b"),k),g=rep(g,each=2),age=rep(age,each=2),y=as.vector(rbind(log(d$tp/d$fn),log(d$tn/d$fp))),v=as.vector(rbind(1/d$tp+1/d$fn,1/d$tn+1/d$fp)))
 f<-function(mod,me="REML") ok(rma.mv(y,v,mods=mod,random=~w|study,struct="UN",data=L,method=me)); num<-runif(1)<.4
 r<-if(num) f(~w-1+w:age) else f(~w-1+w:g); c0<-if(num) NULL else f(~w:g-1); m1<-if(num) f(~w-1+w:age,"ML") else f(~w-1+w:g,"ML"); m0<-f(~w-1,"ML"); if(is.null(r)||is.null(m1)||is.null(m0)) next
 nm<-rownames(r$beta); se<-grep("^wa:",nm); sp<-grep("^wb:",nm); an<-anova(m1,m0)
 put("dtac",list(rows=d,num=num),list(b=un(r$beta)[c(se,sp)],s=r$se[c(se,sp)],Qs=anova(r,btt=se)$QM,Qp=anova(r,btt=sp)$QM,ps=anova(r,btt=se)$QMp,lrt=max(0,an$LRT),plrt=an$pval,cell=if(!num) un(c0$beta),cn=if(!num) rownames(c0$beta),cs=if(!num) c0$se,t2=r$tau2))
}
write_json(out,"tools/cases3.json",auto_unbox=TRUE,digits=NA,na="null",null="null"); print(table(sapply(out,`[[`,"t")))
