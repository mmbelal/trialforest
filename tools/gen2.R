suppressMessages({library(meta);library(netmeta);library(metafor);library(gsDesign);library(jsonlite)}); set.seed(as.integer(commandArgs(TRUE)[1])); N<-as.integer(commandArgs(TRUE)[2])
out<-list(); q<-function(e) suppressWarnings(suppressMessages(e)); put<-function(t,inp,res) out[[length(out)+1]]<<-list(t=t,i=inp,r=res); ok<-function(e) tryCatch(q(e),error=function(x) NULL)
for(i in 1:N){ # network
 nt<-sample(3:6,1); tr<-LETTERS[1:nt]; k<-sample((nt+1):14,1); true<-c(0,rnorm(nt-1,0,.4)); arms<-NULL
 for(s in 1:k){ a<-if(s<nt) c(s,s+1) else sort(sample(nt,sample(c(2,2,2,3,min(4,nt)),1))); n<-sample(60:400,length(a),TRUE); arms<-rbind(arms,data.frame(study=paste0("S",s),t=tr[a],e=rbinom(length(a),n,plogis(-1+true[a]+rnorm(length(a),0,.25))),n=n)) }
 sm<-sample(c("OR","RR","RD"),1); tau<-sample(c("DL","REML"),1); mod<-sample(c("random","random","common"),1); cs<-ok({p<-pairwise(t,event=e,n=n,studlab=study,data=arms,sm=sm); netmeta(p,common=TRUE,random=TRUE,method.tau=tau,prediction=TRUE,tol.multiarm=1)}); if(is.null(cs)||any(arms$e==0)) next
 g<-function(x) unname(cs[[paste0(x,".",mod)]][tr,tr]); d<-ok(decomp.design(cs)); ns<-ok(netsplit(cs)); pr<-netrank(cs,small.values="good"); nm<-paste0("direct.",mod); ii<-paste0("indirect.",mod);cc<-paste0("compare.",mod)
 put("net",list(arms=arms,sm=sm,tau=tau,model=mod),list(TE=g("TE"),se=g("seTE"),tau2=cs$tau^2,Q=cs$Q,I2=100*cs$I2,ps=unname(pr[[paste0("ranking.",mod)]][tr]),Qi=d$Q.decomp["Between designs","Q"],dfi=d$Q.decomp["Between designs","df"],comp=ns$comparison,dir=ns[[nm]]$TE,ind=ns[[ii]]$TE,pd=ns[[cc]]$p,prop=ns[[paste0("prop.",mod)]],pil=if(mod=="random") unname(cs$lower.predict[tr,tr])))
}
for(i in 1:N){ # diagnostic
 k<-sample(5:16,1); a<-rnorm(k); d<-data.frame(study=paste0("S",1:k),n1=sample(30:200,k,TRUE),n2=sample(30:200,k,TRUE)); d$tp<-rbinom(k,d$n1,plogis(1.4+.5*a)); d$tn<-rbinom(k,d$n2,plogis(1.8-.4*a+rnorm(k,0,.4))); d$fn<-d$n1-d$tp; d$fp<-d$n2-d$tn; if(any(d==0)) next
 L<-data.frame(study=rep(d$study,each=2),g=rep(c("a","b"),k),y=as.vector(rbind(log(d$tp/d$fn),log(d$tn/d$fp))),v=as.vector(rbind(1/d$tp+1/d$fn,1/d$tn+1/d$fp)))
 r<-ok(rma.mv(y,v,mods=~g-1,random=~g|study,struct="UN",data=L)); if(is.null(r)) next; put("dta",list(rows=d),list(m=as.vector(r$beta),se=r$se,t2=r$tau2,rho=r$rho,ll=as.numeric(logLik(r)),deeks=summary(lm(log(tp*tn/fp/fn)~I(1/sqrt(4*n1*n2/(n1+n2))),weights=4*n1*n2/(n1+n2),data=d))$coef[2,4]))
}
for(i in 1:N){ # bayes, by adaptive integration
 k<-sample(3:10,1); v<-runif(k,.01,.3); y<-rnorm(k,-.2,sqrt(v+.04)); sc<-sample(c(.25,.5,1),1); pr<-sample(c("halfnormal","halfcauchy"),1); pt<-function(t) if(pr=="halfnormal") dnorm(t,0,sc) else dcauchy(t,0,sc)
 lk<-Vectorize(function(t){w<-1/(v+t^2);m<-sum(w*y)/sum(w);exp(.5*sum(log(w))-.5*log(sum(w))-.5*sum(w*(y-m)^2))}); M<-Vectorize(function(t) sum(y/(v+t^2))/sum(1/(v+t^2))); S<-Vectorize(function(t) sqrt(1/sum(1/(v+t^2))))
 IG<-function(f) integrate(f,0,.5,rel.tol=1e-9)$value+integrate(f,.5,Inf,rel.tol=1e-9)$value; c0<-IG(function(t) pt(t)*lk(t)); cdf<-function(z) IG(function(t) pt(t)*lk(t)*pnorm((z-M(t))/S(t)))/c0; cp<-function(z) IG(function(t) pt(t)*lk(t)*pnorm((z-M(t))/sqrt(S(t)^2+t^2)))/c0; ct<-function(z) integrate(function(t) pt(t)*lk(t),0,z,rel.tol=1e-9)$value/c0
 rt<-function(f,p) uniroot(function(z) f(z)-p,c(-8,8),tol=1e-9)$root; r<-ok(list(mu=sapply(c(.5,.025,.975),function(p) rt(cdf,p)),pred=sapply(c(.5,.025,.975),function(p) rt(cp,p)),tau=sapply(c(.5,.025,.975),function(p) uniroot(function(z) ct(z)-p,c(1e-7,9),tol=1e-9)$root),below=cdf(0))); if(!is.null(r)) put("bayes",list(y=y,v=v,prior=pr,scale=sc),r)
}
for(i in 1:N){ # multilevel
 m<-sample(4:10,1); n<-sample(1:5,m,TRUE); if(max(n)<2) next; st<-rep(paste0("S",1:m),n); v<-runif(length(st),.01,.15); y<-.3+rep(rnorm(m,0,.25),n)+rnorm(length(st),0,.2)+rnorm(length(st),0,sqrt(v)); id<-seq_along(st)
 r<-ok(rma.mv(y,v,random=~1|st/id)); if(is.null(r)) next; b<-rma.mv(y,v,random=~1|id,sigma2=NA); r1<-ok(rma.mv(y,v,random=~1|st/id,sigma2=c(0,NA))); r2<-ok(rma.mv(y,v,random=~1|st/id,sigma2=c(NA,0))); rb<-robust(r,cluster=st,adjust=TRUE); if(is.null(r1)||is.null(r2)) next
 put("ml",list(rows=data.frame(study=st,y=y,v=v)),list(mu=as.vector(r$beta),se=r$se,s2=r$sigma2,ll=as.numeric(logLik(r)),pB=anova(r,r1)$pval,pW=anova(r,r2)$pval,rse=rb$se,rp=rb$pval,Q=r$QE))
}
gl<-function(des,cases,n,y,v){x<-2:length(cases); if(des=="cc"){f<-function(A0){o<-A0/(n[1]-A0)*exp(y[x]);A0+sum(n[x]*o/(1+o))-sum(cases)};A0<-uniroot(f,c(1e-9,n[1]-1e-9),tol=1e-11)$root;o<-A0/(n[1]-A0)*exp(y[x]);A<-n[x]*o/(1+o);c0<-1/A0+1/(n[1]-A0);s<-c0+1/A+1/(n[x]-A)} else {f<-function(A0) A0+sum(A0/n[1]*n[x]*exp(y[x]))-sum(cases);A0<-uniroot(f,c(1e-9,sum(cases)),tol=1e-11)$root;A<-A0/n[1]*n[x]*exp(y[x]);a<-if(des=="ci")1/n else 0*n;c0<-1/A0-a[1];s<-c0+1/A-a[x]}; R<-c0/sqrt(outer(s,s));diag(R)<-1;R*sqrt(outer(v[x],v[x]))}
for(i in 1:N){ # dose-response
 k<-sample(5:9,1); S<-list(); des<-sample(c("cc","ci","ir"),1); for(j in 1:k){ L<-sample(4:5,1); dose<-c(0,sort(round(runif(L-1,2,60),1))); n<-if(des=="ir") sample(2000:9000,L,TRUE) else sample(300:900,L,TRUE); b<-rnorm(1,.012,.004); p<-if(des=="ir") .01*exp(b*dose) else plogis(-1.5+b*dose); cs<-pmax(3,rbinom(L,n,p)); y<-if(des=="cc") log(cs/(n-cs))-log(cs[1]/(n[1]-cs[1])) else log(cs/n)-log(cs[1]/n[1]); v<-if(des=="cc") 1/cs+1/(n-cs)+1/cs[1]+1/(n[1]-cs[1]) else if(des=="ci") 1/cs-1/n+1/cs[1]-1/n[1] else 1/cs+1/cs[1]; y<-round(y,3); v[1]<-0; S[[j]]<-list(study=paste0("S",j),design=des,levels=data.frame(dose=dose,cases=cs,n=n,y=y,v=v)) }
 all<-unlist(lapply(S,function(s) s$levels$dose)); kn<-unname(quantile(all,c(.1,.5,.9))); sh<-sample(c("linear","quadratic","spline"),1); ps<-function(z) pmax(z,0)^3; B<-switch(sh,linear=function(x) cbind(x),quadratic=function(x) cbind(x,x^2),spline=function(x) cbind(x,(ps(x-kn[1])-ps(x-kn[2])*(kn[3]-kn[1])/(kn[3]-kn[2])+ps(x-kn[3])*(kn[2]-kn[1])/(kn[3]-kn[2]))/(kn[3]-kn[1])^2)); if(sh=="spline"&&any(diff(kn)<=0)) next
 st<-ok(lapply(S,function(s){l<-s$levels;W<-solve(gl(des,l$cases,l$n,l$y,l$v));X<-sweep(B(l$dose),2,B(l$dose)[1,])[-1,,drop=FALSE];C<-solve(t(X)%*%W%*%X);list(b=C%*%t(X)%*%W%*%l$y[-1],C=C)})); if(is.null(st)) next
 if(sh=="linear"){r<-rma(sapply(st,function(z) z$b[1]),sapply(st,function(z) z$C[1]),control=list(threshold=1e-14,maxiter=5000)); res<-list(m=as.vector(r$beta),se=r$se,Q=r$QE)} else {sc<-sqrt(rowMeans(sapply(st,function(z) diag(z$C)))); r<-ok(rma.mv(unlist(lapply(st,function(z) z$b/sc)),bldiag(lapply(st,function(z) z$C/outer(sc,sc))),mods=~g-1,random=~g|s,struct="UN",data=data.frame(g=rep(c("a","b"),k),s=rep(1:k,each=2)))); if(is.null(r)) next; res<-list(m=as.vector(r$beta)*sc,se=r$se*sc,Q=r$QE)}
 put("dose",list(studies=S,shape=sh),res)
}
for(i in 1:N){ # regression, trim and fill
 k<-sample(8:20,1); v<-runif(k,.01,.2); x1<-round(rnorm(k,60,8)); x2<-rbinom(k,1,.5); y<-.02*(x1-60)+.2*x2+rnorm(k,0,sqrt(v+.03)); hk<-runif(1)<.5; r<-ok(rma(y,v,mods=~x1+x2,test=if(hk)"knha" else "z")); if(!is.null(r)) put("reg",list(y=y,v=v,X=cbind(x1,x2),hk=hk),list(b=as.vector(r$beta),se=r$se,p=r$pval,QM=r$QM,pQM=r$QMp,QE=r$QE,t2=r$tau2))
 y2<-y+2*sqrt(v)*runif(k); m<-metagen(y2,sqrt(v),sm="MD"); b<-metabias(m,k.min=3); t<-trimfill(m); bg<-metabias(m,method.bias="Begg",k.min=3); put("tf",list(y=y2,v=v,left=unname(b$estimate[1]>0)),list(k0=t$k0,mu=t$TE.random,se=t$seTE.random,begg=bg$pval))
 L<-sample(1:5,1); tt<-sort(runif(L,.2,.95)); if(all(diff(c(0,tt,1))>.02)){ g<-ok(gsDesign(k=L+1,test.type=2,alpha=.025,timing=tt,sfu=sfLDOF)); if(!is.null(g)) put("seq",list(t=I(c(tt,1))),list(b=g$upper$bound)) }
}
write_json(out,"tools/cases2.json",auto_unbox=TRUE,digits=NA,na="null",null="null"); print(table(sapply(out,`[[`,"t")))
