d=read.csv("results/meta.csv",check.names=FALSE)
names(d)[1]="cohort";d=d[grepl("^GSE",d$cohort),]
names(d)[1]="cohort";res=do.call(rbind,lapply(split(d,interaction(d$ref,d$score,drop=TRUE)),function(x){
 f=function(v){
 w=1/(x$se^2+v); m=weighted.mean(x$beta,w); q=sum(w*(x$beta-m)^2)
 c(-sum(log(w))+log(sum(w))+q,m,q,sum(w))}
 tau=optimize(function(v) f(v)[1],c(0,10),tol=1e-12)$minimum
 a=f(tau);h=qt(.975,nrow(x)-1)*sqrt(max(1,a[3]/(nrow(x)-1))/a[4])
 data.frame(ref=x$ref[1],score=x$score[1],tau2=tau,OR=exp(a[2]),lo=exp(a[2]-h),hi=exp(a[2]+h),common=exp(f(0)[2]))}))
write.csv(res,"results/R_check.csv",row.names=FALSE)
capture.output(sessionInfo(),file="reproducibility_bundle/sessionInfo.txt")

